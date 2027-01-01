// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Multi-region conjugate heat transfer: chtMultiRegionSimpleFoam and
// chtMultiRegionFoam cases with solid regions.
#include "vela/solvers/cht_multi_region.hpp"

#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <ostream>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "../utilities/poly_faces.hpp"
#include "vela/core/exec.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/external_wall_coeffs.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mapped_mixed_field_patch_field.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/cell_volume_weights.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/gather_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/geometry_kernels.hpp"
#include "vela/mesh/mesh_to_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/split_ncc.hpp"
#include "vela/solvers/buoyant.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/compressible_inter.hpp"
#include "vela/solvers/external_coupled.hpp"
#include "vela/solvers/isothermal_film.hpp"
#include "vela/solvers/laplacian_motion.hpp"
#include "vela/solvers/solid_displacement.hpp"
#include "vela/solvers/two_phase_euler.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/thermo/liquid_properties.hpp"
#include "vela/thermo/thermo_kernels.hpp"

namespace vela::solvers {

// A coupled patch: the faces of a patch of this region and, for each, the
// boundary face of the neighbour region's sample patch nearest its centre
// (OpenFOAM mappedPatchBase sampleMode nearestPatchFace).
struct ChtMultiRegionSolver::Coupling {
    label patch = -1;
    int nbrRegion = -1;
    label nbrPatch = -1;
    Array<label> nbrFace;  // neighbour-region face index, one per face
    // thicknessLayers/kappaLayers: 1/sum(thickness/kappa), which replaces
    // the neighbour's kappa*deltaCoeffs (0: no layers).
    scalar contactRes = 0;
    bool layersInSeries = false;  // v2412: layers in series with the neighbour
    // v2412 turbulentTemperatureCoupledBaffleMixed with layers: each side's
    // layers (sum of thickness/kappa) lower that side's own conductance,
    // kappa*deltaCoeffs -> 1/(1/(kappa*deltaCoeffs) + R).
    bool baffleLayers = false;
    scalar layerR = 0, nbrLayerR = 0;
    // OpenFOAM 14 coupledTemperature `h` (uniform, or
    // wallLayersHeatTransferCoefficient 1/sum(thickness/kappa)) of this
    // side and of the neighbour's: each lowers the neighbour's
    // kappa*deltaCoeffs, KD -> KD h/(h + KD), the neighbour's first (0: none).
    scalar hOwn = 0, hNbr = 0;
    // OpenFOAM 14 coupledTemperature `h { type
    // displacementGapHeatTransferCoefficient; }` (hType 2): kappa/max(gap,
    // small) per face, the gap -n & D of this region's displacement, in series
    // with the neighbour's kappa*deltaCoeffs like hOwn (0: none).
    int hType = 0;
    scalar hValue = 0, hKappa = 0;
    Array<scalar> hMeF, hNbrF;  // per face, refreshed at each update
    // Decomposed runs: the sample patch faces of all processors, gathered in
    // rank order each time the condition is updated; nbrFace then indexes
    // that list, and nbrT/nbrKDelta hold, per face of this patch, the
    // neighbour's face-cell T and kappa*deltaCoeffs.
    bool gathered = false;
    // OpenFOAM 13 mapped `method intersection`: per face, the neighbour
    // patch faces it overlaps (local indices, CSR) and the overlap areas;
    // the neighbour's values are area-weighted (nbrT, nbrKDelta as for a
    // gathered coupling). Recomputed when the meshes move.
    bool intersection = false;
    std::vector<label> xOffsets, xFaces;
    std::vector<double> xAreas;
    std::vector<label> nbrFaceHost;
    // A non-conformal couple between regions in a decomposed run: the
    // neighbour patch's faces per processor (its gathered list), and the
    // partner faces are found again when the stitch changes.
    bool nonConformalGathered = false;
    std::vector<int> nbrCounts;
    // sampleMode nearestPatchFaceAMI (gathered too): per face of this
    // patch, the overlapped faces of that list and their weights (CSR).
    bool ami = false;
    std::vector<label> amiOffsets, amiFaces;
    std::vector<double> amiWeights;
    Array<scalar> nbrT, nbrKDelta, nbrQr;
    // turbulentTemperatureRadCoupledMixed: the radiative fluxes of this
    // side (qr) and of the neighbour (qrNbr) enter the gradient
    // (qr + qrNbr)/kappa; resolved once all regions exist.
    bool wantQr = false, wantQrNbr = false;
    const fv::volScalarField* qr = nullptr;
    const fv::volScalarField* qrNbr = nullptr;
    // thermalInertia: the heat capacity of both sides' wall cells over the
    // time step joins the coupling, with the wall temperature of the
    // previous time step (Told, taken at the first update of each step).
    bool thermalInertia = false;
    Array<scalar> Told;
    long long toldIndex = -1;
    // OpenFOAM creates T's old time lazily (no T_0 file): the first update
    // of the first time step sees the file's wall values, and the old time
    // is stored again at the next access, after that update was evaluated.
    int toldLazy = 0;  // 0 not started, 1 start-up copy taken, 2 refresh due
    // humidityTemperatureCoupledMixed: condensation/evaporation on the
    // fluid side's wall (host values, one per face of this patch).
    std::shared_ptr<cht_detail::HumidityWall> humidity;
    // turbulentTemperatureTwoPhaseRadCoupledMixed: the liquid and vapour
    // phases of the two-phase Euler region (this one or the neighbour).
    bool twoPhase = false;
    int liquid = -1, vapour = -1;
    // OpenFOAM 13 multiphaseCoupledTemperature: every phase of a
    // multiphaseEuler region (this one: the phase whose T this wall sets;
    // or the neighbour, phase -1) against a solid's coupledTemperature.
    bool multiphase = false;
    int phase = -1;
    // OpenFOAM v2412 useImplicit: the wall joins the two regions' cells in
    // one energy system (ChtMultiRegionSolver::solveCoupledEnergy).
    bool implicit = false;
    // OpenFOAM 13/14 coupledTemperature qs (or Qs over the patch area): a
    // heat flux source at the wall, added to the radiative fluxes in
    // refGrad. OpenFOAM 13 adds it first, OpenFOAM 14 after qr + qrNbr.
    Array<scalar> qs;
    bool qsFirst = true;
    // OpenFOAM 14 qrRelaxation: qr + qrNbr relaxed against its value at
    // the previous update (qrPrevious, 0 unless read).
    scalar qrRelax = 1;
    Array<scalar> qrPrevious;
    bool writeQrPrevious = false;  // OpenFOAM 14 writes it with qr set
    // The wall temperature before the last update: OpenFOAM's energy jump
    // (deltaH) reads the patch value as it was when updateCoeffs started.
    Array<scalar> TpPrev;
};

// One region's energy equation in the implicitly coupled system.
struct ChtMultiRegionSolver::EnergyBlock {
    Region* region = nullptr;
    std::unique_ptr<fv::fvScalarMatrix> E;
};

namespace cht_detail {
// humidityTemperatureCoupledMixed (v1912): on the fluid side (a `mode`
// given) the wall holds condensed water (mass per face): it condenses while
// the wall is below the dew point of the carrier specie's vapour, adds the
// drop-wise condensation resistance 1/htc to the wall's conductance, and
// evaporates again above Tvap. The latent heat dm hfg and the heat capacity
// of the water enter both sides' mixed coefficients; the vapour's wall
// gradient is set on the specie field (a fixedGradient condition).
struct HumidityWall {
    bool fluid = false;
    enum Mode : int { condensation = 1, evaporation = 2, condensationAndEvaporation = 3 };
    Mode mode = condensationAndEvaporation;
    std::string specie, pName = "p", UName = "U", rhoName = "rho", muName = "thermo:mu";
    double Mcomp = 0, L = 0, Tvap = 0;
    thermo::LiquidProperties liquid;
    std::vector<double> mass, myKDelta, dmHfg, mpCpTp, Told, thickness;
    long long toldIndex = -1;
};

// externalWallHeatFluxTemperature: a wall losing heat to the surroundings
// by a fixed power, a fixed flux or a heat transfer coefficient to Ta
// (through layers and with radiation to the surroundings).
struct ExternalWall {
    enum Mode : int { power = 0, flux = 1, coefficient = 2 };
    label patch = -1;
    // kappaMethod directionalSolidThermo (anisotropic solids): kappa on the
    // wall n & (aniAlpha Cp) & n, aniAlpha zeroGradient (its cell's kappa/Cp).
    bool directional = false;
    Mode mode = power;
    scalar Qflux = 0;  // power: Q over the patch area
    Array<scalar> q, h;
    std::unique_ptr<fv::Function1<scalar>> Ta;
    scalar solidRes = 0;  // sum of thickness/kappa of the layers
    scalar relaxation = 1, emissivity = 0, qrRelaxation = 1;
    bool wantQr = false;
    const fv::volScalarField* qr = nullptr;
    Array<scalar> qrPrevious;
    // OpenFOAM 13 externalTemperature: uniform Function1s of time for the
    // power Q, the flux q and the coefficient h, any of them together.
    bool foundation = false, haveEmissivity = false;
    std::unique_ptr<fv::Function1<scalar>> Qfn, qfn, hfn;
    scalar area = 0;
};
// lumpedMassWallTemperature: a wall of lumped heat capacity mass*Cp whose
// uniform temperature changes once per time step by the heat it exchanges.
struct LumpedMassWall {
    label patch = -1;
    scalar mass = 0, Cp = 0;
    long long lastIndex = -1;
};
}  // namespace cht_detail

namespace {

// A device array of n zeros (no host round trip).
void zeroedBoundaryArray(Array<scalar>& a, label n) {
    a = Array<scalar>(n);
    scalar* o = a.data();
    if (n > 0) parallel_for(n, VELA_LAMBDA(label k) { o[k] = 0; });
}

// A scalar list entry as written by hand, "(0.003)", or by OpenFOAM,
// "List<scalar> 1(0.003)": the values without the type word and the size.
std::vector<double> layerList(const io::TokenList& ts) {
    std::vector<double> v;
    for (std::size_t i = 0; i < ts.size(); ++i) {
        const io::Token& t = ts[i];
        if (t.type == io::Token::Type::Compound && t.compound) {
            const io::CompoundList& c = *t.compound;
            if (c.isLabel)
                for (auto l : c.labels) v.push_back(static_cast<double>(l));
            else
                v.insert(v.end(), c.data.begin(), c.data.end());
            continue;
        }
        // "N(...)": the size before the parenthesis.
        if (t.type == io::Token::Type::Label && i + 1 < ts.size() && ts[i + 1].type == io::Token::Type::Punctuation &&
            ts[i + 1].punct == '(')
            continue;
        if (t.type == io::Token::Type::Scalar) v.push_back(t.scalarValue);
        if (t.type == io::Token::Type::Label) v.push_back(static_cast<double>(t.labelValue));
    }
    return v;
}
// OpenFOAM 14 coupledTemperature `h`: a uniform value, or a dictionary of
// type wallLayersHeatTransferCoefficient (1/sum(thickness/kappa)); 0 when
// absent. Other forms are refused by name.
scalar readFoundationContactH(const io::Dictionary& pd, const std::string& where) {
    const io::Entry* e = pd.findEntry("h");
    if (!e) return 0;
    if (pd.isDict("h")) {
        const io::Dictionary& hd = pd.subDict("h");
        const std::string type = hd.get<std::string>("type");
        // (per face from the displacement: Coupling::hType)
        if (type == "displacementGapHeatTransferCoefficient") return 0;
        if (type != "wallLayersHeatTransferCoefficient")
            io::refuse("coupledTemperature",
                       where + "h of type " + type +
                           " (wallLayersHeatTransferCoefficient, displacementGapHeatTransferCoefficient or a uniform "
                           "value is supported)");
        std::vector<double> thick, kap;
        for (const char* key : {"thicknessLayers", "kappaLayers"})
            (key[0] == 't' ? thick : kap) = layerList(hd.lookupStream(key));
        if (thick.size() != kap.size() || thick.empty())
            throw std::runtime_error(where + "h: thicknessLayers and kappaLayers differ in length or are empty");
        double r = 0;
        for (std::size_t k = 0; k < thick.size(); ++k) r += thick[k] / kap[k];
        return static_cast<scalar>(1 / r);
    }
    const io::TokenList& ts = pd.lookupStream("h");
    if (ts.size() == 2 && ts[0].type == io::Token::Type::Word && ts[0].text == "uniform") {
        const io::Token& t = ts[1];
        if (t.type == io::Token::Type::Scalar) return static_cast<scalar>(t.scalarValue);
        if (t.type == io::Token::Type::Label) return static_cast<scalar>(t.labelValue);
    }
    if (ts.size() == 1) {
        if (ts[0].type == io::Token::Type::Scalar) return static_cast<scalar>(ts[0].scalarValue);
        if (ts[0].type == io::Token::Type::Label) return static_cast<scalar>(ts[0].labelValue);
    }
    io::refuse("coupledTemperature", where + "h other than a uniform value or wallLayersHeatTransferCoefficient");
}
// OpenFOAM 13: whether constant/<region>/dynamicMeshDict selects a mover.
bool regionMeshMoves(const std::string& caseDir, const std::string& region) {
    const std::string f = caseDir + "/constant/" + region + "/dynamicMeshDict";
    if (!io::fileExists(f)) return false;
    io::ParseOptions po;
    po.caseDir = caseDir;
    return io::readDictionary(f, po).found("mover");
}
}  // namespace

struct ChtMultiRegionSolver::Region {
    std::string name;
    bool solid = true;
    // OpenFOAM 14 zone-mixture solids in decomposed runs: until the first
    // energy solution the processor faces' he is the one the thermo made
    // from T (own zone); after it, the neighbour cell's (zoneHeatDiffusion).
    bool zoneHeFromT = true;
    // Fluid regions: the buoyant solver of the region, which owns its mesh,
    // fields and thermophysical model.
    std::unique_ptr<BuoyantSimpleSolver> simple;
    std::unique_ptr<BuoyantPimpleSolver> pimple;
    BuoyantSolver* fluid = nullptr;
    // v1912/v2412 chtMultiRegion(Simple)Foam `frozenFlow` (PIMPLE/SIMPLE of
    // the region, read when the region is made): the region solves only its
    // energy; U, p, rho and the turbulence stay as they are.
    bool frozenFlow = false;
    // chtMultiRegionTwoPhaseEulerFoam: the region's reacting two-phase Euler
    // solver; thermo/T below are those of the phase with the coupled walls.
    std::unique_ptr<TwoPhaseEulerSolver> euler;
    int coupledPhase = 0;
    // The solver that runs the region's function objects: a fluid region's
    // buoyant solver or an OpenFOAM 13 multiphaseEuler region's solver.
    IncompressibleSolver* functionSolver() const;
    // An OpenFOAM 13 film region (foamMultiRun `film` module).
    std::unique_ptr<IsothermalFilmSolver> film13;
    // An OpenFOAM 13 compressibleVoF region (foamMultiRun): the two-phase
    // solver owns the mesh, the mixture temperature and the phases' thermo.
    std::unique_ptr<CompressibleInterSolver> vof;
    // A foamMultiRun solidDisplacement region: a solid for the energy, and
    // its displacement, solved after the energy.
    std::unique_ptr<SolidDisplacementSolver> disp;
    // The temperature the coupled walls act on (the mixture's in a VoF
    // region) and its file data.
    fv::volScalarField& temperature() const { return vof ? vof->temperature() : thermo->T(); }
    const io::FieldData& temperatureData() const { return vof ? vof->temperatureData() : thermo->Tdata(); }
    // The region's mesh context, thermophysical model and (thermodynamic)
    // pressure: owned below for solid regions, the fluid solver's otherwise.
    fv::FvContext* ctx = nullptr;
    thermo::FluidThermo* thermo = nullptr;
    const fv::volScalarField* p = nullptr;
    Array<scalar> kappaB;  // conductivity on the boundary faces (coupled conditions)
    // OpenFOAM 13/14 anisotropic solid: walls take kappa = n & Kappa & n,
    // and those Kappa is not aligned with get the tangential heat flux
    // -((n & Kappa) - n (n & Kappa & n)) & grad(T) (qCorr) in their
    // coupled and external conditions.
    bool aniso13 = false;
    std::vector<char> unaligned;  // per patch
    Array<scalar> qCorrB;         // per boundary face, unaligned patches only
    // OpenFOAM 13 solids: the temperature as read, before the set-up update
    // of the coupled walls (function objects executed at the start see it).
    std::unique_ptr<fv::volScalarField> startT;
    // Solid regions.
    std::unique_ptr<io::Case> cs;
    std::unique_ptr<FvMesh> mesh;
    std::unique_ptr<fv::FvContext> ctxOwn;
    io::FieldData pdata;
    bool noPressureFile = false;  // a Foundation solid without 0/<region>/p
    std::unique_ptr<fv::volScalarField> pOwn;
    std::unique_ptr<thermo::FluidThermo> thermoOwn;
    std::unique_ptr<fv::FvSchemes> schemes;
    // solidFoam on a moving mesh (v2412 dynamicMotionSolverFvMesh): the
    // motion, its solver, the moved points, the mesh flux (swept volume /
    // deltaT) and PIMPLE meshFluxCorrection.
    std::unique_ptr<fv::MeshMotion> motion;
    std::unique_ptr<LaplacianMotion> lapMotion;
    std::unique_ptr<PolyMesh> moved;
    // A restart of a moving solid: moved holds the start time's points,
    // and the region's mesh geometry was built from them.
    bool movedFromRestart = false;
    Array<scalar> meshPhi;
    bool meshFluxCorr = false;
    std::vector<Vec3> stepStartPoints;
    label motionTimeIndex = -1;
    std::map<std::string, std::unique_ptr<linalg::LinearSolver>> solvers;
    std::vector<Coupling> couplings;
    std::vector<cht_detail::ExternalWall> externalWalls;
    std::vector<cht_detail::LumpedMassWall> lumpedWalls;
    std::unique_ptr<fv::volScalarField> rhoWall;  // density for thermalInertia (fluid regions)
    // humidityTemperatureCoupledMixed: the water film thickness
    // (<specie>Thickness, written; zero but on the condensing walls).
    std::unique_ptr<fv::volScalarField> film;
    label nNonOrthCorr = 0;
    // Solid regions: the initial residual of each field's first solution in
    // the current time step (OpenFOAM's solverPerformanceDict first()).
    std::map<std::string, scalar> firstResiduals;
    // This time step's solves of a solid region, by field (OpenFOAM 13's
    // solid energy is e), for its residuals function objects.
    std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>> performance;
    bool finalIter = false;  // final outer corrector of a transient step (the *Final solvers)
    bool steadyDdt = false;  // solid with ddt steadyState in a transient run: no ddt term
    fv::DdtScheme::Kind solidDdt = fv::DdtScheme::Kind::Euler;  // chtMultiRegionFoam solid ddt(rho,h) scheme
    // OpenFOAM 13/14 foamMultiRun: a solid with a time derivative in a case
    // whose fluids are steady (each module takes its own ddtSchemes).
    bool transientSolid = false;
    // solidFoam: energy solutions per outer corrector (PIMPLE nCorrectors;
    // 0: the nNonOrthogonalCorrectors loop). betavSolid: optional (1).
    label nCorr = 0;
    io::FieldData betavData;
    std::unique_ptr<fv::volScalarField> betav;
    // Finite-volume options of the region (heat sources, constraints) and
    // the density their sources are weighted with.
    std::unique_ptr<fv::volScalarField> rho;
    std::unique_ptr<fv::OptionsHost> optionsHost;
    std::unique_ptr<fv::FvOptions> options;
    // OpenFOAM 13 moving solid regions (constant/<region>/dynamicMeshDict):
    // the motion and the mesh at the current points.
    std::vector<Vec3> stepStart;  // its points at the start of the time step
    // A region whose non-conformal couples with other regions are stitched
    // again at each move (some region of the case moves).
    bool restitch = false;

    // The region's finite-volume options (the fluid solver's in a fluid).
    const fv::FvOptions* fvOptions() const { return fluid ? &fluid->fvOptions() : options.get(); }

    linalg::LinearSolver& linearSolver(const std::string& field) {
        auto it = solvers.find(field);
        if (it != solvers.end()) return *it->second;
        auto s = linalg::makeSolver(fv::solverControls(io::solverDict(cs->fvSolution(), field)));
        auto& ref = *s;
        solvers.emplace(field, std::move(s));
        return ref;
    }
};

// A meshToMesh swap of a foamMultiRun fluid region: the rebuilt solver's
// start (ChtMultiRegionSolver::swapRegionMeshes).
struct ChtMultiRegionSolver::ResumeState {
    std::unique_ptr<RunTime> time;
    double cpu0 = 0;
    struct RegionState {
        // The swapped fluid region's solver state (its mapped fields on the
        // new mesh).
        std::unique_ptr<solvers::ResumeState> fluid;
        // Solid regions: their fields now, and their mesh as read at the
        // start (a solid-body motion moves those points).
        std::shared_ptr<const io::CaseOverlay> overlay;
        // A moving solid: its mesh at the current points (before the step's
        // move), as its couples are stitched again.
        std::shared_ptr<const PolyMesh> moved;
    };
    std::map<std::string, RegionState> regions;
    std::string snapshotDir;
    ResumeState() = default;
    ResumeState(const ResumeState&) = delete;
    ResumeState& operator=(const ResumeState&) = delete;
    ~ResumeState() {
        if (snapshotDir.empty()) return;
        std::error_code ec;
        std::filesystem::remove_all(snapshotDir, ec);
    }
};

// The swapped fluid region's changer, which its rebuilt solver continues
// (mesh_to_mesh_change.cpp).
struct MeshToMeshChanger;
std::shared_ptr<MeshToMeshChanger>& carriedMeshToMesh();

namespace {

// The state a solver rebuilt after a region's mesh swap starts from (set
// by takeResumeState while the new solver is built).
ChtMultiRegionSolver::ResumeState*& carriedChtState() {
    static thread_local ChtMultiRegionSolver::ResumeState* s = nullptr;
    return s;
}

// The case overlay a region of a rebuilt solver reads (none otherwise),
// for the scope.
struct RegionOverlayScope {
    explicit RegionOverlayScope(std::shared_ptr<const io::CaseOverlay> o) {
        if (o) io::setCaseOverlay(std::move(o));
    }
    ~RegionOverlayScope() { io::setCaseOverlay(nullptr); }
    RegionOverlayScope(const RegionOverlayScope&) = delete;
    RegionOverlayScope& operator=(const RegionOverlayScope&) = delete;
};

}  // namespace

namespace {

// OpenFOAM 13 filmSurfaceVelocity: refValue = the fluid's face-cell
// velocity without its film-normal part; valueFraction = Ds/(muEff dc + Ds)
// with Ds = Cs rhoFluid |refValue - U| (Cs > 0), else the fluid's
// muEff dc in place of Ds.
void filmSurfaceVelocityKernel(label n, label start, const FvMeshView film, const FvMeshView fluid,
                               const label* toFluid, const Vec3* Ufluid, const scalar* rhoFluidB,
                               const scalar* muFluidB, const scalar* rhoThermoFluidB, const Vec3* UfilmB,
                               const scalar* muFilmB, const scalar* rhoFilmB, scalar Cs, Vec3* refValue,
                               scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - film.nInternalFaces;
            const label g = toFluid[k];
            const label gb = g - fluid.nInternalFaces;
            const Vec3 nf = film.Sf[f] / film.magSf[f];
            Vec3 ref = Ufluid[fluid.owner[g]];
            ref = ref - nf * dot(nf, ref);
            refValue[k] = ref;
            const scalar muByDelta = rhoFilmB[b] * (muFilmB[b] / rhoFilmB[b]) * film.deltaCoeffs[f];
            // The fluid's rho nuEff with the laminar nu = mu/(thermodynamic rho).
            const scalar D = Cs > scalar(0)
                                 ? Cs * rhoFluidB[gb] * mag(ref - UfilmB[b])
                                 : rhoFluidB[gb] * (muFluidB[gb] / rhoThermoFluidB[gb]) * fluid.deltaCoeffs[g];
            valueFraction[k] = D / (muByDelta + D);
        });
}

// The same with the fluid side's values already mapped to the film faces
// (decomposed runs whose film faces and fluid faces are on different
// processors): Uc the fluid face-cell velocity, dc the fluid face's
// deltaCoeffs, per film surface face.
void filmSurfaceVelocityMappedKernel(label n, label start, const FvMeshView film, const Vec3* Uc,
                                     const scalar* rhoFluid, const scalar* muFluid, const scalar* rhoThermoFluid,
                                     const scalar* dcFluid, const Vec3* UfilmB, const scalar* muFilmB,
                                     const scalar* rhoFilmB, scalar Cs, Vec3* refValue, scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - film.nInternalFaces;
            const Vec3 nf = film.Sf[f] / film.magSf[f];
            Vec3 ref = Uc[k];
            ref = ref - nf * dot(nf, ref);
            refValue[k] = ref;
            const scalar muByDelta = rhoFilmB[b] * (muFilmB[b] / rhoFilmB[b]) * film.deltaCoeffs[f];
            const scalar D = Cs > scalar(0) ? Cs * rhoFluid[k] * mag(ref - UfilmB[b])
                                            : rhoFluid[k] * (muFluid[k] / rhoThermoFluid[k]) * dcFluid[k];
            valueFraction[k] = D / (muByDelta + D);
        });
}

// mappedValue sampling another region's patch values (fromNeighbour).
void mapPatchValuesKernel(label n, label nInternalNbr, const label* toNbr, const Vec3* nbrB, Vec3* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = nbrB[toNbr[k] - nInternalNbr]; });
}

// mappedFilmPressure: the fluid's patch pressure on the film surface and in
// the cells next to it.
void mappedFilmPressureKernel(label n, label start, const FvMeshView film, label nInternalFluid, const label* toFluid,
                              const scalar* pFluidB, scalar* pB, scalar* pC) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const scalar v = pFluidB[toFluid[k] - nInternalFluid];
            pB[f - film.nInternalFaces] = v;
            pC[film.owner[f]] = v;
        });
}

// Radiation in a solid region: opaqueSolid adds nothing to the solid's
// energy equation (its constantAbsorptionEmission emissivity is read by the
// fluid walls' solidAbsorption); refuse other active models.
void refuseSolidRadiation(const io::Case& c, const std::string& region) {
    const std::string file = c.constantDir() + "/radiationProperties";
    if (!io::fileExists(file)) return;
    const io::Dictionary d = io::readDictionary(file, c.parseOptions());
    std::string model = "none";
    d.readIfPresent("radiationModel", model);
    if (!d.getOrDefault<bool>("radiation", true) || model == "none") return;
    if (model != "opaqueSolid")
        io::refuse("radiation",
                   "solid region " + region + ": radiation model " + model + " (opaqueSolid is supported)");
    const std::string ae = d.getOrDefault<std::string>("absorptionEmissionModel", "none");
    if (ae != "none" && ae != "constantAbsorptionEmission")
        io::refuse("radiation", "solid region " + region + ": absorptionEmissionModel " + ae +
                                    " (constantAbsorptionEmission is supported)");
    for (const char* key : {"scatterModel", "sootModel"}) {
        const std::string m = d.getOrDefault<std::string>(key, "none");
        if (m != "none")
            io::refuse("radiation", "solid region " + region + ": " + key + " " + m + " (none is supported)");
    }
}

// ----------------------------------------------------- jouleHeatingSource

// eqn.source += V sigma |grad V|^2 (Joule heating, explicit).
void addJouleHeatingKernel(fv::fvScalarMatrix& eqn, const scalar* sigma, const Vec3* g) {
    const fv::FvView v = eqn.context().view();
    scalar* src = eqn.source().data();
    parallel_for(eqn.context().nCells(), VELA_LAMBDA(label c) { src[c] += v.m.V[c] * dot(sigma[c] * g[c], g[c]); });
}

// jouleHeatingSource with an isotropic electrical conductivity: each time
// the energy equation is assembled, laplacian(sigma, V) = 0 is solved for
// the electric potential V ("jouleHeatingSource:V") and sigma |grad V|^2 is
// added to the equation. sigma is the field "jouleHeatingSource:sigma" read
// from the start time, or a Function1 of T (coefficient `sigma`).
class JouleHeatingSource : public fv::FvOption {
public:
    JouleHeatingSource(ChtMultiRegionSolver::Region& r, const std::string& name, const std::string& type,
                       const io::Dictionary& dict, const fv::OptionsHost& host);
    void addSup(fv::fvScalarMatrix& eqn, label fieldi) override;
    std::vector<io::FieldData> writeData() const override;
    // V or sigma by name (function objects); null for other names.
    const fv::volScalarField* field(const std::string& n) const {
        if (V_ && n == Vname_) return V_.get();
        if (sigma_ && n == sigmaName_) return sigma_.get();
        return nullptr;
    }

private:
    ChtMultiRegionSolver::Region& r_;
    std::string Vname_, sigmaName_;
    io::FieldData Vdata_, sigmaData_;
    std::unique_ptr<fv::volScalarField> V_, sigma_;
    std::unique_ptr<fv::Function1<scalar>> sigmaVsT_;
};

// OpenFOAM 14 solidElectricalConduction (fvModels of a solid region): in
// fvModel::correct, laplacian(sigma, phi) = 0 is solved for the electric
// potential phi (0/<region>/phi, solver "phi", nCorr + 1 solutions) and the
// current I is the flux of the last equation; the energy equation gets
// fvc::div(I*interpolate(phi)) (Joule heating). sigma is a constant or a
// fieldFunction of T (a Function1, evaluated on the cells and the patch
// faces from T as it stands before the equations are assembled).
class SolidElectricalConduction : public fv::FvOption {
public:
    SolidElectricalConduction(ChtMultiRegionSolver::Region& r, const std::string& name, const std::string& type,
                              const io::Dictionary& dict, const fv::OptionsHost& host);
    void correctModel() override;
    void addSup(fv::fvScalarMatrix& eqn, label fieldi) override;
    std::vector<io::FieldData> writeData() const override;
    ~SolidElectricalConduction() override;

private:
    ChtMultiRegionSolver::Region& r_;
    io::FieldData phiData_;
    // phi, sigma, the current I and (from the first energy equation on)
    // the heating div(I*interpolate(phi)) are registered in the region, as
    // OpenFOAM's, for function objects.
    std::unique_ptr<fv::volScalarField> phi_, sigma_, heating_;
    std::unique_ptr<fv::surfaceScalarField> I_;
    std::unique_ptr<fv::Function1<scalar>> sigmaVsT_;
    bool writeSigma_ = false;
};

// ------------------------------------------------ interRegion heat transfer

using RegionList = std::vector<std::unique_ptr<ChtMultiRegionSolver::Region>>;

// interRegionHeatTransferModel (constantHeatTransfer, variableHeatTransfer,
// tabulatedHeatTransfer): heat exchanged between the cells of two regions
// that overlap in space (a porous heat exchanger and the air through it).
// Each cell takes the neighbour temperature mapped with cell-volume weights
// (Tmapped, its own T where it overlaps nothing) and the energy equation
// gets htc*(Tmapped - T) per unit volume. semiImplicit splits the source as
// htc*(Tmapped - T) + htc/Cp*h - fvm::Sp(htc/Cp, h).
//
// The master computes htc (W/m^3/K) once per time step, when either model
// of the pair first assembles its energy equation:
//   constant   htcConst*AoV (fields of the start time)
//   variable   AoV * mapped(Nu kappaEff/ds) of the neighbour fluid, with
//              Nu = a Re^b Pr^c, Re = |U| ds rho/mut, kappaEff = Cp (alpha
//              + alphat)
//   tabulated  AoV * table(|U|, mapped |U_nbr|), an interpolation2DTable
// The slave (master false) takes the master's htc, mapped the same way.
class InterRegionHeatTransfer : public fv::FvOption {
public:
    enum Kind { constant, variable, tabulated };
    InterRegionHeatTransfer(ChtMultiRegionSolver::Region& r, const RegionList& regions, const std::string& name,
                            const std::string& type, const io::Dictionary& dict, const fv::OptionsHost& host);
    void addSup(fv::fvScalarMatrix& eqn, label fieldi) override;

    const fv::OptionsHost& host() const { return host_; }
    bool master() const { return master_; }
    Kind kind() const { return kind_; }
    const std::string& nbrRegionName() const { return nbrRegionName_; }

private:
    void readFoundation(const io::Dictionary& c, const std::string& where);
    void initialise();
    // Master: htc of the current time step (computed once per step).
    void correctHtc();
    // Neighbour cell values mapped to this region's cells (0 where nothing
    // overlaps).
    std::vector<double> mapped(const std::vector<double>& nbrValues) const;
    double tableValue(double x, double y) const;

    ChtMultiRegionSolver::Region& r_;
    const RegionList& regions_;
    Kind kind_ = constant;
    std::string nbrRegionName_, nbrModelName_;
    bool master_ = true, semiImplicit_ = false;
    // OpenFOAM 13's interRegionHeatTransfer: intersection weights (overlap
    // over the cell's volume, not normalised), Tnbr = sum w Tn + (1 - sum w)
    // T, the master's htc*Av times its overlap fraction, semiImplicit by Cpv.
    bool foundation_ = false;
    bool ready_ = false;
    ChtMultiRegionSolver::Region* nbr_ = nullptr;
    InterRegionHeatTransfer* nbrModel_ = nullptr;
    // Cell-volume weights of the neighbour cells overlapping each cell.
    std::vector<label> offH_, cellsH_;
    std::vector<double> wH_;
    Array<label> offsets_, cells_;
    Array<scalar> weights_;
    // Decomposed runs (OpenFOAM 13 form): the weights index the neighbour
    // region's cells of every processor (in rank order); its temperatures
    // and the master's htc*Av are gathered before use.
    bool global_ = false;
    Array<scalar> TnbrAll_;
    std::vector<double> AoV_, htcHost_;
    std::vector<double> htcAvHost_;  // OpenFOAM 13 master: htc*Av without the overlap mask
    Array<scalar> htc_;
    bool slaveMapped_ = false;  // neighbour (not master): htc_ mapped at least once
    double htcTime_ = std::numeric_limits<double>::quiet_NaN();
    // variableHeatTransfer coefficients.
    double a_ = 0, b_ = 0, c_ = 0, ds_ = 0, Pr_ = 0;
    // tabulatedHeatTransfer: rows (x, [(y, value)]), clamped out of bounds.
    std::vector<std::pair<double, std::vector<std::pair<double, double>>>> table_;
};

}  // namespace

namespace {

double cpuSeconds() { return static_cast<double>(std::clock()) / CLOCKS_PER_SEC; }

// constant/regionProperties: regions ( fluid (a b) solid (c d) ).
std::vector<std::pair<std::string, std::vector<std::string>>> readRegionProperties(const io::Case& c) {
    const std::string file = c.dir() + "/constant/regionProperties";
    // OpenFOAM Foundation (foamMultiRun): regionSolvers { <region> fluid|solid; }
    // in the controlDict, in its order.
    if (const io::Dictionary* rs = c.control().dict.findDict("regionSolvers");
        rs && io::foundationDialect() && !io::fileExists(file)) {
        std::vector<std::pair<std::string, std::vector<std::string>>> out;
        for (const io::Entry* e : rs->entries()) {
            e->markUsed();
            std::string type = rs->get<std::string>(e->keyword());
            // multicomponentFluid: a fluid region with species.
            // compressibleVoF: a two-phase fluid region.
            // multiphaseEuler: an Euler-Euler fluid region.
            if (type == "multicomponentFluid" || type == "compressibleVoF" || type == "multiphaseEuler") type = "fluid";
            // solidDisplacement: a solid region whose displacement is solved
            // after the energy (Region::disp).
            if (type == "solidDisplacement") type = "solid";
            auto it = std::find_if(out.begin(), out.end(), [&](const auto& g) { return g.first == type; });
            if (it == out.end()) {
                out.push_back({type, {}});
                it = out.end() - 1;
            }
            it->second.push_back(e->keyword());
        }
        return out;
    }
    if (!io::fileExists(file))
        throw std::runtime_error("constant/regionProperties not found: a multi-region case lists its regions there");
    const io::Dictionary d = io::readDictionary(file, c.parseOptions());
    const io::TokenList& ts = d.lookupStream("regions");
    std::vector<std::pair<std::string, std::vector<std::string>>> out;
    using T = io::Token::Type;
    std::size_t i = 0;
    auto punct = [&](char ch) { return i < ts.size() && ts[i].type == T::Punctuation && ts[i].punct == ch; };
    if (!punct('(')) throw std::runtime_error(file + ": regions must be a list ( type (names) ... )");
    ++i;
    while (i < ts.size() && !punct(')')) {
        if (ts[i].type != T::Word) throw std::runtime_error(file + ": expected a region type in regions");
        std::pair<std::string, std::vector<std::string>> group{ts[i].text, {}};
        ++i;
        if (!punct('(')) throw std::runtime_error(file + ": expected ( after " + group.first);
        ++i;
        while (i < ts.size() && !punct(')')) {
            if (ts[i].type != T::Word && ts[i].type != T::String)
                throw std::runtime_error(file + ": expected a region name in " + group.first);
            group.second.push_back(ts[i].text);
            ++i;
        }
        ++i;  // ')'
        out.push_back(std::move(group));
    }
    return out;
}

// Mixed coefficients of the coupled temperature condition
// (turbulentTemperatureCoupledBaffleMixed, turbulentTemperatureRadCoupledMixed):
// refValue = T of the neighbour's face cell, valueFraction =
// nbrKDelta/(nbrKDelta + myKDelta) with KDelta = kappa*deltaCoeffs, refGrad
// = (qr + qrNbr)/kappa (0 without radiative fluxes). With layers between
// the regions (contactRes), nbrKDelta is the layers' conductance and
// refValue the neighbour's wall temperature, as v1912; with layersInSeries
// (v2412) the layers and the neighbour's kappa*deltaCoeffs act in series
// and refValue stays the neighbour's face-cell temperature.
// v2412 layered conductance of turbulentTemperatureCoupledBaffleMixed:
// kappa -> 1/(1/(kappa deltaCoeffs) + R)/deltaCoeffs, then times
// deltaCoeffs again (OpenFOAM's operation order).
VELA_HD inline scalar baffleLayeredKDelta(scalar kappa, scalar delta, scalar R) {
    if (!(R > 0)) return kappa * delta;
    scalar kd = kappa * delta;
    kd = scalar(1) / kd;
    kd += R;
    kd = scalar(1) / kd;
    return (kd / delta) * delta;
}

void coupledTemperatureKernel(label n, label start, const FvMeshView me, const FvMeshView nbr, const scalar* kappaMeB,
                              const scalar* kappaNbrB, scalar contactRes, bool layersInSeries, const scalar* TNbrC,
                              const scalar* TNbrB, const label* nbrFace, const scalar* qrMeB, const scalar* qrNbrB,
                              scalar* refValue, scalar* refGrad, scalar* valueFraction, bool baffleLayers = false,
                              scalar layerR = 0, scalar nbrLayerR = 0, scalar hOwn = 0, scalar hNbr = 0,
                              const scalar* hMeF = nullptr, const scalar* hNbrF = nullptr,
                              const scalar* qsF = nullptr, bool qsFirst = true, scalar qrRelax = 1,
                              scalar* qrPrev = nullptr, const scalar* qCorrMeB = nullptr,
                              const scalar* qCorrNbrB = nullptr) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - me.nInternalFaces;
            const label g = nbrFace[k];
            const label gb = g - nbr.nInternalFaces;
            if (baffleLayers) {
                const scalar KD = baffleLayeredKDelta(kappaMeB[b], me.deltaCoeffs[f], layerR);
                const scalar KN = baffleLayeredKDelta(kappaNbrB[gb], nbr.deltaCoeffs[g], nbrLayerR);
                refValue[k] = TNbrC[nbr.owner[g]];
                refGrad[k] = 0;
                valueFraction[k] = KN / (KN + KD);
                return;
            }
            const scalar KDelta = kappaMeB[b] * me.deltaCoeffs[f];
            scalar kn = kappaNbrB[gb] * nbr.deltaCoeffs[g];
            if (hNbr > 0) kn *= hNbr / (hNbr + kn);
            if (hOwn > 0) kn *= hOwn / (hOwn + kn);
            // displacementGap h: the neighbour's on its own sums first, then
            // this side's on the mapped ones.
            if (hNbrF) kn = kn * hNbrF[k] / (hNbrF[k] + kn);
            if (hMeF) kn = kn * hMeF[k] / (hMeF[k] + kn);
            const bool wallT = contactRes > 0 && !layersInSeries;
            const scalar nbrKDelta =
                contactRes > 0 ? (layersInSeries ? kn * contactRes / (kn + contactRes) : contactRes) : kn;
            refValue[k] = wallT ? TNbrB[gb] : TNbrC[nbr.owner[g]];
            scalar q = 0;
            if (qsF && qsFirst) q += qsF[k];
            if (qrMeB) q += qrMeB[b];
            if (qrNbrB) q += qrNbrB[gb];
            if (qrPrev) {
                q = qrRelax * q + (1 - qrRelax) * qrPrev[k];
                qrPrev[k] = q;
            }
            if (qsF && !qsFirst) q += qsF[k];
            refGrad[k] = q / kappaMeB[b];
            valueFraction[k] = nbrKDelta / (nbrKDelta + KDelta);
            // OpenFOAM 13/14: the anisotropic flux corrections of both sides
            // enter the reference value, (sum kappa T/delta + qCorr)/sum
            // kappa/delta.
            scalar qc = 0;
            if (qCorrMeB) qc += qCorrMeB[b];
            if (qCorrNbrB) qc += qCorrNbrB[gb];
            if (qCorrMeB || qCorrNbrB) refValue[k] = (nbrKDelta * refValue[k] + qc) / nbrKDelta;
        });
}

// The same with the neighbour's values already gathered per face
// (decomposed runs).
void coupledTemperatureGatheredKernel(label n, label start, const FvMeshView me, const scalar* kappaMeB,
                                      scalar contactRes, bool layersInSeries, const scalar* nbrT,
                                      const scalar* nbrKDeltaF, const scalar* qrMeB, const scalar* nbrQrF,
                                      scalar* refValue, scalar* refGrad, scalar* valueFraction,
                                      bool baffleLayers = false, scalar layerR = 0, scalar nbrLayerR = 0,
                                      scalar hOwn = 0, scalar hNbr = 0, const scalar* qsF = nullptr,
                                      bool qsFirst = true, scalar qrRelax = 1, scalar* qrPrev = nullptr,
                                      const scalar* qCorrF = nullptr) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - me.nInternalFaces;
            if (baffleLayers) {
                // The neighbour's kappa*deltaCoeffs arrives gathered: its
                // layers apply to that product (the kappa round trip of
                // the serial form is left out, an ulp at most).
                const scalar KD = baffleLayeredKDelta(kappaMeB[b], me.deltaCoeffs[f], layerR);
                scalar KN = nbrKDeltaF[k];
                if (nbrLayerR > 0) KN = scalar(1) / (scalar(1) / KN + nbrLayerR);
                refValue[k] = nbrT[k];
                refGrad[k] = 0;
                valueFraction[k] = KN / (KN + KD);
                return;
            }
            const scalar KDelta = kappaMeB[b] * me.deltaCoeffs[f];
            scalar kn = nbrKDeltaF[k];
            if (hNbr > 0) kn *= hNbr / (hNbr + kn);
            if (hOwn > 0) kn *= hOwn / (hOwn + kn);
            const scalar nbrKDelta =
                contactRes > 0 ? (layersInSeries ? kn * contactRes / (kn + contactRes) : contactRes) : kn;
            refValue[k] = nbrT[k];
            scalar q = 0;
            if (qsF && qsFirst) q += qsF[k];
            if (qrMeB) q += qrMeB[b];
            if (nbrQrF) q += nbrQrF[k];
            if (qrPrev) {
                q = qrRelax * q + (1 - qrRelax) * qrPrev[k];
                qrPrev[k] = q;
            }
            if (qsF && !qsFirst) q += qsF[k];
            refGrad[k] = q / kappaMeB[b];
            valueFraction[k] = nbrKDelta / (nbrKDelta + KDelta);
            // Both sides' anisotropic flux corrections (per face, the
            // neighbour's mapped).
            if (qCorrF) refValue[k] = (nbrKDelta * refValue[k] + qCorrF[k]) / nbrKDelta;
        });
}

// thermalInertia (turbulentTemperatureRadCoupledMixed): with mCpDt =
// Cp rho/(deltaCoeffs dt) of each side's wall, alpha = nbrKDelta + mCpDt +
// mCpDtNbr: valueFraction = alpha/(alpha + KDelta), refValue = (nbrKDelta
// Tnbr + (mCpDt + mCpDtNbr) Told)/alpha (refGrad unchanged).
void coupledInertiaKernel(label n, label start, const FvMeshView me, const FvMeshView nbr,
                          thermo::FluidThermo::MixtureView tpMe, thermo::FluidThermo::MixtureView tpNbr,
                          const scalar* pMeB, const scalar* TMeB, const scalar* rhoMeB, const scalar* pNbrB,
                          const scalar* TNbrB, const scalar* rhoNbrB, const scalar* kappaMeB, const scalar* kappaNbrB,
                          scalar contactRes, const scalar* TNbrC, const label* nbrFace, const scalar* Told, scalar rDt,
                          scalar* refValue, scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - me.nInternalFaces;
            const label g = nbrFace[k];
            const label gb = g - nbr.nInternalFaces;
            const scalar KDelta = kappaMeB[b] * me.deltaCoeffs[f];
            const scalar nbrKDelta = contactRes > 0 ? contactRes : kappaNbrB[gb] * nbr.deltaCoeffs[g];
            const scalar Tn = contactRes > 0 ? TNbrB[gb] : TNbrC[nbr.owner[g]];
            const scalar mCpDt = tpMe.face(b).Cp(pMeB[b], TMeB[b]) * rhoMeB[b] / me.deltaCoeffs[f] * rDt;
            const scalar mCpDtNbr = tpNbr.face(gb).Cp(pNbrB[gb], TNbrB[gb]) * rhoNbrB[gb] / nbr.deltaCoeffs[g] * rDt;
            const scalar alpha = nbrKDelta + mCpDt + mCpDtNbr;
            valueFraction[k] = alpha / (alpha + KDelta);
            refValue[k] = (nbrKDelta * Tn + (mCpDt + mCpDtNbr) * Told[k]) / alpha;
        });
}

// The neighbour side's wall heat capacity per area, Cp rho/deltaCoeffs, on
// the n faces of its patch (thermalInertia in decomposed runs: gathered
// from every processor; rDt is applied on the receiving side, in the order
// of coupledInertiaKernel).
void wallHeatCapacityKernel(label n, label start, const FvMeshView m, thermo::FluidThermo::MixtureView tp,
                            const scalar* pB, const scalar* TB, const scalar* rhoB, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - m.nInternalFaces;
            out[k] = tp.face(b).Cp(pB[b], TB[b]) * rhoB[b] / m.deltaCoeffs[f];
        });
}

// coupledInertiaKernel with the neighbour values gathered: nbrTC (its face
// cells' T), nbrTB (its wall T), nbrKD (its kappa deltaCoeffs) and nbrMCp
// (wallHeatCapacityKernel) of each face's neighbour face.
void coupledInertiaGatheredKernel(label n, label start, const FvMeshView me, thermo::FluidThermo::MixtureView tpMe,
                                  const scalar* pMeB, const scalar* TMeB, const scalar* rhoMeB, const scalar* kappaMeB,
                                  scalar contactRes, const scalar* nbrTC, const scalar* nbrTB, const scalar* nbrKD,
                                  const scalar* nbrMCp, const scalar* Told, scalar rDt, scalar* refValue,
                                  scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - me.nInternalFaces;
            const scalar KDelta = kappaMeB[b] * me.deltaCoeffs[f];
            const scalar nbrKDelta = contactRes > 0 ? contactRes : nbrKD[k];
            const scalar Tn = contactRes > 0 ? nbrTB[k] : nbrTC[k];
            const scalar mCpDt = tpMe.face(b).Cp(pMeB[b], TMeB[b]) * rhoMeB[b] / me.deltaCoeffs[f] * rDt;
            const scalar mCpDtNbr = nbrMCp[k] * rDt;
            const scalar alpha = nbrKDelta + mCpDt + mCpDtNbr;
            valueFraction[k] = alpha / (alpha + KDelta);
            refValue[k] = (nbrKDelta * Tn + (mCpDt + mCpDtNbr) * Told[k]) / alpha;
        });
}

// out[k] = in[b0 + k] for the n faces of a patch.
void copyPatchKernel(label n, label b0, const scalar* in, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = in[b0 + k]; });
}

// The values of a patch's face cells: out[k] = cells[owner[start + k]].
void faceCellsKernel(label n, label start, const FvMeshView m, const scalar* cells, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = cells[m.owner[start + k]]; });
}
void faceCellsVecKernel(label n, label start, const FvMeshView m, const Vec3* cells, Vec3* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = cells[m.owner[start + k]]; });
}
// deltaCoeffs of a patch's faces.
void patchDeltaCoeffsKernel(label n, label start, const FvMeshView m, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = m.deltaCoeffs[start + k]; });
}
// For each face of a coupled patch, the neighbour's conductivity, deltaCoeffs
// and face-cell temperature (the sampled neighbour face nbrFace[k]).
void neighbourFacesKernel(label n, const FvMeshView nbr, const label* nbrFace, const scalar* kappaNbrB,
                          const scalar* TNbrC, scalar* K, scalar* dc, scalar* Tc) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label g = nbrFace[k];
            K[k] = kappaNbrB[g - nbr.nInternalFaces];
            dc[k] = nbr.deltaCoeffs[g];
            Tc[k] = TNbrC[nbr.owner[g]];
        });
}

// externalWallHeatFluxTemperature (OpenFOAM.com): the mixed coefficients
// of each face (fv::externalWallFace: the v1912 or v2412 form).
void externalWallKernel(label n, label start, const FvMeshView m, int mode, const scalar* kappaB, const scalar* TB,
                        scalar Qflux, const scalar* q, const scalar* h, scalar Ta, scalar solidRes, scalar emissivity,
                        scalar sigma, const scalar* qrB, scalar qrRelaxation, scalar* qrPrevious, scalar relaxation,
                        scalar* refValue, scalar* refGrad, scalar* valueFraction) {
    // externalWallHeatFluxTemperature rules by the release that changed them
    // (fv::externalWallFace).
    const int esi = io::esiSince(2406) ? 2406 : io::esiSince(2212) ? 2212 : io::esiSince(2006) ? 2006 : 0;
    const scalar hSmall = esi >= 2006 ? (sizeof(scalar) == 8 ? scalar(1e-300) : scalar(1e-37)) : scalar(0);
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - m.nInternalFaces;
            scalar qr = 0;
            if (qrB) {
                qr = qrRelaxation * qrB[b] + (1 - qrRelaxation) * qrPrevious[k];
                qrPrevious[k] = qr;
            }
            const fv::ExternalWallFace c =
                fv::externalWallFace(esi, mode, TB[b], kappaB[b], kappaB[b] * m.deltaCoeffs[f], Qflux,
                                     q ? q[k] : scalar(0), h ? h[k] : scalar(0), Ta, solidRes, emissivity, sigma, qr,
                                     relaxation, refValue[k], valueFraction[k], hSmall);
            valueFraction[k] = c.valueFraction;
            refValue[k] = c.refValue;
            refGrad[k] = c.refGrad;
        });
}

// externalTemperature (OpenFOAM 13): heat fluxes sumq (power over the area,
// flux, relaxed radiative flux) and an effective coefficient hEff (h plus
// linearised radiation to Ta, in series with the layers) give the mixed
// coefficients; hasH/hasQ say whether either is present.
void foundationExternalWallKernel(label n, label start, const FvMeshView m, const scalar* kappaB, const scalar* TB,
                                  const scalar* TC, bool hasQ, scalar q0, const scalar* qrB, scalar qrRelaxation,
                                  scalar* qrPrevious, bool hasH, scalar h, scalar emissivity, scalar sigma, scalar Ta,
                                  scalar layerRes, scalar relaxation, scalar* refValue, scalar* refGrad,
                                  scalar* valueFraction) {
    const scalar tiny = std::numeric_limits<scalar>::epsilon() > scalar(1e-10) ? scalar(1e-6) : scalar(1e-15);
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - m.nInternalFaces;
            const scalar Tp = TB[b];
            scalar sumq = q0;
            if (qrB) {
                const scalar qr = qrRelaxation * qrB[b] + (1 - qrRelaxation) * qrPrevious[k];
                qrPrevious[k] = qr;
                sumq += qr;
            }
            const bool anyQ = hasQ || qrB != nullptr;
            scalar hEff = h;
            hEff += emissivity * sigma * (Ta * Ta + Tp * Tp) * (Ta + Tp);
            if (hasH && layerRes > 0) hEff = 1 / (1 / hEff + layerRes);
            const scalar kd = kappaB[b] * m.deltaCoeffs[f];
            const scalar kps = hasH ? kd + hEff : kd;
            scalar vf = hasH ? hEff / kps : scalar(0);
            scalar rv = 0;
            if (hasH) {
                const scalar a = hEff * Ta, c = tiny * kd * TC[m.owner[f]];
                const scalar d = tiny * kd;
                rv = (a > c ? a : c) / (hEff > d ? hEff : d);
            }
            if (anyQ) rv += sumq / kps;
            const scalar rg = anyQ ? sumq * m.deltaCoeffs[f] / kps : scalar(0);
            if (relaxation != 1) {
                const scalar f0 = vf;
                vf = 1 - relaxation * (1 - f0);
                rv = (f0 * relaxation * rv + (1 - relaxation) * Tp) / vf;
            }
            valueFraction[k] = vf;
            refValue[k] = rv;
            refGrad[k] = rg;
        });
}

// lumpedMassWallTemperature: the heat flux kappa*snGrad(T) of each face
// times its area (snGrad from the mixed coefficients, value fraction 1).
scalar lumpedWallHeat(label n, label start, const FvMeshView m, const scalar* kappaB, const scalar* TC,
                      const scalar* refValue) {
    return parallel_sum<scalar>(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            return (kappaB[f - m.nInternalFaces] * ((refValue[k] - TC[m.owner[f]]) * m.deltaCoeffs[f])) * m.magSf[f];
        });
}

// Tp += dT; refValue = Tp, refGrad 0, valueFraction 1.
void lumpedWallKernel(label n, label b0, scalar dT, scalar* TB, scalar* refValue, scalar* refGrad,
                      scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            TB[b0 + k] += dT;
            refValue[k] = TB[b0 + k];
            refGrad[k] = 0;
            valueFraction[k] = 1;
        });
}

// Face-cell T (the wall T with layers between the regions) and
// kappa*deltaCoeffs of the faces [start, start+n).
void sampleFacesKernel(label n, label start, const FvMeshView m, const scalar* kappaB, const scalar* TC,
                       const scalar* TB, bool wallT, scalar* T, scalar* KDelta) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            T[k] = wallT ? TB[f - m.nInternalFaces] : TC[m.owner[f]];
            KDelta[k] = kappaB[f - m.nInternalFaces] * m.deltaCoeffs[f];
        });
}

// Conductivity on the boundary faces: kappa(p, T) of a solid
// (kappaMethod solidThermo); kappa + Cp alphat of a fluid (kappaMethod
// fluidThermo: the turbulence model's kappaEff, alphat null when laminar).
void boundaryKappaKernel(label nb, thermo::FluidThermo::MixtureView mv, const scalar* pB, const scalar* TB,
                         const scalar* alphatB, scalar* out) {
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            // A multi-component fluid: the mixture at the face's composition.
            const thermo::ThermoProperties tp = mv.face(b);
            const scalar k = tp.kappa(pB[b], TB[b]);
            out[b] = alphatB ? k + tp.Cp(pB[b], TB[b]) * alphatB[b] : k;
        });
}

// kappa + Cp alphat from stored alpha = kappa/Cp and Cp.
void storedKappaKernel(label nb, const scalar* alphaB, const scalar* CpB, const scalar* alphatB, scalar* out) {
    parallel_for(
        nb, VELA_LAMBDA(label b) { out[b] = CpB[b] * alphaB[b] + (alphatB ? CpB[b] * alphatB[b] : scalar(0)); });
}

// kappa/Cp(p, T) with a tensor conductivity.
void anisotropicAlphaKernel(label n, thermo::ThermoProperties tp, SymmTensor K, const scalar* p, const scalar* T,
                            SymmTensor* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = K / tp.Cp(p[i], T[i]); });
}

// pureZoneMixture: kappa/Cp of each cell's zone; boundary faces take their
// cell's value (zeroGradient).
void zoneAnisotropicAlphaKernel(const fv::FvContext& ctx, thermo::FluidThermo::MixtureView mv, const SymmTensor* Kz,
                                const int* zone, const scalar* p, const scalar* T, SymmTensor* oc, SymmTensor* ob) {
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = Kz[zone[c]] / mv.cell(c).Cp(p[c], T[c]); });
    const FvMeshView m = ctx.mesh().view();
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = oc[m.owner[m.nInternalFaces + b]]; });
}

// source += V (lapA - lapK): the matrix less fvc::laplacian(A, h) plus
// fvc::laplacian(K, T).
void zoneDiffusionSourceKernel(const FvMeshView m, const scalar* lapA, const scalar* lapK, scalar* S) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            S[c] += m.V[c] * lapA[c];
            S[c] -= m.V[c] * lapK[c];
        });
}

// gamma_n |Sf| of each boundary face: n & gamma_f & n from the face tensors
// (when given), else the scalar boundary values.
void boundaryNormalGammaKernel(const fv::FvView v, const SymmTensor* Af, const scalar* gB, scalar* out) {
    parallel_for(
        v.nActiveBoundaryFaces, VELA_LAMBDA(label b) {
            const label f = v.m.nInternalFaces + b;
            if (Af) {
                const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
                out[b] = dot(dot(n, Af[f]), n) * v.m.magSf[f];
            } else {
                out[b] = gB[b] * v.m.magSf[f];
            }
        });
}

// d[b] = gamma_n |Sf| (snGrad from the coefficients - snGrad from the face
// values) on a patch's faces: what replaces fvc::laplacian(gamma, h)'s
// normal boundary flux from the stored face values by OpenFOAM's one.
void zoneCoefficientFluxKernel(const FvMeshView m, label start, label b0, label n, const scalar* gn, const scalar* hc,
                               const scalar* hb, const scalar* vf, const scalar* rv, const scalar* rg, scalar* d) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k, b = b0 + k, c = m.owner[f];
            const scalar dc = m.deltaCoeffs[f];
            const scalar coeff = vf[k] * (rv[k] - hc[c]) * dc + (scalar(1) - vf[k]) * rg[k];
            d[b] = gn[b] * (coeff - (hb[b] - hc[c]) * dc);
        });
}

// S[c] += the d of the cell's boundary faces, in the cell's face order.
void addBoundaryFaceSumsKernel(const FvMeshView m, const scalar* d, scalar* S) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            scalar sum = 0;
            for (label i = m.cellFaceOffsets[c]; i < m.cellFaceOffsets[c + 1]; ++i) {
                const label f = m.cellFaces[i];
                if (f >= m.nInternalFaces) sum += d[f - m.nInternalFaces];
            }
            S[c] += sum;
        });
}

// The conductivity of each cell's and boundary face's zone.
void zoneKappaKernel(const fv::FvContext& ctx, thermo::FluidThermo::MixtureView mv, const scalar* pC, const scalar* TC,
                     const scalar* pB, const scalar* TB, scalar* kc, scalar* kb) {
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { kc[c] = mv.cell(c).kappa(pC[c], TC[c]); });
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { kb[b] = mv.face(b).kappa(pB[b], TB[b]); });
}

// OpenFOAM 14 zonalMixture in decomposed runs: the thermo evaluates a
// processor face's properties with its own cell's zone (patchFaceComposition
// = the face owner's zone) at the face's p and T (the neighbour cell's), and
// the processor patch keeps those values, so the face's linear
// interpolation of gamma (kappa, or alpha = kappa/Cv) takes that value on
// the neighbour side, not the neighbour's own zone. Ghost slots
// [nc + g0, nc + g1) are the processor ones.
void zoneProcessorFaceGammaKernel(const FvMeshView m, thermo::FluidThermo::MixtureView mv, label g0, label g1,
                                  bool kappa, const scalar* p, const scalar* T, const scalar* gC, const scalar* gB,
                                  scalar* gf) {
    parallel_for(
        m.nFaces, VELA_LAMBDA(label f) {
            if (f >= m.nInternalFaces) {
                gf[f] = gB[f - m.nInternalFaces];
                return;
            }
            const label o = m.owner[f], n = m.neighbour[f];
            scalar gn = gC[n];
            if (n >= m.nCells && n - m.nCells >= g0 && n - m.nCells < g1)
                gn = kappa ? mv.cell(o).kappa(p[n], T[n]) : mv.cell(o).alphah(p[n], T[n]);
            const scalar w = m.weights[f];
            gf[f] = w * (gC[o] - gn) + gn;
        });
}

// OpenFOAM's solid energy is e; Vela's variable may differ from it by
// d = he - e (p/rho for an enthalpy), a cell value, so the processor faces
// keep OpenFOAM's e there and the neighbour's d. Before the first energy
// solution the face's e is the one the thermo made from the face's p and
// T with its own cell's zone (fromT: hg = he ghost). After it,
// he.correctBoundaryConditions() gives the face the neighbour cell's e and
// the thermo inverts that with the face's own zone (heSolidThermo: T_patch
// = THE(he_patch)), so -fvc::laplacian(kappa, T) sees that T (hg = T
// ghost). Slot g - g0 for each processor ghost g; dN = the ghost's d.
void zoneProcessorGhostKernel(const FvMeshView m, thermo::FluidThermo::MixtureView mv, label g0, label g1, bool fromT,
                              const scalar* p, const scalar* he, const scalar* T, const scalar* dN, scalar* hg) {
    parallel_for(
        m.nInternalFaces, VELA_LAMBDA(label f) {
            const label n = m.neighbour[f];
            if (n < m.nCells || n - m.nCells < g0 || n - m.nCells >= g1) return;
            const auto th = mv.cell(m.owner[f]);
            if (fromT) {
                hg[n - m.nCells - g0] = th.Es(p[n], T[n]) + dN[n];
            } else {
                const scalar e = he[n] - dN[n];
                hg[n - m.nCells - g0] = th.THE(e + th.HE(p[n], T[n]) - th.Es(p[n], T[n]), p[n], T[n]);
            }
        });
}

// v2606 pureZoneMixture in decomposed runs. heSolidThermo also takes a
// processor face's properties from its own cell's zone, and solidFoam
// corrects the thermo after every energy solution. Before the first one the
// face's he is the one the thermo made from the face T (the neighbour
// cell's, as read) with the own zone: hg = he ghost. After it, the solved
// he gives the face the neighbour cell's he and the thermo inverts it with
// the own zone (T_patch = THE(he_patch)): hg = T ghost. Slot g - g0 for
// each processor ghost g.
void zoneProcessorGhostEsiKernel(const FvMeshView m, thermo::FluidThermo::MixtureView mv, label g0, label g1,
                                 bool fromT, const scalar* p, const scalar* he, const scalar* T, scalar* hg) {
    parallel_for(
        m.nInternalFaces, VELA_LAMBDA(label f) {
            const label n = m.neighbour[f];
            if (n < m.nCells || n - m.nCells < g0 || n - m.nCells >= g1) return;
            const auto th = mv.cell(m.owner[f]);
            hg[n - m.nCells - g0] = fromT ? th.HE(p[n], T[n]) : th.THE(he[n], p[n], T[n]);
        });
}

// v2606 Cp() on a processor face: the own zone's Cp at the face's p and T,
// which the face keeps as its neighbour value (Cp() is never evaluated).
// Written into the processor ghost slots of cp (nCells + ghosts).
void zoneProcessorCpEsiKernel(const FvMeshView m, thermo::FluidThermo::MixtureView mv, label g0, label g1,
                              const scalar* p, const scalar* T, scalar* cp) {
    parallel_for(
        m.nInternalFaces, VELA_LAMBDA(label f) {
            const label n = m.neighbour[f];
            if (n < m.nCells || n - m.nCells < g0 || n - m.nCells >= g1) return;
            cp[n] = mv.cell(m.owner[f]).Cp(p[n], T[n]);
        });
}

// v2606 kappa() = Cp() alpha: on a processor face the neighbour value is
// the own zone's Cp at the face's p and T times the neighbour cell's alpha.
void zoneProcessorKappaEsiKernel(const FvMeshView m, thermo::FluidThermo::MixtureView mv, label g0, label g1,
                                 const scalar* p, const scalar* T, const scalar* alpha, const scalar* kC,
                                 const scalar* kB, scalar* kf) {
    parallel_for(
        m.nFaces, VELA_LAMBDA(label f) {
            if (f >= m.nInternalFaces) {
                kf[f] = kB[f - m.nInternalFaces];
                return;
            }
            const label o = m.owner[f], n = m.neighbour[f];
            scalar kn = kC[n];
            if (n >= m.nCells && n - m.nCells >= g0 && n - m.nCells < g1) kn = mv.cell(o).Cp(p[n], T[n]) * alpha[n];
            const scalar w = m.weights[f];
            kf[f] = w * (kC[o] - kn) + kn;
        });
}

// he - e per cell, ghosts included after updateGhosts().
void zoneHeMinusEKernel(label nc, thermo::FluidThermo::MixtureView mv, const scalar* p, const scalar* he,
                        const scalar* T, scalar* d) {
    parallel_for(nc, VELA_LAMBDA(label c) { d[c] = he[c] - mv.cell(c).Es(p[c], T[c]); });
}

// kappaMethod directionalSolidThermo on boundary faces [b0, b0 + n):
// n & (aniAlpha Cp) & n with aniAlpha the face cell's kappa/Cp and Cp at
// the wall's p and T.
void directionalKappaKernel(const FvMeshView m, label start, label n, thermo::FluidThermo::MixtureView mv,
                            const SymmTensor* Kz, const int* zone, SymmTensor K, const scalar* pC, const scalar* TC,
                            const scalar* pB, const scalar* TB, scalar* kappaB) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - m.nInternalFaces;
            const label c = m.owner[f];
            const SymmTensor Kc = Kz ? Kz[zone[c]] : K;
            const SymmTensor a = Kc / mv.cell(c).Cp(pC[c], TC[c]);
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            kappaB[b] = dot(dot(nf, a * mv.face(b).Cp(pB[b], TB[b])), nf);
        });
}

// v2606 solidThermo::heatDiffusion for zone mixtures, anisotropic: per face
// the linear interpolate of aniAlpha (and aniAlpha Cp) with its normal-normal
// part replaced by the harmonic mean of n & aniAlpha & n of the two cells
// (times their Cp for kappa); uncoupled boundary faces: the face cell's
// n & aniAlpha & n (times its Cp), so their tensors stay the linear ones.
void zoneHarmonicFaceTensorsKernel(const fv::FvView v, const SymmTensor* aC, const SymmTensor* aB, const scalar* cpC,
                                   const scalar* cpB, SymmTensor* Af, SymmTensor* Kf) {
    parallel_for(
        v.nActiveFaces, VELA_LAMBDA(label f) {
            const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
            const SymmTensor nn = sqr(n);
            SymmTensor aLin, kLin;
            scalar aH, kH;
            if (f < v.m.nInternalFaces) {
                const label o = v.m.owner[f], nb = v.m.neighbour[f];
                const scalar w = v.m.weights[f];
                aLin = w * (aC[o] - aC[nb]) + aC[nb];
                kLin = w * (aC[o] * cpC[o] - aC[nb] * cpC[nb]) + aC[nb] * cpC[nb];
                const scalar aOwn = dot(dot(n, aC[o]), n);
                const scalar aNei = dot(dot(n, aC[nb]), n);
                const scalar kOwn = aOwn * cpC[o];
                const scalar kNei = aNei * cpC[nb];
                // OpenFOAM's form, w the owner's weight.
                aH = scalar(1) / ((scalar(1) - w) / aOwn + w / aNei + scalar(1e-300));
                kH = scalar(1) / ((scalar(1) - w) / kOwn + w / kNei + scalar(1e-300));
            } else {
                const label b = f - v.m.nInternalFaces;
                const label c = v.m.owner[f];
                aLin = aB[b];
                kLin = aB[b] * cpB[b];
                const scalar an = dot(dot(n, aC[c]), n);
                aH = an;
                kH = an * cpC[c];
            }
            Af[f] = aLin + (aH - dot(dot(n, aLin), n)) * nn;
            Kf[f] = kLin + (kH - dot(dot(n, kLin), n)) * nn;
        });
}

// n & Kappa & n on the boundary faces (OpenFOAM 13/14 anisotropic kappa).
void normalKappaKernel(const fv::FvView v, SymmTensor K, scalar* kappaB) {
    parallel_for(
        v.nActiveBoundaryFaces, VELA_LAMBDA(label b) {
            const label f = v.m.nInternalFaces + b;
            const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
            kappaB[b] = dot(dot(n, K), n);
        });
}

// qCorr of one patch: -((n & Kappa) - n (n & Kappa & n)) & grad(T)_b.
void anisotropicQCorrKernel(label n, label start, label b0, const FvMeshView m, SymmTensor K, const Vec3* gradTB,
                            scalar* q) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k, b = b0 + k;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 nK = dot(nf, K);
            const Vec3 t = nK - nf * dot(nK, nf);
            q[b] = -dot(t, gradTB[b]);
        });
}

// fvm::ddt(rho, h), Euler: diag += rDt*rho*V, source += rDt*rho0*h0*V.
void solidDdtKernel(const FvMeshView m, scalar rDt, const scalar* rho, const scalar* h0, scalar* diag, scalar* src,
                    bool moving = false) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            diag[c] += rDt * rho[c] * m.V[c];
            // Moving mesh: the old level on the old volumes (V0).
            src[c] += rDt * rho[c] * h0[c] * (moving ? m.V0[c] : m.V[c]);
        });
}

// betav*field on the cells and boundary faces (solidFoam's betavSolid).
template <class T>
void scaleByBetav(const fv::volScalarField& betav, fv::VolField<T>& f) {
    const scalar* bc = betav.internal().data();
    const scalar* bb = betav.boundary().data();
    T* fc = f.internal().data();
    T* fb = f.boundary().data();
    parallel_for(
        f.context().nCells(), VELA_LAMBDA(label c) { fc[c] = bc[c] * fc[c]; });
    parallel_for(
        f.context().nBoundaryFaces(), VELA_LAMBDA(label b) { fb[b] = bb[b] * fb[b]; });
    f.updateGhosts();
}

// Largest dc^2*kappa/(rho Cp) over faces [f0, f0+n) (internal faces: linear
// interpolates of kappa and rho*Cp; boundary faces: their own values).
scalar diffusionMax(const FvMeshView m, label f0, label n, thermo::ThermoProperties tp, const scalar* pC,
                    const scalar* TC, const scalar* pB, const scalar* TB) {
    return parallel_max<scalar>(
        n,
        VELA_LAMBDA(label k) {
            const label f = f0 + k;
            scalar kappa, rhoCp;
            if (f < m.nInternalFaces) {
                const label o = m.owner[f], nb = m.neighbour[f];
                const scalar w = m.weights[f];
                kappa = w * tp.kappa(pC[o], TC[o]) + (1 - w) * tp.kappa(pC[nb], TC[nb]);
                rhoCp = w * tp.rho(pC[o], TC[o]) * tp.Cp(pC[o], TC[o]) +
                        (1 - w) * tp.rho(pC[nb], TC[nb]) * tp.Cp(pC[nb], TC[nb]);
            } else {
                const label b = f - m.nInternalFaces;
                kappa = tp.kappa(pB[b], TB[b]);
                rhoCp = tp.rho(pB[b], TB[b]) * tp.Cp(pB[b], TB[b]);
            }
            return m.deltaCoeffs[f] * m.deltaCoeffs[f] * kappa / rhoCp;
        },
        scalar(0));
}

}  // namespace

// ============================================================== set-up

namespace {

JouleHeatingSource::JouleHeatingSource(ChtMultiRegionSolver::Region& r, const std::string& name,
                                       const std::string& type, const io::Dictionary& dict, const fv::OptionsHost& host)
    : FvOption(name, type, dict, host), r_(r), Vname_(type + ":V"), sigmaName_(type + ":sigma") {
    const io::Dictionary& c = coeffs();
    if (c.getOrDefault<bool>("anisotropicElectricalConductivity", false))
        io::refuse("fvOptions", c.path() +
                                    "/anisotropicElectricalConductivity: anisotropic conductivity is not "
                                    "supported yet");
    setFieldNames({r.thermo->he().name()});
    host.log << "    Using scalar electrical conductivity\n";
    if (c.found("sigma")) {
        // sigma(T): a solver field with calculated patches, set from the cell
        // and face temperatures before each potential solve.
        sigmaVsT_ = fv::Function1<scalar>::New("sigma", c);
        host.log << "    Conductivity 'sigma' read from dictionary as f(T)\n";
        sigma_ = std::make_unique<fv::volScalarField>(*r.ctx, sigmaName_, scalar(0), "calculated");
    } else {
        host.log << "    Conductivity 'sigma' read from file\n";
        sigmaData_ = r.cs->readField(sigmaName_, host.startTime);
        sigma_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, sigmaData_));
    }
    Vdata_ = r.cs->readField(Vname_, host.startTime);
    V_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, Vdata_));
}

void JouleHeatingSource::addSup(fv::fvScalarMatrix& eqn, label /*fieldi*/) {
    if (sigmaVsT_) {
        std::vector<scalar> T = r_.temperature().internalToHost();
        for (scalar& t : T) t = static_cast<scalar>(sigmaVsT_->value(static_cast<double>(t)));
        sigma_->setInternal(T);
        T = r_.temperature().boundaryToHost();
        for (scalar& t : T) t = static_cast<scalar>(sigmaVsT_->value(static_cast<double>(t)));
        sigma_->boundary().assign(T);
    }
    // Electric potential.
    fv::fvScalarMatrix VEqn =
        fv::fvm::laplacian(*sigma_, *V_, r_.schemes->laplacian("laplacian(" + sigmaName_ + "," + Vname_ + ")"),
                           r_.schemes->grad("grad(" + Vname_ + ")"));
    VEqn.negate();  // positive diagonal for the preconditioners (same solution)
    const double a = fv::relaxFactor(r_.cs->fvSolution(), "equations", Vname_, r_.finalIter);
    if (a > 0) VEqn.relax(static_cast<scalar>(a));
    for (const auto& perf : VEqn.solve(r_.linearSolver(r_.finalIter ? Vname_ + "Final" : Vname_)))
        host_.log << perf.str(std::max(1, r_.cs->control().writePrecision)) << "\n";
    // Joule heating.
    const fv::volVectorField gradV = fv::fvc::grad(*V_, r_.schemes->grad("grad(" + Vname_ + ")"));
    addJouleHeatingKernel(eqn, sigma_->internal().data(), gradV.internal().data());
}

std::vector<io::FieldData> JouleHeatingSource::writeData() const {
    std::vector<io::FieldData> out;
    out.push_back(toFieldData(*V_, Vdata_));
    if (sigmaVsT_) {
        io::DimensionSet d;  // [A^2 s^3/(kg m^3)]
        d.exponents = {-1, -3, 3, 0, 0, 2, 0};
        out.push_back(toFieldData(*sigma_, d));
    } else {
        out.push_back(toFieldData(*sigma_, sigmaData_));
    }
    return out;
}

namespace {
// A value of a coefficient (`sigma 3.55e7;`, `sigma 3.55e7 [units];`,
// `sigma [dims] 3.55e7;` or `sigma sigma [dims] 3.55e7;`): its number
// outside the brackets.
double dimensionedNumber(const io::Dictionary& d, const std::string& key) {
    const io::TokenList& ts = d.lookupStream(key);
    int depth = 0;
    for (const io::Token& t : ts) {
        if (t.isPunct('[')) ++depth;
        if (t.isPunct(']')) --depth;
        if (depth == 0 && t.isNumber()) return t.number();
    }
    throw std::runtime_error(d.path() + "/" + key + ": expected a number");
}
}  // namespace

SolidElectricalConduction::SolidElectricalConduction(ChtMultiRegionSolver::Region& r, const std::string& name,
                                                     const std::string& type, const io::Dictionary& dict,
                                                     const fv::OptionsHost& host)
    : FvOption(name, type, dict, host), r_(r) {
    const io::Dictionary& c = coeffs();
    for (const char* k : {"sigma<tensor>", "sigma<scalar>"})
        if (c.found(k))
            io::refuse("fvModels", c.path() + "/" + k +
                                       ": only `sigma` (a scalar or a fieldFunction of T) is "
                                       "supported");
    if (!c.found("sigma")) throw std::runtime_error(c.path() + ": sigma not found");
    setFieldNames({r.thermo->he().name()});
    sigma_ = std::make_unique<fv::volScalarField>(*r.ctx, "sigma", scalar(0), "calculated");
    if (c.isDict("sigma")) {
        const io::Dictionary& f = c.subDict("sigma");
        const std::string ft = f.get<std::string>("type");
        if (ft != "fieldFunction")
            io::refuse("fvModels", f.path() + ": sigma of type " + ft + " (constant and fieldFunction are supported)");
        const std::string field = f.get<std::string>("field");
        if (field != "T") io::refuse("fvModels", f.path() + ": a fieldFunction of " + field + " (T is supported)");
        sigmaVsT_ = fv::Function1<scalar>::New("function", f);
    } else {
        const scalar v = static_cast<scalar>(dimensionedNumber(c, "sigma"));
        sigma_->setInternal(std::vector<scalar>(static_cast<std::size_t>(r.ctx->nCells()), v));
        sigma_->boundary().assign(std::vector<scalar>(static_cast<std::size_t>(r.ctx->nBoundaryFaces()), v));
    }
    writeSigma_ = c.getOrDefault<bool>("writeSigma", false);
    phiData_ = r.cs->readField("phi", host.startTime);
    phi_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, phiData_));
    I_ = std::make_unique<fv::surfaceScalarField>(*r.ctx, "I", scalar(0));
    r.ctx->registry().add("phi", *phi_);
    r.ctx->registry().add("sigma", *sigma_);
    r.ctx->registry().add("I", *I_);
}

SolidElectricalConduction::~SolidElectricalConduction() {
    for (const char* n : {"phi", "sigma", "I", "div((I*interpolate(phi)))"}) r_.ctx->registry().remove(n);
}

void SolidElectricalConduction::correctModel() {
    if (sigmaVsT_) {
        std::vector<scalar> T = r_.temperature().internalToHost();
        for (scalar& t : T) t = static_cast<scalar>(sigmaVsT_->value(static_cast<double>(t)));
        sigma_->setInternal(T);
        T = r_.temperature().boundaryToHost();
        for (scalar& t : T) t = static_cast<scalar>(sigmaVsT_->value(static_cast<double>(t)));
        sigma_->boundary().assign(T);
        sigma_->updateGhosts();
    }
    const io::Dictionary* sd = r_.cs->fvSolution().findDict("solvers");
    label nCorr = 0;
    if (sd)
        if (const io::Dictionary* pd = sd->findDict("phi")) nCorr = pd->getOrDefault<label>("nCorr", 0);
    for (label i = 0; i <= nCorr; ++i) {
        fv::fvScalarMatrix E = fv::fvm::laplacian(*sigma_, *phi_, r_.schemes->laplacian("laplacian(sigma,phi)"),
                                                  r_.schemes->grad("grad(phi)"));
        // The negated operator has a positive diagonal (same solution); its
        // flux is the negated current.
        E.negate();
        for (const auto& perf : E.solve(r_.linearSolver(r_.finalIter ? "phiFinal" : "phi")))
            host_.log << perf.str(std::max(1, r_.cs->control().writePrecision)) << "\n";
        if (i == nCorr) {
            *I_ = E.flux();
            I_->setName("I");
            scalar* v = I_->values().data();
            parallel_for(r_.ctx->nFaces(), VELA_LAMBDA(label f) { v[f] = -v[f]; });
        }
    }
}

void SolidElectricalConduction::addSup(fv::fvScalarMatrix& eqn, label /*fieldi*/) {
    // eqn += fvc::div(I*interpolate(phi)).
    fv::surfaceScalarField F = fv::fvc::interpolateDefault(*phi_);
    {
        scalar* fv = F.values().data();
        const scalar* i = I_->values().data();
        parallel_for(r_.ctx->nFaces(), VELA_LAMBDA(label f) { fv[f] *= i[f]; });
    }
    heating_ = std::make_unique<fv::volScalarField>(fv::fvc::div(F));
    r_.ctx->registry().add("div((I*interpolate(phi)))", *heating_);
    const FvMeshView m = r_.ctx->mesh().view();
    const scalar* dv = heating_->internal().data();
    scalar* S = eqn.source().data();
    parallel_for(r_.ctx->nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * dv[c]; });
}

std::vector<io::FieldData> SolidElectricalConduction::writeData() const {
    std::vector<io::FieldData> out;
    out.push_back(toFieldData(*phi_, phiData_));
    io::DimensionSet current;  // [A]
    current.exponents = {0, 0, 0, 0, 0, 1, 0};
    out.push_back(toFieldData(*I_, current));
    if (writeSigma_) {
        io::DimensionSet d;  // [A^2 s^3/(kg m^3)]
        d.exponents = {-1, -3, 3, 0, 0, 2, 0};
        out.push_back(toFieldData(*sigma_, d));
    }
    return out;
}

// Source of the interRegion heat transfer: Tmapped = sum w*Tnbr (own T where
// a cell overlaps nothing); RHS += V htc (Tmapped - T), and with
// semiImplicit also + V htc/Cp h on the RHS and V htc/Cp on the diagonal.
// OpenFOAM 13 (foundation): unnormalised weights, Tmapped = sum w*Tnbr +
// (1 - sum w)*T, and semiImplicit divides by Cpv.
void interRegionHeatKernel(fv::fvScalarMatrix& eqn, const label* off, const label* cells, const scalar* w,
                           const scalar* htc, const scalar* T, const scalar* Tnbr, bool semiImplicit,
                           thermo::ThermoProperties tp, const scalar* p, bool foundation) {
    const fv::FvView v = eqn.context().view();
    scalar* src = eqn.source().data();
    scalar* diag = eqn.ldu().diag().data();
    const scalar* he = eqn.psi().internal().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            scalar Tm = T[c];
            if (foundation) {
                scalar sw = 0, swT = 0;
                for (label k = off[c]; k < off[c + 1]; ++k) {
                    sw += w[k];
                    swT += w[k] * Tnbr[cells[k]];
                }
                Tm = swT + (1 - sw) * T[c];
            } else if (off[c + 1] > off[c]) {
                Tm = 0;
                for (label k = off[c]; k < off[c + 1]; ++k) Tm += w[k] * Tnbr[cells[k]];
            }
            src[c] += v.m.V[c] * htc[c] * (Tm - T[c]);
            if (semiImplicit) {
                const scalar a = htc[c] / (foundation ? tp.Cpv(p[c], T[c]) : tp.Cp(p[c], T[c]));
                src[c] += v.m.V[c] * a * he[c];
                diag[c] += v.m.V[c] * a;
            }
        });
}

namespace {

// interpolation2DTable rows read with the openFoam table reader: a list of
// (x ((y value) ...)) entries.
std::vector<std::pair<double, std::vector<std::pair<double, double>>>> readTable2D(const std::string& file) {
    std::ifstream in(file);
    if (!in) throw std::runtime_error("tabulatedHeatTransfer: cannot read the table file " + file);
    std::stringstream ss;
    ss << in.rdbuf();
    const io::TokenList ts = io::tokenize(ss.str(), file);
    using T = io::Token::Type;
    std::size_t i = 0;
    const auto bad = [&](const std::string& what) {
        return std::runtime_error(file + ": " + what + " (expected ( (x ( (y value) ... )) ... ))");
    };
    const auto open = [&]() {
        if (i < ts.size() && ts[i].type == T::Label) ++i;  // optional list size
        if (!(i < ts.size() && ts[i].type == T::Punctuation && ts[i].punct == '(')) throw bad("missing (");
        ++i;
    };
    const auto close = [&]() { return i < ts.size() && ts[i].type == T::Punctuation && ts[i].punct == ')'; };
    const auto number = [&]() {
        if (i >= ts.size() || (ts[i].type != T::Scalar && ts[i].type != T::Label)) throw bad("expected a number");
        const double v = ts[i].type == T::Scalar ? ts[i].scalarValue : static_cast<double>(ts[i].labelValue);
        ++i;
        return v;
    };
    std::vector<std::pair<double, std::vector<std::pair<double, double>>>> rows;
    open();
    while (!close()) {
        open();
        std::pair<double, std::vector<std::pair<double, double>>> row;
        row.first = number();
        open();
        while (!close()) {
            open();
            const double y = number();
            const double v = number();
            if (!close()) throw bad("expected ) after (y value)");
            ++i;
            row.second.emplace_back(y, v);
        }
        ++i;
        if (!close()) throw bad("expected ) after a row");
        ++i;
        if (row.second.empty()) throw bad("empty row");
        rows.push_back(std::move(row));
    }
    if (rows.empty()) throw bad("empty table");
    for (std::size_t k = 1; k < rows.size(); ++k)
        if (rows[k].first <= rows[k - 1].first) throw bad("x values must increase");
    return rows;
}

// One row of the table at y, clamped to the end values (OpenFOAM's
// interpolationTable::interpolateValue with CLAMP).
double interpolateRow(const std::vector<std::pair<double, double>>& list, double y) {
    const std::size_t n = list.size();
    if (n <= 1) return list.front().second;
    if (y < list.front().first) return list.front().second;
    if (y >= list.back().first) return list.back().second;
    std::size_t lo = 0, hi = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (y >= list[i].first) {
            lo = hi = i;
        } else {
            hi = i;
            break;
        }
    }
    if (lo == hi) return list[hi].second;
    return list[lo].second +
           (list[hi].second - list[lo].second) * (y - list[lo].first) / (list[hi].first - list[lo].first);
}

}  // namespace

InterRegionHeatTransfer::InterRegionHeatTransfer(ChtMultiRegionSolver::Region& r, const RegionList& regions,
                                                 const std::string& name, const std::string& type,
                                                 const io::Dictionary& dict, const fv::OptionsHost& host)
    : FvOption(name, type, dict, host), r_(r), regions_(regions) {
    const io::Dictionary& c = coeffs();
    const std::string where = "fvOptions " + name + ": ";
    kind_ = type == "variableHeatTransfer" ? variable : type == "tabulatedHeatTransfer" ? tabulated : constant;
    nbrRegionName_ = c.get<std::string>("nbrRegion");
    if (type == "foundationInterRegionHeatTransfer") {
        readFoundation(c, where);
        return;
    }
    master_ = c.getOrDefault<bool>("master", true);
    nbrModelName_ = c.get<std::string>("nbrModel");
    semiImplicit_ = c.get<bool>("semiImplicit");
    const std::string method = c.getOrDefault<std::string>("interpolationMethod", "direct");
    if (method != "cellVolumeWeight")
        io::refuse("interRegionInterpolation",
                   where + "interpolationMethod " + method + " (cellVolumeWeight is supported)");
    const std::string Tnbr = c.getOrDefault<std::string>("Tnbr", "T");
    if (Tnbr != "T") io::refuse("fvOptions", where + "Tnbr " + Tnbr + " (T is supported)");
    if (kind_ != constant) {
        for (const char* k : {"U", "UNbr"}) {
            const std::string u = c.getOrDefault<std::string>(k, "U");
            if (u != "U") io::refuse("fvOptions", where + k + " " + u + " (U is supported)");
        }
    }
    if (c.found("fields")) {
        std::vector<std::string> f;
        for (const io::Token& t : c.lookupStream("fields"))
            if (t.type == io::Token::Type::Word || t.type == io::Token::Type::String) f.push_back(t.text);
        setFieldNames(std::move(f));
    }
    const label n = static_cast<label>(host.polyMesh.nCells);
    if (master_) {
        const auto readCells = [&](const std::string& field) {
            const io::FieldData d = io::readField(host.dir(host.startTime) + "/" + field, nullptr, nullptr, n);
            return d.internalValues(static_cast<std::size_t>(n));
        };
        AoV_ = readCells("AoV");
        if (kind_ == constant) {
            // htc = htcConst*AoV, both fields of the region's start time.
            const std::vector<double> h = readCells("htcConst");
            htcHost_.resize(static_cast<std::size_t>(n));
            for (std::size_t i = 0; i < htcHost_.size(); ++i) htcHost_[i] = h[i] * AoV_[i];
        } else if (kind_ == variable) {
            a_ = c.get<double>("a");
            b_ = c.get<double>("b");
            c_ = c.get<double>("c");
            ds_ = c.get<double>("ds");
            Pr_ = c.get<double>("Pr");
        } else {
            const std::string reader = c.getOrDefault<std::string>("readerType", "openFoam");
            if (reader != "openFoam")
                io::refuse("fvOptions", where + "readerType " + reader + " (openFoam is supported)");
            const std::string bounds = c.getOrDefault<std::string>("outOfBounds", "warn");
            if (bounds != "warn" && bounds != "clamp")
                io::refuse("fvOptions", where + "outOfBounds " + bounds + " (warn and clamp are supported)");
            std::string file = c.get<std::string>("file");
            for (const std::string v : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
                const auto at = file.find(v);
                if (at != std::string::npos) file.replace(at, v.size(), host.caseDir);
            }
            if (!file.empty() && file[0] != '/') file = host.caseDir + "/" + file;
            table_ = readTable2D(file);
        }
        host.log << "- selecting inter region mapping\n";
    } else if (kind_ == variable) {
        // The slave reads none of the correlation coefficients.
        for (const char* k : {"a", "b", "c", "ds", "Pr"})
            if (c.found(k)) c.lookupStream(k);
    }
}

// OpenFOAM 13 interRegionHeatTransfer: master (default true), semiImplicit,
// interpolationMethod intersection, T/TNbr T; the master's
// heatTransferCoefficientModel constant (htc uniform or constant/htc) and Av
// (Av or AoV uniform, or constant/Av, constant/AoV).
void InterRegionHeatTransfer::readFoundation(const io::Dictionary& c, const std::string& where) {
    foundation_ = true;
    kind_ = constant;
    master_ = c.getOrDefault<bool>("master", true);
    semiImplicit_ = c.get<bool>("semiImplicit");
    const std::string method = c.get<std::string>("interpolationMethod");
    if (method != "intersection")
        io::refuse("interRegionInterpolation",
                   where + "interpolationMethod " + method + " (intersection is supported)");
    for (const char* k : {"T", "TNbr"}) {
        const std::string t = c.getOrDefault<std::string>(k, "T");
        if (t != "T") io::refuse("fvModels", where + k + " " + t + " (T is supported)");
    }
    if (c.found("phase")) io::refuse("fvModels", where + "phase (single-phase regions are supported)");
    const label n = static_cast<label>(host_.polyMesh.nCells);
    // (The options are made before the region's host is complete.)
    const std::string regionConstant = host_.caseDir + "/constant/" + r_.name;
    const auto readConstant = [&](const std::string& entry, std::initializer_list<const char*> files,
                                  std::vector<double>& out) {
        if (c.found(entry)) {
            out.assign(static_cast<std::size_t>(n), fv::options_detail::readDimensionedScalar(c, entry));
            return true;
        }
        for (const char* f : files) {
            const std::string path = regionConstant + "/" + f;
            if (!io::fileExists(path)) continue;
            out = io::readField(path, nullptr, nullptr, n).internalValues(static_cast<std::size_t>(n));
            return true;
        }
        return false;
    };
    {
        // The region's energy field (the thermo is made after the options).
        io::ParseOptions po;
        po.caseDir = host_.caseDir;
        std::string energy;
        for (const char* f : {"physicalProperties", "thermophysicalProperties"}) {
            const std::string path = host_.caseDir + "/constant/" + r_.name + "/" + f;
            if (!io::fileExists(path)) continue;
            const io::Dictionary d = io::readDictionary(path, po);
            if (const io::Dictionary* tt = d.findDict("thermoType")) tt->readIfPresent("energy", energy);
            break;
        }
        setFieldNames({energy == "sensibleInternalEnergy" ? "e" : "h"});
    }
    if (!master_) {
        // The slave takes the master's htc*Av.
        if (c.found("heatTransferCoefficientModel")) c.lookupStream("heatTransferCoefficientModel");
        return;
    }
    if (!readConstant("Av", {"Av"}, AoV_) && !readConstant("AoV", {"AoV"}, AoV_))
        throw std::runtime_error(where + "area per unit volume (Av) not found");
    const std::string model = c.get<std::string>("heatTransferCoefficientModel");
    if (model != "constant")
        io::refuse("fvModels", where + "heatTransferCoefficientModel " + model + " (constant is supported)");
    const io::Dictionary* mc = c.findDict(model + "Coeffs");
    if (!mc) mc = &c;
    std::vector<double> h;
    // (readConstant reads from c: look in the model's coefficients first.)
    if (mc->found("htc")) {
        h.assign(static_cast<std::size_t>(n), fv::options_detail::readDimensionedScalar(*mc, "htc"));
    } else if (io::fileExists(regionConstant + "/htc")) {
        h = io::readField(regionConstant + "/htc", nullptr, nullptr, n).internalValues(static_cast<std::size_t>(n));
    } else {
        throw std::runtime_error(where + "heat transfer coefficient (htc) not found");
    }
    // htc*Av; the overlap fraction is applied in initialise().
    htcHost_.resize(static_cast<std::size_t>(n));
    for (std::size_t i = 0; i < htcHost_.size(); ++i) htcHost_[i] = h[i] * AoV_[i];
    host_.log << "- selecting inter region mapping\n";
}

void InterRegionHeatTransfer::initialise() {
    const std::string where = "fvOptions " + name() + ": ";
    for (const auto& rp : regions_)
        if (rp->name == nbrRegionName_) nbr_ = rp.get();
    if (!nbr_) throw std::runtime_error(where + "nbrRegion " + nbrRegionName_ + " is not a region of the case");
    const fv::FvOptions* nbrOptions = nbr_->fvOptions();
    if (nbrOptions) {
        for (const auto& o : nbrOptions->options()) {
            auto* m = const_cast<InterRegionHeatTransfer*>(dynamic_cast<const InterRegionHeatTransfer*>(o.get()));
            if (!m) continue;
            // OpenFOAM 13: the neighbour's inter-region model whose nbrRegion
            // is this region.
            if (foundation_ ? m->nbrRegionName() == r_.name : o->name() == nbrModelName_) nbrModel_ = m;
        }
    }
    if (foundation_ && nbrModelName_.empty() && nbrModel_) nbrModelName_ = nbrModel_->name();
    if (!nbrModel_)
        throw std::runtime_error(where + "nbrModel " + nbrModelName_ +
                                 " is not an interRegion heat transfer option of region " + nbrRegionName_);
    if (nbrModel_->master() == master_)
        throw std::runtime_error(where + "exactly one of " + name() + " and " + nbrModelName_ + " must be the master");
    if (r_.thermo->multiComponent() || nbr_->thermo->multiComponent())
        io::refuse("fvOptions", where +
                                    "interRegion heat transfer between multi-component mixtures is not "
                                    "supported yet");
    if (master_) {
        if (kind_ == variable && (!nbr_->fluid || !nbr_->fluid->alphat()))
            io::refuse("fvOptions", where + "variableHeatTransfer needs a turbulent fluid region as nbrRegion (" +
                                        nbrRegionName_ + " is not)");
        if (kind_ == tabulated && (!nbr_->fluid || !r_.fluid))
            io::refuse("fvOptions", where + "tabulatedHeatTransfer needs fluid regions on both sides");
    }
    // Weights of the neighbour cells for each of this region's cells.
    const PolyMesh& me = host_.polyMesh;
    // Decomposed: this processor's cells against the neighbour region's
    // cells of every processor (each cell whole, so the weights are the
    // serial ones; v1912's distributed meshToMesh gives the same). Collective.
    global_ = parallel::active();
    PolyMesh gathered;
    if (global_) {
        MeshGeometry go;
        gatherMesh(nbrModel_->host().polyMesh, nbrModel_->host().ctx.mesh().hostGeometry(), gathered, go);
    }
    const PolyMesh& other = global_ ? gathered : nbrModel_->host().polyMesh;
    // OpenFOAM 13: the master's mesh is the intersection's source, whose
    // cell volumes set the tolerance.
    const CellVolumeWeights w = cellVolumeWeights(me, other,
                                                  !foundation_ ? OverlapTolerance::smaller
                                                  : master_    ? OverlapTolerance::target
                                                               : OverlapTolerance::source);
    if (master_) {
        double V = 0;
        for (double v : w.volumes) V += v;
        if (global_) {  // (collective: master_ is the same on every processor)
            double all = 0;
            for (double v : parallel::allGathervOf(std::vector<double>{V})) all += v;
            V = all;
        }
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.*g", 15, V);
        host_.log << "Creating mesh-to-mesh addressing for " << r_.name << " and " << nbr_->name
                  << " regions using cellVolumeWeight\n    Overlap volume: " << buf << "\n";
    }
    offH_.assign(w.offsets.begin(), w.offsets.end());
    cellsH_.assign(w.cells.begin(), w.cells.end());
    wH_.assign(w.weights.begin(), w.weights.end());
    if (foundation_) {
        // Intersection weights: the overlap over the cell's volume.
        for (std::size_t c = 0; c + 1 < offH_.size(); ++c)
            for (label k = offH_[c]; k < offH_[c + 1]; ++k)
                wH_[static_cast<std::size_t>(k)] = w.volumes[static_cast<std::size_t>(k)] / w.targetVolumes[c];
        if (master_) {
            // htc*Av times the overlap fraction (OpenFOAM's mask); the slave
            // maps the unmasked htc*Av.
            htcAvHost_ = htcHost_;
            for (std::size_t c = 0; c + 1 < offH_.size(); ++c) {
                double sw = 0;
                for (label k = offH_[c]; k < offH_[c + 1]; ++k) sw += wH_[static_cast<std::size_t>(k)];
                htcHost_[c] *= sw;
            }
        }
    }
    offsets_.assign(w.offsets);
    cells_.assign(w.cells);
    weights_.assign(std::vector<scalar>(wH_.begin(), wH_.end()));
    ready_ = true;
}

std::vector<double> InterRegionHeatTransfer::mapped(const std::vector<double>& nbrValues) const {
    std::vector<double> out(offH_.size() - 1, 0.0);
    for (std::size_t c = 0; c + 1 < offH_.size(); ++c)
        for (label k = offH_[c]; k < offH_[c + 1]; ++k)
            out[c] += wH_[static_cast<std::size_t>(k)] *
                      nbrValues[static_cast<std::size_t>(cellsH_[static_cast<std::size_t>(k)])];
    return out;
}

double InterRegionHeatTransfer::tableValue(double x, double y) const {
    const auto& t = table_;
    const std::size_t nX = t.size();
    if (nX == 1) return interpolateRow(t.front().second, y);
    // Rows bounding x (the end rows outside the range).
    std::size_t lo = 0, hi = nX - 1;
    if (!(x < t.front().first)) {
        lo = nX - 1;
        while (lo > 0 && x < t[lo].first) --lo;
    }
    if (!(x > t.back().first)) {
        hi = 0;
        while (hi < nX && x > t[hi].first) ++hi;
    }
    if (lo == hi) return interpolateRow(t[lo].second, y);
    const double y0 = interpolateRow(t[lo].second, y), y1 = interpolateRow(t[hi].second, y);
    return y0 + (y1 - y0) * (x - t[lo].first) / (t[hi].first - t[lo].first);
}

void InterRegionHeatTransfer::correctHtc() {
    if (!ready_) initialise();
    if (!master_) return;
    const double now = host_.time();
    if (htcTime_ == now) return;
    htcTime_ = now;
    const std::size_t n = AoV_.size();
    if (kind_ == variable) {
        // In the neighbour fluid: Re = |U| ds rho/mut (v2606: muEff), Nu = a Re^b Pr^c,
        // htc = Nu kappaEff/ds with kappaEff = Cp (alpha + alphat).
        BuoyantSolver& f = *nbr_->fluid;
        const thermo::FluidThermo& th = f.thermo();
        const std::vector<Vec3> U = f.U().internalToHost();
        const std::vector<scalar> rhoS = f.rho().internalToHost();
        const fv::volScalarField* nutF = nbrModel_->host().nut ? nbrModel_->host().nut() : nullptr;
        if (!nutF)
            io::refuse("fvOptions",
                       "fvOptions " + name() + ": variableHeatTransfer needs a turbulent " + nbrRegionName_);
        const std::vector<scalar> nut = nutF->internalToHost();
        const std::vector<scalar> p = th.p().internalToHost(), T = th.T().internalToHost();
        const std::vector<scalar> alpha = th.alpha().internalToHost(), alphat = f.alphat()->internalToHost();
        const std::vector<scalar> mu = io::esiSince(2512) ? th.mu().internalToHost() : std::vector<scalar>();
        std::vector<scalar> rhoT;
        if (th.rhoField()) {
            rhoT = th.rhoField()->internalToHost();
        } else {
            const std::vector<scalar> psi = th.psi().internalToHost();
            rhoT.resize(psi.size());
            for (std::size_t i = 0; i < psi.size(); ++i) rhoT[i] = psi[i] * p[i];
        }
        const thermo::ThermoProperties tp = th.properties();
        std::vector<double> htcNbr(U.size());
        for (std::size_t i = 0; i < U.size(); ++i) {
            const double magU = std::sqrt(double(U[i].x) * U[i].x + double(U[i].y) * U[i].y + double(U[i].z) * U[i].z);
            const double mut = double(rhoS[i]) * nut[i] + (mu.empty() ? 0.0 : double(mu[i]));
            const double Re = magU * ds_ * rhoT[i] / mut;
            const double Nu = a_ * std::pow(Re, b_) * std::pow(Pr_, c_);
            const double kappaEff = double(tp.Cp(p[i], T[i])) * (double(alpha[i]) + alphat[i]);
            htcNbr[i] = Nu * kappaEff / ds_;
        }
        const std::vector<double> m = mapped(global_ ? parallel::allGathervOf(htcNbr) : htcNbr);
        htcHost_.resize(n);
        for (std::size_t i = 0; i < n; ++i) htcHost_[i] = m[i] * AoV_[i];
    } else if (kind_ == tabulated) {
        const auto magU = [](const std::vector<Vec3>& v) {
            std::vector<double> o(v.size());
            for (std::size_t i = 0; i < v.size(); ++i)
                o[i] = std::sqrt(double(v[i].x) * v[i].x + double(v[i].y) * v[i].y + double(v[i].z) * v[i].z);
            return o;
        };
        const std::vector<double> Um = magU(r_.fluid->U().internalToHost());
        const std::vector<double> UnLocal = magU(nbr_->fluid->U().internalToHost());
        const std::vector<double> Un = mapped(global_ ? parallel::allGathervOf(UnLocal) : UnLocal);
        htcHost_.resize(n);
        for (std::size_t i = 0; i < n; ++i) htcHost_[i] = tableValue(Um[i], Un[i]) * AoV_[i];
    } else if (static_cast<std::size_t>(htc_.size()) == n) {
        return;  // constant: set once
    }
    htc_.assign(std::vector<scalar>(htcHost_.begin(), htcHost_.end()));
}

void InterRegionHeatTransfer::addSup(fv::fvScalarMatrix& eqn, label /*fieldi*/) {
    if (!ready_) initialise();
    if (master_) {
        correctHtc();
    } else {
        // The master's htc of this step, mapped to this region (0 where
        // nothing overlaps).
        // A constant htc is set once at the master's initialisation, so its
        // mapped values are copied to the device only once.
        nbrModel_->correctHtc();
        if (!(nbrModel_->kind_ == constant && slaveMapped_)) {
            const std::vector<double>& own = foundation_ ? nbrModel_->htcAvHost_ : nbrModel_->htcHost_;
            const std::vector<double> h = mapped(global_ ? parallel::allGathervOf(own) : own);
            htc_.assign(std::vector<scalar>(h.begin(), h.end()));
            slaveMapped_ = true;
        }
    }
    const fv::volScalarField& T = r_.temperature();
    const scalar* Tnbr = nbr_->temperature().internal().data();
    if (global_) {
        TnbrAll_.assign(parallel::allGathervOf(nbr_->temperature().internalToHost()));
        Tnbr = TnbrAll_.data();
    }
    interRegionHeatKernel(eqn, offsets_.data(), cells_.data(), weights_.data(), htc_.data(), T.internal().data(), Tnbr,
                          semiImplicit_, r_.thermo->properties(), r_.p->internal().data(), foundation_);
}

// interRegionExplicitPorositySource: a porosity model (DarcyForchheimer)
// that lives in the neighbour region and resists this region's flow. Per
// momentum assembly (as v1912): this region's U, rho and mu are mapped to
// the neighbour's cells (0 where nothing overlaps); the resistance is
// assembled there over the zone that v1912 creates for it, which lists the
// neighbour cell of every internal face (so a cell counts once per face
// it neighbours, and a cell that neighbours none is left out); the
// resulting diagonal and source are mapped back with this region's
// weights.
void addCellDiagSource(fv::fvVectorMatrix& eqn, const scalar* d, const Vec3* sCells) {
    scalar* diag = eqn.ldu().diag().data();
    Vec3* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            diag[c] += d[c];
            src[c] += sCells[c];
        });
}

class InterRegionPorosity : public fv::FvOption {
public:
    InterRegionPorosity(ChtMultiRegionSolver::Region& r, const RegionList& regions, const std::string& name,
                        const std::string& type, const io::Dictionary& dict, const fv::OptionsHost& host)
        : FvOption(name, type, dict, host), r_(r), regions_(regions) {
        const io::Dictionary& c = coeffs();
        const std::string where = "fvOptions " + name + ": ";
        nbrRegionName_ = c.get<std::string>("nbrRegion");
        foundation_ = type == "foundationInterRegionPorosityForce";
        const std::string method = c.getOrDefault<std::string>("interpolationMethod", "direct");
        const char* wanted = foundation_ ? "intersection" : "cellVolumeWeight";
        if (method != wanted)
            io::refuse("interRegionInterpolation",
                       where + "interpolationMethod " + method + " (" + wanted + " is supported)");
        if (foundation_ && c.found("master")) c.lookupStream("master");
        for (const char* k : {"U", "mu"}) {
            const std::string def = std::string(k) == "U" ? "U" : foundation_ ? "mu" : "thermo:mu";
            const std::string v = c.getOrDefault<std::string>(k, def);
            if (v != def) io::refuse("fvOptions", where + k + " " + v + " (" + def + " is supported)");
        }
        setFieldNames({"U"});
        const std::string model = c.get<std::string>("type");
        if (model != "DarcyForchheimer")
            io::refuse("fvOptions", where + "porosity model " + model + " (DarcyForchheimer is supported)");
        const io::Dictionary* mc = c.findDict(model + "Coeffs");
        if (!mc) mc = &c;
        Vec3 origin, e1{1, 0, 0}, e2{0, 1, 0}, e3{0, 0, 1};
        if (const io::Dictionary* cs = mc->findDict("coordinateSystem"))
            fv::options_detail::readCoordinateSystem(*cs, origin, e1, e2, e3);
        const auto adjust = [&](Vec3 v, const std::string& what) {
            const scalar mx = std::max(v.x, std::max(v.y, v.z));
            if (mx < 0) throw std::runtime_error(where + what + ": cannot have all resistances set to negative");
            for (scalar* x : {&v.x, &v.y, &v.z})
                if (*x < 0) *x *= -mx;
            return v;
        };
        const Vec3 d = adjust(fv::options_detail::readDimensionedVector(*mc, "d"), "d");
        const Vec3 f = adjust(fv::options_detail::readDimensionedVector(*mc, "f"), "f");
        const auto toGlobal = [&](const Vec3& v) {
            return v.x * outer(e1, e1) + v.y * outer(e2, e2) + v.z * outer(e3, e3);
        };
        D_ = toGlobal(d);
        F_ = toGlobal(scalar(0.5) * f);
    }

    void addSup(fv::fvVectorMatrix& /*eqn*/, label) override {
        io::refuse("fvOptions", "fvOptions " + name() +
                                    ": interRegionExplicitPorositySource needs a compressible "
                                    "momentum equation");
    }

    void addSup(const fv::volScalarField& rho, fv::fvVectorMatrix& eqn, label) override {
        if (!ready_) initialise();
        if (foundation_) {
            addFoundation(rho, eqn);
            return;
        }
        if (!host_.mu) throw std::runtime_error(name() + ": no dynamic viscosity for the porosity");
        // (decomposed: every processor's cells of this region, in
        // processor order, as the neighbour's weights see them)
        const bool global = parallel::active();
        auto all = [&](auto v) { return global ? parallel::allGathervOf(v) : v; };
        const std::vector<Vec3> U = all(eqn.psi().internalToHost());
        const std::vector<scalar> rhoC = all(rho.internalToHost());
        const std::vector<scalar> muC = all(host_.mu->internalToHost());
        // This region's fields on the neighbour cells.
        const std::size_t nN = offN_.size() - 1;
        std::vector<Vec3> UN(nN, Vec3{0, 0, 0});
        std::vector<double> rhoN(nN, 0.0), muN(nN, 0.0);
        for (std::size_t c = 0; c < nN; ++c)
            for (label k = offN_[c]; k < offN_[c + 1]; ++k) {
                const std::size_t i = static_cast<std::size_t>(cellsN_[static_cast<std::size_t>(k)]);
                const scalar w = static_cast<scalar>(wN_[static_cast<std::size_t>(k)]);
                UN[c] += w * U[i];
                rhoN[c] += w * rhoC[i];
                muN[c] += w * muC[i];
            }
        // The resistance in the neighbour region, over its zone.
        std::vector<double> diagN(nN, 0.0);
        std::vector<Vec3> srcN(nN, Vec3{0, 0, 0});
        const Tensor I{1, 0, 0, 0, 1, 0, 0, 0, 1};
        for (const label cz : zone_) {
            const std::size_t c = static_cast<std::size_t>(cz);
            const Tensor Cd = scalar(muN[c]) * D_ + (scalar(rhoN[c]) * mag(UN[c])) * F_;
            const scalar iso = tr(Cd);
            diagN[c] += VN_[c] * iso;
            srcN[c] -= VN_[c] * dot(Cd - iso * I, UN[c]);
        }
        // Back to this region's cells (decomposed: from every processor's
        // neighbour cells).
        if (global) {
            diagN = parallel::allGathervOf(diagN);
            srcN = parallel::allGathervOf(srcN);
        }
        const std::size_t n = offO_.size() - 1;
        std::vector<scalar> diag(n, 0);
        std::vector<Vec3> src(n, Vec3{0, 0, 0});
        for (std::size_t c = 0; c < n; ++c)
            for (label k = offO_[c]; k < offO_[c + 1]; ++k) {
                const std::size_t j = static_cast<std::size_t>(cellsO_[static_cast<std::size_t>(k)]);
                const scalar w = static_cast<scalar>(wO_[static_cast<std::size_t>(k)]);
                diag[c] += w * scalar(diagN[j]);
                src[c] += w * srcN[j];
            }
        diagD_.assign(diag);
        srcD_.assign(src);
        addCellDiagSource(eqn, diagD_.data(), srcD_.data());
    }

    // (public: nvcc's extended device lambdas need a public enclosing function)
    // OpenFOAM 13 interRegionPorosityForce: the porosity resistance in this
    // region's own cells, over the cells the neighbour overlaps (filter >
    // small, OpenFOAM's <name>:porous zone), times the overlap fraction
    // filter: eqn -= filter*(V tr(Cd) U - V (Cd - I tr(Cd)) & U) with Cd =
    // mu D + rho |U| F (mu the thermo's, rho the solver's).
    void addFoundation(const fv::volScalarField& rho, fv::fvVectorMatrix& eqn) {
        // On the device: the zone's cells only (diag and source are 0
        // elsewhere, and stay so from the first call).
        if (!host_.mu) throw std::runtime_error(name() + ": no dynamic viscosity for the porosity");
        const label n = static_cast<label>(filter_.size());
        if (diagD_.size() != n) {
            diagD_.assign(std::vector<scalar>(static_cast<std::size_t>(n), scalar(0)));
            srcD_.assign(std::vector<Vec3>(static_cast<std::size_t>(n), Vec3{0, 0, 0}));
            zoneD_.assign(zone_);
            filterD_.assign(filter_);
        }
        const Vec3* U = eqn.psi().internal().data();
        const scalar* rhoC = rho.internal().data();
        const scalar* muC = host_.mu->internal().data();
        const label* zone = zoneD_.data();
        const scalar* filter = filterD_.data();
        const FvMeshView m = host_.ctx.mesh().view();
        const Tensor D = D_, F = F_;
        scalar* diag = diagD_.data();
        Vec3* src = srcD_.data();
        parallel_for(
            static_cast<label>(zoneD_.size()), VELA_LAMBDA(label i) {
                const label c = zone[i];
                const Tensor I{1, 0, 0, 0, 1, 0, 0, 0, 1};
                const Tensor Cd = muC[c] * D + (rhoC[c] * mag(U[c])) * F;
                const scalar iso = tr(Cd);
                diag[c] = filter[c] * (m.V[c] * iso);
                src[c] = filter[c] * (-(m.V[c] * dot(Cd - I * iso, U[c])));
            });
        addCellDiagSource(eqn, diagD_.data(), srcD_.data());
    }

private:
    void initialise() {
        const std::string where = "fvOptions " + name() + ": ";
        ChtMultiRegionSolver::Region* nbr = nullptr;
        for (const auto& rp : regions_)
            if (rp->name == nbrRegionName_) nbr = rp.get();
        if (!nbr) throw std::runtime_error(where + "nbrRegion " + nbrRegionName_ + " is not a region of the case");
        if (!r_.fluid) io::refuse("fvOptions", where + "interRegionExplicitPorositySource needs a fluid region");
        const PolyMesh& me = host_.polyMesh;
        if (!nbr->fluid) io::refuse("fvOptions", where + "nbrRegion " + nbrRegionName_ + " must be a fluid region");
        const PolyMesh& other = nbr->fluid->polyMeshRef();
        if (foundation_) {
            // filter = the sum of the intersection weights (overlap over the
            // cell's volume) of the neighbour's cells.
            // (The porosity force is its own master: this region's mesh is
            // the intersection's source.)
            // Decomposed: against the neighbour's cells of every processor.
            PolyMesh gathered;
            if (parallel::active()) {
                MeshGeometry go;
                gatherMesh(other, nbr->ctx->mesh().hostGeometry(), gathered, go);
            }
            const CellVolumeWeights w =
                cellVolumeWeights(me, parallel::active() ? gathered : other, OverlapTolerance::target);
            const std::size_t n = w.offsets.size() - 1;
            filter_.assign(n, 0);
            for (std::size_t c = 0; c < n; ++c) {
                double sw = 0;
                for (label k = w.offsets[c]; k < w.offsets[c + 1]; ++k)
                    sw += w.volumes[static_cast<std::size_t>(k)] / w.targetVolumes[c];
                filter_[c] = static_cast<scalar>(sw);
                if (filter_[c] > (std::numeric_limits<scalar>::epsilon() < 1e-10 ? scalar(1e-15) : scalar(1e-6)))
                    zone_.push_back(static_cast<label>(c));
            }
            ready_ = true;
            return;
        }
        // Decomposed (as v1912 in parallel): this processor's cells against
        // the neighbour's cells of every processor, and this processor's
        // neighbour cells against this region's cells of every processor.
        // The porous zone is then this processor's neighbour list, so v1912
        // repeats a cell by its internal faces on this processor (fewer at a
        // processor boundary than in a serial run).
        PolyMesh gOther, gMe;
        if (parallel::active()) {
            MeshGeometry go;
            gatherMesh(other, nbr->ctx->mesh().hostGeometry(), gOther, go);
            MeshGeometry gm;
            gatherMesh(me, host_.ctx.mesh().hostGeometry(), gMe, gm);
        }
        const bool global = parallel::active();
        const CellVolumeWeights wo = cellVolumeWeights(me, global ? gOther : other),
                                wn = cellVolumeWeights(other, global ? gMe : me);
        offO_.assign(wo.offsets.begin(), wo.offsets.end());
        cellsO_.assign(wo.cells.begin(), wo.cells.end());
        wO_.assign(wo.weights.begin(), wo.weights.end());
        offN_.assign(wn.offsets.begin(), wn.offsets.end());
        cellsN_.assign(wn.cells.begin(), wn.cells.end());
        wN_.assign(wn.weights.begin(), wn.weights.end());
        zone_.assign(other.neighbour.begin(), other.neighbour.end());
        const std::vector<scalar>& V = nbr->ctx->mesh().hostGeometry().cellVolumes;
        VN_.assign(V.begin(), V.end());
        ready_ = true;
    }

    ChtMultiRegionSolver::Region& r_;
    const RegionList& regions_;
    std::string nbrRegionName_;
    Tensor D_{}, F_{};
    bool ready_ = false, foundation_ = false;
    std::vector<scalar> filter_;
    std::vector<label> offO_, cellsO_, offN_, cellsN_, zone_;
    std::vector<double> wO_, wN_;
    std::vector<scalar> VN_;
    Array<scalar> diagD_;
    Array<Vec3> srcD_;
    Array<label> zoneD_;
    Array<scalar> filterD_;
};

std::unique_ptr<fv::FvOption> makeRegionOption(ChtMultiRegionSolver::Region& r, const RegionList& regions,
                                               const std::string& name, const std::string& type,
                                               const io::Dictionary& dict, const fv::OptionsHost& host) {
    if (type == "jouleHeatingSource") {
        if (!r.solid)
            io::refuse("fvOptions", "region " + r.name + ": " + name +
                                        ": jouleHeatingSource is supported in the solid regions of chtMultiRegion "
                                        "cases");
        return std::make_unique<JouleHeatingSource>(r, name, type, dict, host);
    }
    if (type == "foundationSolidElectricalConduction") {
        if (!r.solid)
            io::refuse("fvModels",
                       "region " + r.name + ": " + name + ": solidElectricalConduction is supported in solid regions");
        return std::make_unique<SolidElectricalConduction>(r, name, "solidElectricalConduction", dict, host);
    }
    if (type == "constantHeatTransfer" || type == "variableHeatTransfer" || type == "tabulatedHeatTransfer" ||
        type == "foundationInterRegionHeatTransfer")
        return std::make_unique<InterRegionHeatTransfer>(r, regions, name, type, dict, host);
    if (type == "interRegionExplicitPorositySource" || type == "foundationInterRegionPorosityForce")
        return std::make_unique<InterRegionPorosity>(r, regions, name, type, dict, host);
    for (const char* t : {"tabulatedNTUHeatTransfer"})
        if (type == t)
            io::refuse("fvOptions", "region " + r.name + ": " + name + ": " + type +
                                        " is not supported yet (constantHeatTransfer, variableHeatTransfer and "
                                        "tabulatedHeatTransfer are)");
    return nullptr;
}

}  // namespace

ChtMultiRegionSolver::ChtMultiRegionSolver(const std::string& caseDir, std::ostream& log, bool transient,
                                           bool twoPhaseEuler, bool solidFoam)
    : caseDir_(caseDir), log_(log), transient_(transient), twoPhaseEuler_(twoPhaseEuler), solidFoam_(solidFoam) {
    cpu0_ = cpuSeconds();
    fv::setRegionCouplingActive(true);
    case_ = std::make_unique<io::Case>(caseDir);
    const io::ControlDict& control = case_->control();
    ResumeState* const carried = carriedChtState();
    // (rebuilt after a region's mesh swap: the time of the swap)
    const io::TimeDir t0 = carried ? io::TimeDir{carried->time->value(), carried->time->timeName()}
                                   : io::startTimeDir(case_->dataDir(), control);
    // A restart: the time index and time steps of <start>/uniform/time, as
    // OpenFOAM's Time (the initial time-step adjustment is only done at
    // index 0; with adjustTimeStep the run continues from the written step).
    long long startIndex = 0;
    double restartDt = 0, restartDt0 = 0;
    double beginTime = t0.value;
    {
        const std::string tf = case_->dataDir() + "/" + t0.name + "/uniform/time";
        if (!carried && io::fileExists(tf)) {
            io::ParseOptions po;
            po.caseDir = caseDir;
            const io::Dictionary d = io::readDictionary(tf, po);
            std::int64_t idx = 0;
            if (d.readIfPresent("index", idx)) startIndex = std::max<long long>(0, idx);
            d.readIfPresent("deltaT", restartDt);
            d.readIfPresent("deltaT0", restartDt0);
            if (io::foundationDialect()) d.readIfPresent("beginTime", beginTime);
        }
    }
    // OpenFOAM 13/14: controlDict's beginTime, else uniform/time's, else
    // the start time (a carried run keeps the first build's).
    if (io::foundationDialect() && !carried) control.dict.readIfPresent("beginTime", beginTime);
    // OpenFOAM 13 engine user time (crank-angle degrees): time names, the
    // time step and uniform/time in user time, the run in seconds.
    const double userScale = foundationUserTimeScale(control);
    if (userScale != 1) {
        case_->setUserTimeScale(userScale);
        restartDt /= userScale;
        restartDt0 /= userScale;
    }
    time_ = std::make_unique<RunTime>(control, t0.value, startIndex, userScale);
    if (control.adjustTimeStep && restartDt > 0)
        time_->setRestartDeltaT(restartDt, restartDt0 > 0 ? restartDt0 : restartDt);
    if (io::foundationDialect()) {
        if (carried) beginTime = carried->time->beginTime();
        time_->setBeginTime(beginTime);
        io::setFoundationBeginTime(beginTime);
    }
    log_ << "Create time\n\n";
    if (io::foundationDialect())
        fv::setFoundationSteadyRelaxation(!(solidFoam_ ? !case_->fvSolution().findDict("SIMPLE") : transient_));

    // Fluid regions first, then solid regions (each in the listed order),
    // as OpenFOAM creates and solves them. solidFoam: the case root is the
    // one solid region, steady when fvSolution has a SIMPLE dictionary.
    if (solidFoam_) {
        transient_ = !case_->fvSolution().findDict("SIMPLE");
        auto r = std::make_unique<Region>();
        r->solid = true;
        regions_.push_back(std::move(r));
    }
    const auto groups =
        solidFoam_ ? std::vector<std::pair<std::string, std::vector<std::string>>>{} : readRegionProperties(*case_);
    for (const char* kind : {"fluid", "film", "solid"}) {
        for (const auto& [type, names] : groups) {
            if (type != "fluid" && type != "solid" && !(type == "film" && io::foundationDialect()))
                io::refuse("regionProperties", "region type " + type + " (fluid and solid are)");
            if (type != kind) continue;
            for (const std::string& n : names) {
                auto r = std::make_unique<Region>();
                r->name = n;
                r->solid = type == "solid";
                if (type == "film") filmRegionNames_.insert(n);
                regions_.push_back(std::move(r));
            }
        }
    }
    if (regions_.empty()) throw std::runtime_error("constant/regionProperties lists no regions");
    // OpenFOAM 13 regions that move (a mover in constant/<region>/
    // dynamicMeshDict): every region's couples with other regions are then
    // stitched again at each move.
    movingRegions_ = false;
    if (io::foundationDialect())
        for (const auto& rp : regions_) movingRegions_ = movingRegions_ || regionMeshMoves(caseDir, rp->name);
    allowMovingRegionCouples(movingRegions_);
    if (movingRegions_ && !transient_) io::refuse("dynamicMesh", "moving regions in a steady foamMultiRun case");
    // OpenFOAM 13 non-conformal couples between regions are stitched with
    // the neighbour regions' meshes: at their current points once they are
    // built, as stored in the case before.
    setNonConformalRegionMeshReader([this, caseDir](const std::string& region) -> std::shared_ptr<const PolyMesh> {
        // (decomposed: the region's whole mesh, at its current points)
        if (parallel::nRanks() > 1) {
            if (const auto ctx = parallel::regionDecomposedNcc(region))
                if (ctx->couples) return std::shared_ptr<const PolyMesh>(ctx, &parallel::decomposedRegionMesh(*ctx));
            return std::make_shared<const PolyMesh>(io::readPolyMesh(io::polyMeshDir(caseDir, region)));
        }
        for (const auto& rp : regions_) {
            if (rp->name != region) continue;
            const PolyMesh* m = nullptr;
            if (rp->pimple)
                m = &rp->pimple->currentPolyMesh();
            else if (rp->moved)
                m = rp->moved.get();
            else if (rp->cs && rp->mesh)
                m = &rp->cs->polyMesh();  // a static solid: as read at the start
            if (m) return std::shared_ptr<const PolyMesh>(std::shared_ptr<const PolyMesh>{}, m);
        }
        // A rebuilt solver: a moving solid not built yet is at its current points.
        if (const ResumeState* c = carriedChtState())
            if (auto it = c->regions.find(region); it != c->regions.end() && it->second.moved) return it->second.moved;
        return std::make_shared<const PolyMesh>(io::readPolyMesh(io::polyMeshDir(caseDir, region)));
    });

    for (auto& rp : regions_) {
        Region& r = *rp;
        if (r.solid) continue;
        if (filmRegionNames_.count(r.name)) {
            // OpenFOAM 13 film region: the film solver owns mesh, fields and thermo.
            if (!transient_) io::refuse("film", "film regions in a steady run");
            r.film13 = std::make_unique<IsothermalFilmSolver>(caseDir, log_, r.name, true);
            r.ctx = const_cast<fv::FvContext*>(&r.film13->context());
            r.thermo = &r.film13->thermo();
            r.p = &r.thermo->p();
            continue;
        }
        log_ << "Create fluid mesh for region " << r.name << " for time = " << t0.name << "\n\n";
        // The region's own option types, for the options the fluid solver creates.
        const fv::ScopedOptionFactory regionOptions(
            [this, &r](const std::string& n, const std::string& type, const io::Dictionary& d,
                       const fv::OptionsHost& h) { return makeRegionOption(r, regions_, n, type, d, h); });
        if (twoPhaseEuler_) {
            // createFluidFields.H: a twoPhaseSystem per fluid region.
            r.euler = std::make_unique<TwoPhaseEulerSolver>(caseDir, log_, r.name);
            if (io::foundationDialect() && !r.euler->of13())
                io::refuse("foamMultiRun", "region " + r.name +
                                               ": a multiphaseEuler region whose models OpenFOAM 13's multiphaseEuler "
                                               "forms do not cover yet");
            if (!r.euler->reacting() || (r.euler->nPhases() != 2 && !r.euler->of13()))
                io::refuse("chtMultiRegionTwoPhaseEulerFoam",
                           "region " + r.name +
                               ": the fluid regions need a reacting two-phase system (phaseProperties type "
                               "...TwoPhaseSystem with two phases)");
            if (!r.euler->of13()) r.euler->setTurbulenceEveryOuter(true);
            r.ctx = const_cast<fv::FvContext*>(&r.euler->context());
            // The phase whose temperature carries the coupled walls.
            int found = -1;
            for (int ph = 0; ph < 2; ++ph) {
                const fv::volScalarField& Tp = r.euler->phaseThermo(ph).T();
                for (label k = 0; k < Tp.nPatches(); ++k) {
                    if (fv::isExternalWallTemperatureType(Tp.patchField(k).type()))
                        io::refuse("chtMultiRegionTwoPhaseEulerFoam",
                                   "region " + r.name + ": externalWallHeatFluxTemperature in a two-phase region");
                    if (!fv::isCoupledTemperatureType(Tp.patchField(k).type())) continue;
                    if (found >= 0 && found != ph && !r.euler->of13())
                        io::refuse("chtMultiRegionTwoPhaseEulerFoam",
                                   "region " + r.name + ": coupled walls on the temperatures of both phases");
                    found = ph;
                }
            }
            r.coupledPhase = std::max(found, 0);
            r.thermo = &r.euler->phaseThermo(r.coupledPhase);
            r.p = &r.thermo->p();
            for (const Patch& p : r.ctx->patches()) {
                if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "processorCyclic")
                    io::refuse("multiRegionCoupled", "region " + r.name + ", patch " + p.name + ": " + p.type +
                                                         " patches in multi-region cases are not supported yet");
            }
            continue;
        }
        // OpenFOAM 13 multicomponentFluid regions: the fluid solver solves
        // the species (BuoyantSolver reads the module).
        std::string module;
        if (const io::Dictionary* rs = case_->control().dict.findDict("regionSolvers");
            rs && io::foundationDialect())
            rs->readIfPresent(r.name, module);
        const bool multicomponent = module == "multicomponentFluid";
        if (module == "compressibleVoF") {
            // OpenFOAM 13 compressibleVoF region: run by its stages in the
            // foamMultiRun loop.
            if (!transient_) io::refuse("foundationDialect", "region " + r.name + ": steady compressibleVoF regions");
            r.vof = std::make_unique<CompressibleInterSolver>(caseDir, log_, false, false, r.name);
            r.vof->refuseInMultiRun(r.name);
            r.ctx = const_cast<fv::FvContext*>(&r.vof->context());
            r.thermo = const_cast<thermo::FluidThermo*>(&r.vof->thermoOf(1));
            r.p = &r.vof->pStatic();
            vofRegions_ = true;
            for (const Patch& p : r.ctx->patches()) {
                if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "processorCyclic")
                    io::refuse("multiRegionCoupled", "region " + r.name + ", patch " + p.name + ": " + p.type +
                                                         " patches in multi-region cases are not supported yet");
            }
            continue;
        }
        // The clouds fvModel (the translation leaves it to the solver): the
        // region's cloud, in foamMultiRun cases with film regions.
        bool clouds = false;
        if (io::foundationDialect()) {
            const std::string fm = caseDir + "/constant/" + r.name + "/fvModels";
            if (io::fileExists(fm)) {
                const io::Dictionary d = io::readDictionary(fm, case_->parseOptions());
                for (const io::Entry* e : d.entries())
                    if (e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "clouds") {
                        if (clouds || filmRegionNames_.empty() || !multicomponent)
                            io::refuse("fvModels", "region " + r.name + ": " + fm +
                                                       ": the clouds fvModel is supported once in a multicomponentFluid "
                                                       "region of a foamMultiRun case with film regions");
                        clouds = true;
                    }
            }
        }
        if (multicomponent && !transient_)
            io::refuse("foundationDialect", "region " + r.name + ": steady multicomponentFluid regions are not supported yet");
        if (transient_) {
            std::unique_ptr<solvers::ResumeState> swapped;
            if (carried)
                if (auto it = carried->regions.find(r.name); it != carried->regions.end())
                    swapped = std::move(it->second.fluid);
            {
                // The swapped region reads its mesh and mapped fields from
                // its overlay.
                const RegionOverlayScope scope(swapped ? swapped->overlay : nullptr);
                r.pimple = std::make_unique<BuoyantPimpleSolver>(
                    caseDir, log_, r.name, io::foundationDialect() && regionMeshMoves(caseDir, r.name));
                if (swapped) {
                    r.pimple->resume(std::move(swapped));
                    carriedMeshToMesh().reset();
                }
            }
            r.restitch = movingRegions_;
            // movingMappedWallVelocity: (Cf - Cf0)/deltaT of the neighbour
            // region's original faces, from its points now and at the start
            // of the step.
            r.pimple->setMappedWallVelocity([this](const std::string& region, const std::vector<int>& faces, double dt,
                                                   std::vector<Vec3>& Up) {
                for (const auto& rp : regions_) {
                    if (rp->name != region) continue;
                    if (!rp->moved) return false;
                    if (parallel::nRanks() > 1) {
                        // (decomposed: the faces of the region's whole mesh,
                        // in its couple region)
                        const auto ctx = parallel::regionDecomposedNcc(region);
                        if (!ctx || !ctx->couples) return false;
                        const PolyMesh& m = parallel::decomposedRegionMesh(*ctx);
                        if (ctx->previousPoints.size() != m.points.size()) return false;
                        Up.resize(faces.size());
                        for (std::size_t k = 0; k < faces.size(); ++k) {
                            const label f = parallel::decomposedRegionFace(*ctx, faces[k]);
                            if (f < 0)
                                throw std::logic_error("movingMappedWallVelocity: a face outside region " + region +
                                                       "'s couple region");
                            Vec3 c, c0, a;
                            geom::faceCentreAndArea(m.face(f), m.faceSize(f), m.points.data(), foundationGeometry(),
                                                    c, a);
                            geom::faceCentreAndArea(m.face(f), m.faceSize(f), ctx->previousPoints.data(),
                                                    foundationGeometry(), c0, a);
                            Up[k] = (c - c0) / static_cast<scalar>(dt);
                        }
                        return true;
                    }
                    const PolyMesh& m = *rp->moved;
                    Up.resize(faces.size());
                    for (std::size_t k = 0; k < faces.size(); ++k) {
                        const label f = faces[k];
                        Vec3 c, c0, a;
                        geom::faceCentreAndArea(m.face(f), m.faceSize(f), m.points.data(), foundationGeometry(), c, a);
                        geom::faceCentreAndArea(m.face(f), m.faceSize(f), rp->stepStart.data(), foundationGeometry(),
                                                c0, a);
                        Up[k] = (c - c0) / static_cast<scalar>(dt);
                    }
                    return true;
                }
                return false;
            });
            r.fluid = r.pimple.get();
            if (clouds) r.pimple->setUpFoundationCloud();
        } else {
            r.simple = std::make_unique<BuoyantSimpleSolver>(caseDir, log_, r.name);
            r.fluid = r.simple.get();
        }
        r.ctx = const_cast<fv::FvContext*>(&r.fluid->context());
        if (!io::foundationDialect()) r.frozenFlow = r.fluid->algorithmSwitch("frozenFlow");
        r.thermo = &r.fluid->thermo();
        r.p = &r.thermo->p();
        for (const Patch& p : r.ctx->patches()) {
            // (plain cyclics: the fluid solver's own coupled faces)
            if (p.type == "cyclicAMI" || p.type == "processorCyclic")
                io::refuse("multiRegionCoupled", "region " + r.name + ", patch " + p.name + ": " + p.type +
                                                     " patches in multi-region cases are not supported yet");
        }
    }

    for (auto& rp : regions_) {
        Region& r = *rp;
        if (!r.solid) continue;
        // A rebuilt solver: the solid's fields now (and its mesh as read at
        // the start).
        const ResumeState::RegionState* snap = nullptr;
        if (carried)
            if (auto it = carried->regions.find(r.name); it != carried->regions.end()) snap = &it->second;
        const RegionOverlayScope scope(snap ? snap->overlay : nullptr);
        log_ << "Create solid mesh for region " << r.name << " for time = " << t0.name << "\n\n";
        r.cs = std::make_unique<io::Case>(caseDir, r.name);
        r.cs->setUserTimeScale(case_->userTimeScale());
        const PolyMesh& pm = r.cs->readMesh();
        if (solidFoam_) r.motion = fv::MeshMotion::New(caseDir, pm, r.cs->meshExtras());
        r.restitch = movingRegions_;
        if (!solidFoam_ && movingRegions_ && regionMeshMoves(caseDir, r.name)) {
            r.motion = fv::MeshMotion::New(caseDir, pm, r.cs->meshExtras(), r.name);
            if (!r.motion || !r.motion->solidBody() || r.motion->multi() || r.motion->list())
                io::refuse("dynamicMesh",
                           "region " + r.name +
                               ": moving solid regions other than one solidBody motion are not supported "
                               "yet");
            r.moved = std::make_unique<PolyMesh>(pm);
            if (snap && snap->moved) r.moved->points = snap->moved->points;
        }
        for (const Patch& p : pm.patches) {
            if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "processorCyclic")
                io::refuse("multiRegionCoupled", "region " + r.name + ", patch " + p.name + ": " + p.type +
                                                     " patches in multi-region cases are not supported yet");
        }
        // Decomposed runs: couples with other regions are stitched on the
        // whole meshes of the regions (parallel/split_ncc).
        if (parallel::nRanks() > 1 && parallel::any(parallel::hasNonConformalCouples(pm))) {
            auto ctx = parallel::makeDecomposedNcc(pm, io::polyMeshDir(r.cs->dir(), r.name),
                                                   io::polyMeshDir(r.cs->dataDir(), r.name));
            ctx->region = r.name;
            parallel::registerRegionDecomposedNcc(ctx);
        }
        // Decomposed runs: processor patches become coupled faces to ghost
        // cells filled from the neighbouring processors.
        const std::vector<parallel::ProcessorPatch> procPatches = parallel::processorPatches(pm, r.cs->meshExtras());
        label haloOffset = 0;
        // A restarted moving solid (v2412 solidFoam): OpenFOAM's mesh, and so
        // the first motion solve and energy equation, is at the points
        // written at the start time, not constant/polyMesh's.
        if (solidFoam_ && r.motion && t0.value != 0 && !snap && procPatches.empty() && !parallel::active()) {
            const std::string f = r.cs->dataDir() + "/" + t0.name + "/polyMesh/points";
            if (io::fileExists(f)) {
                r.moved = std::make_unique<PolyMesh>(pm);
                r.moved->points = io::readPoints(f);
                if (r.moved->points.size() != pm.points.size())
                    throw std::runtime_error(f + ": " + std::to_string(r.moved->points.size()) +
                                             " points, the mesh has " + std::to_string(pm.points.size()));
                r.movedFromRestart = true;
            }
        }
        // (decomposed: every process takes the coupled path, whose set-up has
        // collectives, also for a mesh, e.g. a region, with no processor patch)
        if (procPatches.empty() && !parallel::active()) {
            // (a rebuilt moving solid: stitched at its current points)
            r.mesh = std::make_unique<FvMesh>((snap || r.movedFromRestart) && r.moved ? *r.moved : pm);
        } else {
            const MeshGeometry g = computeGeometry(pm);
            Couplings cp = buildCouplings(pm, g, std::vector<char>(pm.patches.size(), 0));
            haloOffset = parallel::addProcessorCouplings(cp, pm, g, procPatches);
            r.mesh = std::make_unique<FvMesh>(pm, std::move(cp));
        }
        r.ctxOwn = std::make_unique<fv::FvContext>(*r.mesh);
        r.ctx = r.ctxOwn.get();
        if (!procPatches.empty())
            r.ctx->setProcessorHalo(std::make_shared<const parallel::ProcessorHalo>(
                                        procPatches, parallel::processorFaceCells(pm, procPatches), pm.nCells),
                                    haloOffset);
        r.ctx->registry().setTime(t0.value);
        r.schemes = std::make_unique<fv::FvSchemes>(r.cs->fvSchemes());
        if (solidFoam_ && r.motion) setUpSolidMotion(r, t0.name, t0.value);

        log_ << "*** Reading solid mesh thermophysical properties for region " << r.name << "\n\n";
        if (io::foundationDialect() && !r.cs->hasField("p", t0.name)) {
            // OpenFOAM Foundation solids have no pressure field; the solid
            // thermo does not depend on it.
            r.pOwn = std::make_unique<fv::volScalarField>(*r.ctx, "p", scalar(1e5), "calculated");
            r.noPressureFile = true;
        } else {
            r.pdata = r.cs->readField("p", t0.name);
            r.pOwn = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, r.pdata));
        }
        r.p = r.pOwn.get();
        r.thermoOwn = std::make_unique<thermo::FluidThermo>(*r.ctx, *r.cs, t0.name, *r.pOwn);
        r.thermo = r.thermoOwn.get();
        if (!r.thermo->solidThermo())
            io::refuse("thermophysicalProperties", "region " + r.name + " is listed as solid but its thermoType is " +
                                                       r.thermo->settings().type + " (heSolidThermo is needed)");
        r.rho = std::make_unique<fv::volScalarField>(*r.ctx, "rho", scalar(0), "calculated");
        r.thermo->rho(*r.rho);
        refuseSolidRadiation(*r.cs, r.name);
        if (const io::Dictionary* rs = case_->control().dict.findDict("regionSolvers");
            rs && io::foundationDialect() && rs->found(r.name) && rs->get<std::string>(r.name) == "solidDisplacement") {
            if (solidFoam_ || r.motion || parallel::active())
                io::refuse("foundationDialect", "region " + r.name +
                                                    ": solidDisplacement regions that move or run decomposed are "
                                                    "not supported yet");
            r.disp = std::make_unique<SolidDisplacementSolver>(caseDir, log_, r.name);
        }
        if (io::foundationDialect() && r.thermo->settings().anisotropic && !r.thermo->zoneMixture()) {
            // OpenFOAM 13/14 anisotropic: the patches Kappa is not aligned
            // with, by sum(|Sf| |t|)/sum(|Sf| |n & Kappa|) > 1e-3 with t the
            // tangential part of n & Kappa.
            r.aniso13 = true;
            const SymmTensor K = r.thermo->settings().kappaTensor;
            const auto& g = r.ctx->mesh().hostGeometry();
            const fv::volScalarField& T = r.thermo->T();
            r.unaligned.assign(static_cast<std::size_t>(T.nPatches()), 0);
            for (label i = 0; i < T.nPatches(); ++i) {
                const fv::PatchField<scalar>& pf = T.patchField(i);
                if (pf.coupled() || pf.isEmpty() || parallel::sum(static_cast<scalar>(pf.size())) == 0) continue;
                double st = 0, sk = 0;
                for (label k = 0; k < pf.size(); ++k) {
                    const Vec3 Sf = g.faceAreas[static_cast<std::size_t>(pf.start() + k)];
                    const scalar a = mag(Sf);
                    const Vec3 n = Sf / a;
                    const Vec3 nK = dot(n, K);
                    st += a * mag(nK - n * dot(nK, n));
                    sk += a * mag(nK);
                }
                const double factor = static_cast<double>(parallel::sum(static_cast<scalar>(st))) / parallel::sum(static_cast<scalar>(sk));
                if (factor > 1e-3) {
                    r.unaligned[static_cast<std::size_t>(i)] = 1;
                    log_ << "    Kappa is not aligned with patch " << r.ctx->patches()[static_cast<std::size_t>(i)].name
                         << " by an alignment factor of " << num(factor) << " (0=aligned, 1=unaligned)\n"
                         << "        heat-flux correction will be applied.\n";
                    if (parallel::active())
                        io::refuse("thermophysicalTransport",
                                   "region " + r.name +
                                       ": an anisotropic solid not aligned with its walls in a "
                                       "decomposed run");
                    if (T.patchField(i).type() == fv::foundationExternalTemperatureType())
                        io::refuse("thermophysicalTransport",
                                   "region " + r.name + ", patch " +
                                       r.ctx->patches()[static_cast<std::size_t>(i)].name +
                                       ": externalTemperature on a wall an anisotropic Kappa is not aligned with");
                }
            }
        }

        // Finite-volume options of the region (createSolidFields.H).
        fv::OptionsHost host{*r.ctx,
                             pm,
                             r.cs->meshExtras(),
                             caseDir,
                             t0.name,
                             log_,
                             [this] { return time_->value(); },
                             [this] { return time_->writeTime(); },
                             [this](double x) { return num(x); },
                             scalar(0)};
        host.region = r.name;
        if (io::foundationDialect()) host.solidEnergyName = r.thermo->he().name();
        host.extraOptions = [this, &r](const std::string& n, const std::string& type, const io::Dictionary& d,
                                       const fv::OptionsHost& h) {
            return makeRegionOption(r, regions_, n, type, d, h);
        };
        r.optionsHost = std::make_unique<fv::OptionsHost>(std::move(host));
        log_ << "    Adding fvOptions\n\n";
        r.options = std::make_unique<fv::FvOptions>(*r.optionsHost);
        r.options->setDensity(r.rho.get(), nullptr, r.thermo, r.schemes.get());
        const io::Dictionary* algo = r.cs->fvSolution().findDict(transient_ ? "PIMPLE" : "SIMPLE");
        if (algo) r.nNonOrthCorr = algo->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
        // chtMultiRegionFoam (solveSolid.H) from v2112 reads the solid's
        // nNonOrthogonalCorrectors but solves its energy once; v1912 to v2106
        // and the steady solver loop over them.
        if (transient_ && !solidFoam_ && io::esiSince(2112)) r.nNonOrthCorr = 0;
        if (solidFoam_) {
            // v2412 solidFoam: PIMPLE solves the energy nCorrectors times per
            // outer corrector (no non-orthogonal loop).
            if (transient_) r.nCorr = algo ? std::max<label>(algo->getOrDefault<label>("nCorrectors", 1), 1) : 1;
            if (!r.motion && algo && algo->found("meshFluxCorrection") && algo->get<bool>("meshFluxCorrection"))
                io::notices().ignored(*algo, "meshFluxCorrection",
                                      "meshFluxCorrection has no effect on a static mesh (OpenFOAM v2412 stops "
                                      "with 'mesh flux field does not exist')");
        }
        // betavSolid (optional): the solid volume fraction scaling the
        // energy equation, ddt(betav*rho, h) - laplacian(betav*alpha, h).
        if (r.cs->hasField("betavSolid", t0.name)) {
            r.betavData = r.cs->readField("betavSolid", t0.name);
            r.betav = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, r.betavData));
        }
        if (transient_ || solidFoam_ || (r.solid && io::foundationDialect())) {
            for (const char* term : {"ddt(rho,h)", "ddt(betav*rho,h)"}) {
                const auto kind = r.schemes->ddt(term).kind;
                if (!transient_ && !solidFoam_) {
                    if (kind == fv::DdtScheme::Kind::steadyState) continue;
                    r.transientSolid = true;
                }
                // A solid may be steady in a transient run (reverseBurner):
                // its ddt term vanishes. (solidFoam with SIMPLE keeps an
                // Euler ddt term.)
                if (r.solid && kind == fv::DdtScheme::Kind::steadyState) {
                    r.steadyDdt = true;
                    continue;
                }
                // backward: chtMultiRegionFoam solids only (solidFoam and
                // moving solids keep Euler).
                if (kind == fv::DdtScheme::Kind::backward && r.solid && !solidFoam_ && !r.ctx->mesh().moving()) {
                    r.solidDdt = fv::DdtScheme::Kind::backward;
                    continue;
                }
                if (kind != fv::DdtScheme::Kind::Euler)
                    io::refuse("ddtSchemes", "region " + r.name +
                                                 ": only the Euler and backward time schemes are supported (" +
                                                 std::string(term) + ")");
            }
        }
    }

    // Couplings: every coupled temperature patch samples a patch of another
    // region.
    for (auto& rp : regions_) {
        Region& r = *rp;
        // OpenFOAM 13 multiphaseEuler regions: the coupled walls of every
        // phase temperature (the other conditions: the coupled phase's).
        const bool euler13 = r.euler && r.euler->of13();
        const int nT = euler13 ? r.euler->nPhases() : 1;
        for (int tph = 0; tph < nT; ++tph) {
            if (euler13) r.thermo = &r.euler->phaseThermo(tph);
            const fv::volScalarField& T = r.temperature();
            for (label i = 0; i < T.nPatches(); ++i) {
                const fv::PatchField<scalar>& pf = T.patchField(i);
                if (euler13 && pf.type() != fv::multiphaseCoupledTemperatureType()) {
                    if (fv::isCoupledTemperatureType(pf.type()))
                        io::refuse("coupledTemperature", "region " + r.name + ", patch " + r.ctx->patches()[i].name +
                                                             ": " + pf.type() + " on " + T.name() +
                                                             " of a multiphaseEuler region "
                                                             "(multiphaseCoupledTemperature is supported)");
                    if (tph != r.coupledPhase) continue;
                }
                if (fv::isExternalWallTemperatureType(pf.type())) {
                    r.externalWalls.push_back(parseExternalWall(r, i));
                    continue;
                }
                if (pf.type() == fv::lumpedMassWallTemperatureType()) {
                    r.lumpedWalls.push_back(parseLumpedMassWall(r, i));
                    continue;
                }
                if (!fv::isCoupledTemperatureType(pf.type())) continue;
                // Coupled to another world (sampleWorld): the condition itself
                // exchanges with it.
                if (dynamic_cast<const fv::WorldCoupledTemperaturePatchField*>(&pf)) continue;
                const Patch& p = r.ctx->patches()[i];
                const PatchMapping& mp = p.mapping;
                if (mp.sampleRegion.empty() || mp.samplePatch.empty())
                    throw std::runtime_error("region " + r.name + ", patch " + p.name + ": " + pf.type() +
                                             " needs a mappedWall patch with sampleRegion and samplePatch");
                if (mp.sampleMode != "nearestPatchFace" && mp.sampleMode != "nearestPatchFaceAMI" &&
                    mp.sampleMode != "intersection")
                    io::refuse("mappedSampleMode", "region " + r.name + ", patch " + p.name + ": sampleMode " +
                                                       mp.sampleMode +
                                                       " between regions (nearestPatchFace, nearestPatchFaceAMI and "
                                                       "OpenFOAM 13's method intersection are supported)");
                // Settings of the condition: the plain solid-solid form.
                const io::Dictionary& pd = r.temperatureData().patches[static_cast<std::size_t>(i)].dict;
                const std::string where = "region " + r.name + ", patch " + p.name + ": ";
                const bool twoPhase = pf.type() == fv::twoPhaseCoupledTemperatureType();
                bool wantQr = false, wantQrNbr = false, inertia = false;
                double resistance = 0;
                scalar hOwn14 = 0;
                std::vector<scalar> qs13;  // OpenFOAM 13/14 qs or Qs, per face
                scalar qrRelax14 = 1;      // OpenFOAM 14 qrRelaxation, qrPrevious
                std::vector<double> qrPrev14;
                bool relax14 = false;
                int tpLiquid = -1, tpVapour = -1;
                const Region* sampled = nullptr;
                for (const auto& q : regions_)
                    if (q->name == mp.sampleRegion) sampled = q.get();
                const bool multiphase = euler13 || (sampled && sampled->euler && sampled->euler->of13());
                if (multiphase) {
                    // OpenFOAM 13 multiphaseCoupledTemperature (each phase T of
                    // a multiphaseEuler region) against coupledTemperature (a
                    // solid, Tnbr a phase T): the conductances alpha kappaEff
                    // deltaCoeffs of the phases sum on the fluid's side.
                    if (!sampled || (euler13 ? !sampled->solid : !r.solid))
                        io::refuse("coupledTemperature", where +
                                                             "a multiphaseEuler region coupled with a region that is "
                                                             "not a solid");
                    const std::string want =
                        euler13 ? fv::multiphaseCoupledTemperatureType() : std::string("coupledTemperature");
                    if (!euler13 && pf.type() != fv::radCoupledTemperatureType())
                        io::refuse("coupledTemperature",
                                   where + pf.type() + " against a multiphaseEuler region (" + want + " is supported)");
                    for (const char* key : {"qr", "qrNbr"}) {
                        const std::string q = pd.getOrDefault<std::string>(key, "none");
                        if (q != "none")
                            io::refuse("coupledTemperature", where + key + " " + q +
                                                                 " next to a "
                                                                 "multiphaseEuler region");
                    }
                    for (const char* key :
                         {"qs", "Qs", "thicknessLayers", "kappaLayers", "thermalInertia", "useImplicit"})
                        if (pd.found(key))
                            io::refuse("coupledTemperature", where + key + " next to a multiphaseEuler region");
                    const std::string Tnbr = pd.getOrDefault<std::string>("Tnbr", "T");
                    if (euler13 ? Tnbr != "T"
                                : (Tnbr.rfind("T.", 0) != 0 || sampled->euler->phaseIndex(Tnbr.substr(2)) < 0))
                        throw std::runtime_error(
                            where + "Tnbr " + Tnbr +
                            (euler13 ? " (the solid's T expected)"
                                     : " should name a phase temperature T.<phase> of region " + sampled->name));
                } else if (twoPhase) {
                    // compressible::turbulentTemperatureTwoPhaseRadCoupledMixed:
                    // a solid (region solid, kappaMethod solidThermo, Tnbr the
                    // liquid's T) against the liquid of a two-phase Euler region
                    // (region fluid, kappaMethod phaseSystem, Tnbr T), with the
                    // vapour (otherPhase) beside it.
                    const std::string side = pd.get<std::string>("region");
                    if (side != "solid" && side != "fluid")
                        throw std::runtime_error(where + "region " + side + " (solid or fluid expected)");
                    if ((side == "solid") != r.solid)
                        throw std::runtime_error(where + "region " + side + " in a " + (r.solid ? "solid" : "fluid") +
                                                 " region");
                    const std::string kappaMethod = pd.get<std::string>("kappaMethod");
                    const std::string own = r.solid ? "solidThermo" : "phaseSystem";
                    if (kappaMethod != own)
                        io::refuse("coupledTemperature", where + "kappaMethod " + kappaMethod + " (" + own +
                                                             " is supported in a " + side + " region)");
                    for (const char* key : {"qr", "qrNbr"}) {
                        const std::string q = pd.getOrDefault<std::string>(key, "none");
                        if (q != "none")
                            io::refuse("coupledTemperature", where + key + " " + q + " (none is supported)");
                    }
                    if (pd.found("kappa")) pd.findEntry("kappa")->markUsed();
                    const std::string other = pd.get<std::string>("otherPhase");
                    const std::string Tnbr = pd.getOrDefault<std::string>("Tnbr", "T");
                    const Region* euler = nullptr;
                    for (const auto& q : regions_)
                        if (q->name == mp.sampleRegion) euler = q.get();
                    if (!euler) euler = &r;  // reported below
                    const Region& fr = r.solid ? *euler : r;
                    if (!fr.euler)
                        io::refuse("coupledTemperature", where + pf.type() +
                                                             " couples a solid with a two-phase Euler region "
                                                             "(chtMultiRegionTwoPhaseEulerFoam)");
                    const std::string liquidT = r.solid ? Tnbr : r.temperature().name();
                    if (liquidT.rfind("T.", 0) != 0)
                        throw std::runtime_error(where + "the liquid's temperature should be T.<phase> (" + liquidT +
                                                 ")");
                    if (!r.solid && Tnbr != "T")
                        io::refuse("coupledTemperature", where + "Tnbr " + Tnbr + " (T is supported)");
                    tpLiquid = fr.euler->phaseIndex(liquidT.substr(2));
                    tpVapour = fr.euler->phaseIndex(other);
                    if (tpLiquid < 0 || tpVapour < 0 || tpLiquid == tpVapour)
                        throw std::runtime_error(where + "Tnbr/otherPhase should name the two phases of region " +
                                                 fr.name);
                } else {
                    const std::string Tnbr = pd.getOrDefault<std::string>("Tnbr", "T");
                    if (Tnbr != "T") io::refuse("coupledTemperature", where + "Tnbr " + Tnbr + " (T is supported)");
                    // The conductivity from the region's own model: solidThermo in a
                    // solid, fluidThermo (the turbulence model's kappaEff) in a fluid.
                    const std::string own = r.solid ? "solidThermo" : "fluidThermo";
                    const std::string kappaMethod = pd.getOrDefault<std::string>("kappaMethod", own);
                    if (kappaMethod != own)
                        io::refuse("coupledTemperature", where + "kappaMethod " + kappaMethod + " in a " +
                                                             (r.solid ? "solid" : "fluid") + " region (" + own +
                                                             " is supported)");
                    const bool rad = pf.type() == fv::radCoupledTemperatureType();
                    if (rad) {
                        for (const char* key : {"qr", "qrNbr"}) {
                            const std::string q = pd.getOrDefault<std::string>(key, "none");
                            if (q != "none" && q != "qr")
                                io::refuse("coupledTemperature", where + key + " " + q + " (qr or none is supported)");
                            (key[2] == 'N' ? wantQrNbr : wantQr) = q != "none";
                        }
                        inertia = pd.getOrDefault<bool>("thermalInertia", false);
                        for (const char* key : {"alphaAni", "alpha"})
                            if (const io::Entry* e = pd.findEntry(key)) e->markUsed();
                    }
                    // OpenFOAM 14 coupledTemperature: the layers moved into
                    // `h` (wallLayersHeatTransferCoefficient), and bare
                    // thicknessLayers/kappaLayers are no longer read.
                    const bool of14 = rad && io::foundationDialect() && io::foundationBannerVersion(caseDir_) >= 14;
                    // OpenFOAM 14 qrRelaxation (with qr or qrNbr; 13 has none).
                    if (of14 && (wantQr || wantQrNbr) && pd.found("qrRelaxation")) {
                        relax14 = true;
                        qrRelax14 = static_cast<scalar>(pd.get<double>("qrRelaxation"));
                        qrPrev14.assign(static_cast<std::size_t>(p.size), 0);
                        if (pd.found("qrPrevious"))
                            qrPrev14 = io::readPatchEntry(pd, "qrPrevious", 1, static_cast<std::size_t>(p.size));
                    }
                    if (rad && io::foundationDialect() && (pd.found("qs") || pd.found("Qs"))) {
                        if (pd.found("qs") && pd.found("Qs"))
                            throw std::runtime_error(where + "either qs or Qs should be specified, not both");
                        qs13.assign(static_cast<std::size_t>(p.size), 0);
                        if (pd.found("qs")) {
                            const auto v = io::readPatchEntry(pd, "qs", 1, static_cast<std::size_t>(p.size));
                            for (std::size_t k = 0; k < qs13.size(); ++k) qs13[k] = static_cast<scalar>(v[k]);
                        } else {
                            scalar area = 0;
                            const auto& Sf = r.ctx->mesh().hostGeometry().faceAreas;
                            for (label k = 0; k < p.size; ++k) area += mag(Sf[static_cast<std::size_t>(p.start + k)]);
                            area = parallel::sum(area);
                            const scalar Qs = static_cast<scalar>(pd.get<double>("Qs"));
                            for (auto& v : qs13) v = Qs / area;
                        }
                    }
                    if (of14) {
                        hOwn14 = readFoundationContactH(pd, where);
                        if (pd.found("thicknessLayers") || pd.found("kappaLayers")) {
                            for (const char* key : {"thicknessLayers", "kappaLayers"})
                                if (const io::Entry* e = pd.findEntry(key)) e->markUsed();
                            io::notices().ignored(pd, "thicknessLayers",
                                                  "OpenFOAM 14's coupledTemperature does not read thicknessLayers and "
                                                  "kappaLayers (it reads layers from h { type "
                                                  "wallLayersHeatTransferCoefficient; ... }); the wall has no layers");
                        }
                    }
                    // Contact resistance of thin layers between the regions.
                    std::vector<double> thick, kap;
                    for (const char* key : {"thicknessLayers", "kappaLayers"}) {
                        if (of14 || !pd.found(key)) continue;
                        (key[0] == 't' ? thick : kap) = layerList(pd.lookupStream(key));
                        pd.findEntry(key)->markUsed();
                    }
                    if (thick.size() != kap.size())
                        throw std::runtime_error(where + "thicknessLayers and kappaLayers differ in length");
                    for (std::size_t k = 0; k < thick.size(); ++k) {
                        if (kap[k] <= 0) throw std::runtime_error(where + "kappaLayers must be positive");
                        resistance += thick[k] / kap[k];
                    }
                }
                if (pd.found("kappa")) pd.findEntry("kappa")->markUsed();  // only read by kappaMethod lookup
                if (!twoPhase && !multiphase) {
                    const Region* nb = nullptr;
                    for (const auto& q : regions_)
                        if (q->name == mp.sampleRegion) nb = q.get();
                    if (r.euler || (nb && nb->euler))
                        io::refuse("coupledTemperature",
                                   where + pf.type() +
                                       " next to a two-phase Euler region "
                                       "(compressible::turbulentTemperatureTwoPhaseRadCoupledMixed "
                                       "is supported there)");
                }
                // OpenFOAM 14 h { type displacementGapHeatTransferCoefficient; }
                // (per face, from the displacement; other h types: hOwn above).
                int hType = 0;
                scalar hKappa = 0;
                if (const io::Dictionary* hd = pd.findDict("h");
                    hd && io::foundationDialect() &&
                    hd->get<std::string>("type") == "displacementGapHeatTransferCoefficient") {
                    if (!r.disp)
                        throw std::runtime_error(where +
                                                 "h displacementGapHeatTransferCoefficient needs a "
                                                 "solidDisplacement region (D)");
                    hType = 2;
                    hKappa = static_cast<scalar>(hd->get<double>("kappa"));
                }
                Coupling c;
                c.patch = i;
                c.hType = hType;
                c.hKappa = hKappa;
                c.twoPhase = twoPhase;
                c.multiphase = multiphase;
                c.phase = euler13 ? tph : -1;
                c.liquid = tpLiquid;
                c.vapour = tpVapour;
                c.wantQr = wantQr;
                c.wantQrNbr = wantQrNbr;
                c.thermalInertia = inertia;
                c.hOwn = hOwn14;
                if (relax14) {
                    c.writeQrPrevious = wantQr;
                    c.qrRelax = qrRelax14;
                    c.qrPrevious.assign(std::vector<scalar>(qrPrev14.begin(), qrPrev14.end()));
                }
                if (!qs13.empty()) {
                    c.qs.assign(qs13);
                    c.qsFirst = io::foundationBannerVersion(caseDir_) < 14;
                }
                if (hOwn14 > 0 && inertia) io::refuse("coupledTemperature", where + "h with thermalInertia");
                if (inertia) c.Told.resize(p.size);
                // v2412: the wall coupled implicitly (one energy system).
                c.implicit = pd.getOrDefault<bool>("useImplicit", false);
                if (c.implicit) {
                    if (twoPhase || inertia || pf.type() == fv::humidityCoupledTemperatureType() || r.euler ||
                        r.film13 || r.betav)
                        io::refuse("coupledTemperature", where + "useImplicit true with " +
                                                             (twoPhase  ? std::string("two-phase Euler regions")
                                                              : inertia ? std::string("thermalInertia")
                                                              : r.betav ? std::string("betavSolid")
                                                                        : std::string(pf.type()) + " in this region"));
                    if (wantQr || wantQrNbr) io::refuse("coupledTemperature", where + "useImplicit true with qr/qrNbr");
                    if (!qs13.empty()) io::refuse("coupledTemperature", where + "useImplicit true with qs/Qs");
                    if (r.solid && r.thermo->settings().anisotropic)
                        io::refuse("coupledTemperature", where + "useImplicit true with an anisotropic solid");
                }
                // turbulentTemperatureRadCoupledMixed from v2206: the layers'
                // conductance 1/(sum + SMALL), in series with the neighbour's
                // (v1912 to v2106: in place of it; v2112: in each side's own
                // kappa, as the baffle condition below).
                c.layersInSeries = io::esiSince(2206);
                c.layerR = static_cast<scalar>(resistance);
                const bool baffleType = pf.type() == "compressible::turbulentTemperatureCoupledBaffleMixed";
                // turbulentTemperatureCoupledBaffleMixed from v2112 (and the
                // radiative one in v2112 only): each side's layers lower its
                // own kappa*deltaCoeffs.
                if (io::esiSince(2112) && (baffleType || !io::esiSince(2206))) {
                    // Linked to the neighbour side's layers once every region
                    // is set up (linkBaffleLayers).
                    c.baffleLayers = true;
                    c.layersInSeries = false;
                    resistance = 0;
                }
                if (resistance > 0)
                    c.contactRes = static_cast<scalar>(c.layersInSeries ? 1 / (resistance + 1e-15) : 1 / resistance);
                if (resistance > 0 && c.layersInSeries && inertia)
                    io::refuse("coupledTemperature",
                               where + "thicknessLayers with thermalInertia (OpenFOAM v2412 form)");
                if (c.implicit && (resistance > 0 || (c.baffleLayers && c.layerR > 0)))
                    io::refuse("coupledTemperature", where + "useImplicit true with thicknessLayers/kappaLayers");
                for (std::size_t k = 0; k < regions_.size(); ++k)
                    if (regions_[k]->name == mp.sampleRegion) c.nbrRegion = static_cast<int>(k);
                if (c.nbrRegion < 0)
                    throw std::runtime_error("region " + r.name + ", patch " + p.name + ": sampleRegion " +
                                             mp.sampleRegion + " is not a region of constant/regionProperties");
                Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
                const auto& sp = s.ctx->patches();
                for (std::size_t k = 0; k < sp.size(); ++k)
                    if (sp[k].name == mp.samplePatch) c.nbrPatch = static_cast<label>(k);
                if (c.nbrPatch < 0)
                    throw std::runtime_error("region " + r.name + ", patch " + p.name + ": samplePatch " +
                                             mp.samplePatch + " not found in region " + s.name);
                // The nearest face centre of the sample patch (offsets are not
                // supported: the patches of split regions coincide).
                if (mp.offsetMode == "nonuniform" || mag(mp.offset) > 0 || mp.distance != 0)
                    io::refuse("mappedOffset", "region " + r.name + ", patch " + p.name +
                                                   ": offsets between regions are not supported yet");
                const Patch& q = sp[static_cast<std::size_t>(c.nbrPatch)];
                // (film surface patches sample at their film wall faces: OpenFOAM
                // 13 maps an extruded region's top through its bottom)
                const std::vector<Vec3> Cme = mappingCentres(r, i);
                const std::vector<Vec3> Cnbr = mappingCentres(s, c.nbrPatch);
                // Decomposed runs: the sample patch faces of every processor,
                // in rank order (the patch may be split differently from this
                // one).
                c.gathered = parallel::active();
                if (mp.sampleMode == "nearestPatchFaceAMI") {
                    setUpAmiCoupling(r, s, c, mp, where);
                    if (pf.type() == fv::humidityCoupledTemperatureType())
                        io::refuse("coupledTemperature",
                                   where + "humidityTemperatureCoupledMixed on an AMI-mapped wall");
                    r.couplings.push_back(std::move(c));
                    continue;
                }
                std::vector<Vec3> candidates(Cnbr.begin(), Cnbr.end());
                std::vector<int> counts;
                if (c.gathered) candidates = parallel::allGathervOf(candidates, &counts);
                std::vector<label> map(static_cast<std::size_t>(p.size));
                // OpenFOAM 13 couples between regions: the stitched faces of
                // both patches correspond one to one.
                const bool nonConformal = p.type == "nonConformalMappedWall";
                if (nonConformal && (q.type != p.type || (!c.gathered && q.size != p.size)))
                    io::refuse("multiRegionCoupled", where + "the non-conformal couple with " + q.name +
                                                         " of region " + s.name + ": face counts differ");
                if (nonConformal && c.gathered) {
                    if (c.implicit)
                        io::refuse("coupledTemperature",
                                   where + "useImplicit true on a non-conformal couple in a decomposed run");
                    c.nonConformalGathered = true;
                    c.nbrCounts = counts;
                    nonConformalGatheredMap(r, c, map);
                }
                for (label k = 0; k < p.size && nonConformal && !c.gathered; ++k)
                    map[static_cast<std::size_t>(k)] = q.start + k;
                for (label k = 0; k < p.size && !nonConformal; ++k) {
                    const Vec3 x = Cme[static_cast<std::size_t>(k)];
                    scalar best = std::numeric_limits<scalar>::max();
                    label arg = -1;
                    for (std::size_t j = 0; j < candidates.size(); ++j) {
                        const scalar d = magSqr(candidates[j] - x);
                        if (d < best) {
                            best = d;
                            arg = static_cast<label>(j);
                        }
                    }
                    if (arg < 0)
                        throw std::runtime_error("region " + r.name + ", patch " + p.name + ": sample patch " + q.name +
                                                 " of region " + s.name + " has no faces");
                    map[static_cast<std::size_t>(k)] = c.gathered ? arg : q.start + arg;
                }
                c.intersection = mp.sampleMode == "intersection";
                if (c.intersection && (c.gathered || nonConformal))
                    io::refuse("mappedSampleMode",
                               where + "method intersection" +
                                   (c.gathered ? " in a decomposed run" : " on a non-conformal couple"));
                if (c.gathered && c.implicit) {
                    // v2412 (lduPrimitiveMeshAssembly) assembles one energy
                    // matrix per processor: both sides of every implicitly
                    // coupled face must be on the same processor (the tutorials
                    // decompose before splitMeshRegions, preserving the zones).
                    label first = 0;
                    for (int k = 0; k < parallel::myRank(); ++k) first += counts[static_cast<std::size_t>(k)];
                    bool local = true;
                    for (label& m : map) {
                        if (m < first || m >= first + q.size) {
                            local = false;
                            break;
                        }
                        m = q.start + (m - first);
                    }
                    if (parallel::any(!local))
                        io::refuse("coupledTemperature",
                                   where +
                                       "useImplicit true where the two sides of a coupled face are on different "
                                       "processors (decompose so that each implicit wall stays on one processor, "
                                       "as OpenFOAM v2412 requires)");
                    c.gathered = false;
                }
                if (c.gathered) {
                    c.nbrFaceHost = std::move(map);
                    c.nbrT.resize(p.size);
                    c.nbrKDelta.resize(p.size);
                } else {
                    c.nbrFace.assign(map);
                }
                if (c.intersection) {
                    c.nbrT.resize(p.size);
                    c.nbrKDelta.resize(p.size);
                }
                if (pf.type() == fv::humidityCoupledTemperatureType()) {
                    c.humidity = parseHumidityWall(r, i, pd, where);
                }
                r.couplings.push_back(std::move(c));
                if (r.couplings.back().intersection) intersectCoupling(r, r.couplings.back());
            }
        }
        if (euler13) r.thermo = &r.euler->phaseThermo(r.coupledPhase);
    }
    // v2412 turbulentTemperatureCoupledBaffleMixed: the neighbour side's
    // own layers.
    for (auto& rp : regions_)
        for (Coupling& c : rp->couplings) {
            if (!c.baffleLayers || c.nbrRegion < 0) continue;
            for (const Coupling& o : regions_[static_cast<std::size_t>(c.nbrRegion)]->couplings)
                if (o.patch == c.nbrPatch) c.nbrLayerR = o.layerR;
        }
    // OpenFOAM 14 coupledTemperature: the neighbour side's h.
    for (auto& rp : regions_)
        for (Coupling& c : rp->couplings) {
            if (c.nbrRegion < 0) continue;
            for (const Coupling& o : regions_[static_cast<std::size_t>(c.nbrRegion)]->couplings)
                if (o.patch == c.nbrPatch && o.hOwn > 0) {
                    if (c.ami || c.thermalInertia)
                        io::refuse("coupledTemperature", "region " + rp->name + ", patch " +
                                                             rp->ctx->patches()[c.patch].name +
                                                             ": a neighbour with h and AMI or thermalInertia");
                    c.hNbr = o.hOwn;
                }
        }
    for (auto& rp : regions_) {
        Region* r = rp.get();
        std::string specie;
        for (const Coupling& c : r->couplings)
            if (c.humidity && c.humidity->fluid) {
                if (!specie.empty() && specie != c.humidity->specie)
                    io::refuse("coupledTemperature",
                               "region " + r->name + ": humidityTemperatureCoupledMixed walls with different species");
                specie = c.humidity->specie;
            }
        if (specie.empty()) continue;
        r->film = std::make_unique<fv::volScalarField>(*r->ctx, specie + "Thickness", scalar(0), "calculated");
        r->fluid->setExtraWriteData([r](std::vector<io::FieldData>& data) {
            std::vector<scalar> b(static_cast<std::size_t>(r->ctx->nBoundaryFaces()), scalar(0));
            bool any = false;
            for (const Coupling& c : r->couplings) {
                if (!c.humidity || !c.humidity->fluid || c.humidity->toldIndex < 0) continue;
                any = true;
                const label b0 = r->ctx->patches()[static_cast<std::size_t>(c.patch)].start - r->ctx->nInternalFaces();
                for (std::size_t k = 0; k < c.humidity->thickness.size(); ++k)
                    b[static_cast<std::size_t>(b0) + k] = static_cast<scalar>(c.humidity->thickness[k]);
            }
            if (!any) return;  // made at the first update, as OpenFOAM
            r->film->boundary().assign(b);
            io::DimensionSet dims;
            dims.exponents[1] = 1;
            data.push_back(toFieldData(*r->film, dims, "calculated"));
        });
    }
    // OpenFOAM evaluates the coupled conditions once the fields exist; in
    // fluid regions they are updated whenever the energy equation is
    // assembled.
    for (auto& rp : regions_) {
        if (rp->fluid) continue;
        const fv::volScalarField& T = rp->temperature();
        for (label i = 0; i < T.nPatches(); ++i)
            if (ThermalBaffles1D::isBaffleType(T.patchField(i).type()))
                io::refuse("thermalBaffle1D", "region " + rp->name + ", patch " + rp->ctx->patches()[i].name +
                                                  ": thermalBaffle1D in a solid region is not supported");
    }
    // The radiative heat fluxes of turbulentTemperatureRadCoupledMixed:
    // the qr of the fluid regions' radiation models.
    auto radiationQr = [](const Region& r, const std::string& what) -> const fv::volScalarField* {
        const Radiation* rad = r.fluid ? r.fluid->radiationModel() : nullptr;
        if (!rad)
            throw std::runtime_error(what + ": qr needs a radiation model in region " + r.name + " (constant/" +
                                     r.name + "/radiationProperties)");
        return &rad->qr();
    };
    for (auto& rp : regions_) {
        for (Coupling& c : rp->couplings) {
            const std::string what = "region " + rp->name + ", patch " + rp->ctx->patches()[c.patch].name;
            if (c.wantQr) c.qr = radiationQr(*rp, what);
            if (c.wantQrNbr) c.qrNbr = radiationQr(*regions_[static_cast<std::size_t>(c.nbrRegion)], what + " (qrNbr)");
            if (c.gathered && c.qrNbr) c.nbrQr.resize(static_cast<label>(c.nbrFaceHost.size()));
        }
        for (cht_detail::ExternalWall& w : rp->externalWalls)
            if (w.wantQr) w.qr = radiationQr(*rp, "region " + rp->name + ", patch " + rp->ctx->patches()[w.patch].name);
    }
    for (auto& rp : regions_) {
        rp->kappaB.resize(rp->ctx->nBoundaryFaces());
        Region* r = rp.get();
        // Conditions coupled to another world read the solid's kappa.
        if (!r->fluid && !r->film13 && !r->ctx->registry().boundaryKappaEff())
            r->ctx->registry().setBoundaryKappaEff([this, r] {
                updateBoundaryKappa(*r);
                return r->kappaB.clone();
            });
        if (r->fluid) r->fluid->setBeforeEnergy([this, r] { updateCoupledTemperature(*r); });
        if (r->vof) r->vof->setBeforeEnergy([this, r] { updateCoupledTemperature(*r); });
        if (r->film13) {
            r->film13->setBeforeEnergy([this, r] { updateCoupledTemperature(*r); });
            r->film13->setAfterThermo([this, r] { refreshFilmKappa(*r); });
            refreshFilmKappa(*r);
        }
        if (r->euler)
            r->euler->setBeforeEnergyBoundaries([this, r](int ph) {
                if (ph == r->coupledPhase) updateCoupledTemperature(*r);
                // OpenFOAM 13: each phase's multiphaseCoupledTemperature walls.
                for (Coupling& c : r->couplings)
                    if (c.multiphase && c.phase == ph && ph != r->coupledPhase) updateMultiphaseCoupling(*r, c);
            });
    }
    // (externalWallHeatFluxTemperature is first updated when the energy
    // equation is assembled: until then its wall keeps the file's value,
    // which the first update relaxes towards.)
    for (auto& rp : regions_) {
        // chtMultiRegionTwoPhaseEulerFoam: the Euler region's coupled
        // temperatures keep the file values until the first energy
        // corrector (the first wall-boiling update sees them). Rebuilt
        // after an OpenFOAM 13 mesh swap: the mapped values stay until the
        // conditions are next updated.
        if (rp->euler || carried) continue;
        // OpenFOAM 13 likewise: the coupled walls keep the file's values
        // until their first update (start-time function objects see them).
        if (io::foundationDialect()) continue;
        startingUp_ = true;
        updateCoupledTemperature(*rp, false);
        startingUp_ = false;
        rp->temperature().correctBoundaryConditions();
    }
    setUpImplicitEnergy();
    setUpFilmSurfaces();
    createFunctionObjects();
    // A restart's old levels (<field>_0, phi_0) of every fluid region, as
    // OpenFOAM reads them with its fields: backward's old-old level on the
    // first step. (Regions running function objects have read them.)
    for (auto& rp : regions_) {
        if (rp->euler) continue;
        if (BuoyantSolver* f = rp->pimple ? static_cast<BuoyantSolver*>(rp->pimple.get()) : rp->simple.get())
            f->readRestartOldTimes();
    }
    log_ << "\nStarting time loop\n\n";
}

// The time and log of a case without fluid regions (v2412 jouleHeatingSolid)
// for function objects of its solid regions: the time database only, on
// the first solid region's mesh; the solids' fields through regionHost().
class ChtMultiRegionSolver::SolidsHost final : public functionObjects::Host {
public:
    SolidsHost(ChtMultiRegionSolver& s, Region& first, std::string startName, double startValue)
        : s_(s), r_(first), startName_(std::move(startName)), startValue_(startValue) {}
    const io::Case& caseRef() const override { return *s_.case_; }
    const fv::FvContext& context() const override { return *r_.ctx; }
    const PolyMesh& polyMesh() const override { return r_.cs->polyMesh(); }
    const fv::FvSchemes& schemes() const override { return *r_.schemes; }
    std::ostream& log() override { return s_.log_; }
    std::string num(double x) const override { return s_.num(x); }
    double time() const override { return s_.time_->value(); }
    const std::string& timeName() const override { return s_.time_->timeName(); }
    long long timeIndex() const override { return s_.time_->timeIndex(); }
    const std::string& startTimeName() const override { return startName_; }
    double startTime() const override { return startValue_; }
    bool writeTime() const override { return s_.time_->writeTime(); }
    double deltaT() const override { return s_.time_->deltaT(); }
    double deltaT0() const override { return s_.time_->deltaT0(); }
    bool transient() const override { return s_.transient_; }
    double endTime() const override { return s_.time_->endTime(); }
    bool hasU() const override { return false; }
    const fv::volVectorField& U() const override { throw unavailable("U"); }
    const fv::volScalarField& p() const override { throw unavailable("p"); }
    const fv::surfaceScalarField& phi() const override { throw unavailable("phi"); }
    const models::IncompressibleMomentumTransport& turbulence() const override { throw unavailable("turbulence"); }
    scalar nu() const override { throw unavailable("nu"); }
    const fv::volScalarField* findScalarField(const std::string& name) const override {
        if (const auto it = functionObjectScalars.find(name); it != functionObjectScalars.end()) return it->second;
        return nullptr;
    }
    linalg::LinearSolver& linearSolver(const std::string& name) override { throw unavailable("solver " + name); }
    void logSolve(const std::vector<linalg::SolverPerformance>& /*perf*/) override {}
    const std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>& solverPerformance()
        const override {
        return perf_;
    }
    functionObjects::Host* regionHost(const std::string& region) override { return s_.solidRegionHost(*this, region); }

private:
    std::runtime_error unavailable(const std::string& what) const {
        return std::runtime_error("function objects of a case without fluid regions: " + what +
                                  " is not available");
    }
    ChtMultiRegionSolver& s_;
    Region& r_;
    std::string startName_;
    double startValue_;
    std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>> perf_;
};

// The view of solid region `region` for function objects (null if it is
// not a solid region): its mesh, schemes, T, p, rho and the fields of its
// jouleHeatingSource options, with the primary's time and log.
functionObjects::Host* ChtMultiRegionSolver::solidRegionHost(functionObjects::Host& primary,
                                                             const std::string& region) {
    for (auto& o : regions_) {
        if (o->name != region || !o->solid || !o->cs) continue;
        auto& h = solidFunctionHosts_[region];
        if (!h) {
            functionObjects::RegionHost::Region rr;
            rr.name = region;
            rr.mesh = &o->cs->polyMesh();
            rr.context = o->ctx;
            rr.schemes = o->schemes.get();
            rr.cs = o->cs.get();
            Region* sr = o.get();
            rr.scalar = [sr](const std::string& n) -> const fv::volScalarField* {
                if (sr->thermo && n == sr->thermo->T().name()) return &sr->thermo->T();
                // OpenFOAM 13 solids' energy e (VelaCFD's h).
                if (sr->thermo && io::foundationDialect() && n == "e") return &sr->thermo->he();
                if (sr->p && n == sr->p->name()) return sr->p;
                if (sr->rho && n == sr->rho->name()) return sr->rho.get();
                if (sr->startT && n == sr->startT->name()) return sr->startT.get();
                if (sr->options)
                    for (const auto& opt : sr->options->options())
                        if (const auto* j = dynamic_cast<const JouleHeatingSource*>(opt.get()))
                            if (const fv::volScalarField* f = j->field(n)) return f;
                return nullptr;
            };
            rr.performance = [sr]() { return &sr->performance; };
            h = std::make_unique<functionObjects::RegionHost>(primary, std::move(rr));
        }
        return h.get();
    }
    return nullptr;
}

IncompressibleSolver* ChtMultiRegionSolver::Region::functionSolver() const {
    if (fluid) return fluid;
    if (vof) return vof.get();
    if (euler && euler->of13()) return euler.get();
    return nullptr;
}

// controlDict functions: externalCoupled runs; function objects with
// `region <name>` run in that region (fluid and OpenFOAM 13 multiphaseEuler
// regions: by the region's solver; solid regions: probes, sets, volFieldValue,
// fieldMinMax and fieldExtents of the solid's fields, run by the first such
// region's solver). Other function objects (the default region, v1912
// two-phase Euler and film regions, other types in solids) are not run
// (reported as ignored).
void ChtMultiRegionSolver::createFunctionObjects() {
    const io::Dictionary* fos = case_->control().dict.findDict("functions");
    if (!fos) return;
    Region* firstFluid = nullptr;
    // (A compressibleVoF region hosts them too when there is no fluid.)
    for (auto& r : regions_)
        if (r->fluid && !firstFluid) firstFluid = r.get();
    for (auto& r : regions_)
        if (r->functionSolver() && !firstFluid) firstFluid = r.get();
    std::map<std::string, io::Dictionary> regionFunctions;
    const auto addTo = [&](const std::string& region, const std::string& name, std::unique_ptr<io::Dictionary> d) {
        auto [it, inserted] = regionFunctions.try_emplace(region, "controlDict");
        if (inserted)
            it->second.add(
                std::make_unique<io::Entry>("functions", false, std::make_unique<io::Dictionary>("functions")),
                io::Dictionary::MergeMode::Overwrite);
        it->second.findDict("functions")
            ->add(std::make_unique<io::Entry>(name, false, std::move(d)), io::Dictionary::MergeMode::Overwrite);
    };
    std::set<std::string> regionEntries;
    for (const io::Entry* e : fos->entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        const std::string type = d.getOrDefault<std::string>("type", "");
        if (type == "vtkWrite" && d.found("regions")) {
            if (d.found("enabled") && !d.get<bool>("enabled")) continue;
            // OpenFOAM v2412 vtkWrite of several regions (names or regular
            // expressions): one vtkWrite per region, in sorted order, each
            // writing postProcessing/<name>/<region> and together the
            // <case>-regions files. Fluid regions run theirs; solids run on
            // the first fluid region's solver with the solid's mesh and
            // fields.
            std::vector<std::string> names;
            for (auto& r : regions_) names.push_back(r->name);
            std::sort(names.begin(), names.end());
            const std::vector<std::string> sel = d.get<std::vector<std::string>>("regions");
            for (const std::string& rn : names) {
                bool hit = false;
                for (const std::string& pat : sel) hit = hit || rn == pat || std::regex_match(rn, io::foamRegex(pat));
                if (!hit) continue;
                Region* rp = nullptr;
                for (auto& r : regions_)
                    if (r->name == rn) rp = r.get();
                auto copy = std::make_unique<io::Dictionary>(d);
                copy->remove("regions");
                copy->set("vtkWriteRegion", io::tokenize(rn));
                copy->set("vtkWriteGroup", io::tokenize(e->keyword()));
                if (rp->functionSolver()) {
                    addTo(rn, e->keyword(), std::move(copy));
                } else if (rp->solid && rp->cs && firstFluid) {
                    copy->set("region", io::tokenize(rn));
                    addTo(firstFluid->name, e->keyword() + ":" + rn, std::move(copy));
                } else {
                    io::refuse("functionObjects", "functions/" + e->keyword() + ": vtkWrite of region " + rn +
                                                      " (a two-phase Euler or film region)");
                }
            }
            regionEntries.insert(e->keyword());
            continue;
        }
        if (!d.found("region") || type == "externalCoupled" || type == "syncObjects") continue;
        const std::string region = d.get<std::string>("region");
        if (region == "region0") continue;
        Region* rp = nullptr;
        for (auto& r : regions_)
            if (r->name == region) rp = r.get();
        if (!rp)
            io::refuse("functionObjectRegion",
                       "functions/" + e->keyword() + ": region " + region + " is not a region of this case");
        if (rp->functionSolver()) {
            auto copy = std::make_unique<io::Dictionary>(d);
            copy->remove("region");
            addTo(region, e->keyword(), std::move(copy));
        } else if (rp->solid && rp->cs && functionObjects::RegionHost::supports(type)) {
            // Run by the first fluid region's solver, on the solid's mesh
            // and fields (regionHostHook below); without fluid regions, by
            // the solids' own host (SolidsHost).
            addTo(firstFluid ? firstFluid->name : std::string(), e->keyword(), std::make_unique<io::Dictionary>(d));
        } else {
            // Not run (two-phase Euler and film regions, other types in
            // solid regions): reported as ignored below.
            continue;
        }
        regionEntries.insert(e->keyword());
    }
    for (auto& r : regions_) {
        if (!r->functionSolver()) continue;
        r->functionSolver()->regionHostHook = [this](functionObjects::Host& primary,
                                                     const std::string& region) -> functionObjects::Host* {
            return solidRegionHost(primary, region);
        };
    }
    for (auto& [region, dict] : regionFunctions) {
        if (region.empty()) {
            Region* firstSolid = nullptr;
            for (auto& r : regions_)
                if (r->solid && r->cs && !firstSolid) firstSolid = r.get();
            solidsHost_ = std::make_unique<SolidsHost>(*this, *firstSolid, time_->timeName(), time_->value());
            solidFunctions_ = std::make_unique<functionObjects::FunctionObjectList>(*solidsHost_, dict);
            continue;
        }
        for (auto& r : regions_)
            if (r->name == region) r->functionSolver()->startFunctionObjects(dict);
    }
    for (const io::Entry* e : fos->entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        const std::string type = d.getOrDefault<std::string>("type", "");
        if (d.found("enabled") && !d.get<bool>("enabled")) continue;
        if (regionEntries.count(e->keyword())) {
            e->markUsed();
            for (const io::Entry* k : d.entries()) k->markUsed();
            continue;
        }
        if (type == "syncObjects") {
            // v2412 syncObjects: the multi-world database exchange after
            // every time step (as the other solvers' function objects).
            const std::string root = d.getOrDefault<std::string>("root", "");
            if (!root.empty())
                io::refuse("functionObjects",
                           "functions/" + e->keyword() + ": syncObjects root " + root + " (the time database only)");
            e->markUsed();
            for (const io::Entry* k : d.entries()) k->markUsed();
            syncObjects_ = true;
            continue;
        }
        e->markUsed();  // run below, or reported as ignored
        if (type != "externalCoupled") {
            io::notices().ignored(
                *fos, e->keyword(),
                "function object " + e->keyword() + " (" + type +
                    "): multi-region cases run externalCoupled, function objects of a "
                    "fluid region, and probes, sets, volFieldValue, surfaceFieldValue, fieldMinMax, fieldExtents and "
                    "wallHeatFlux of a solid region");
            continue;
        }
        if (external_)
            io::refuse("externalCoupled", "more than one externalCoupled function object (" + e->keyword() + ")");
        std::vector<ExternalCoupled::RegionAccess> access;
        for (auto& rp : regions_) {
            ExternalCoupled::RegionAccess a;
            a.name = rp->name;
            a.ctx = rp->ctx;
            // Decomposed: each processor's own region mesh.
            a.polyMeshDir =
                (parallel::nRanks() > 1 ? caseDir_ + "/processor" + std::to_string(parallel::myRank()) : caseDir_) +
                "/constant/" + rp->name + "/polyMesh";
            a.owner = rp.get();
            a.field = [](void* owner, const std::string& n) -> fv::volScalarField* {
                Region& r = *static_cast<Region*>(owner);
                if (n == r.temperature().name()) return &r.temperature();
                return const_cast<fv::volScalarField*>(r.ctx->registry().scalarField(n));
            };
            access.push_back(std::move(a));
        }
        external_ = std::make_unique<ExternalCoupled>(*case_, e->keyword(), d, access, log_,
                                                      std::max(1, case_->control().writePrecision));
    }
}

ChtMultiRegionSolver::~ChtMultiRegionSolver() { fv::setRegionCouplingActive(false); }

const fv::volScalarField& ChtMultiRegionSolver::T(int i) const {
    return regions_[static_cast<std::size_t>(i)]->temperature();
}

std::string ChtMultiRegionSolver::num(double x) const {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", std::max(1, case_->control().writePrecision), x);
    return buf;
}

int ChtMultiRegionSolver::postProcess(const std::vector<std::string>&) {
    io::refuse("postProcess", "-postProcess with multi-region cases is not supported yet");
}

// ============================================================== algorithm

void ChtMultiRegionSolver::updateBoundaryKappa(Region& r) {
    // OpenFOAM 13 film: kappa is the thermo's stored field, set when the
    // thermo is corrected (refreshFilmKappa), not at the current wall T.
    if (r.film13) return;
    if (r.vof) {
        r.vof->kappaEffBoundary(r.kappaB);
        return;
    }
    const fv::volScalarField* at = r.fluid ? r.fluid->alphat() : nullptr;
    if (r.fluid && r.fluid->keepsThermoCp()) {
        // OpenFOAM 13: kappaEff = kappa + Cp alphat of the thermo's stored
        // fields (set at the last thermo correct, not at the current wall T).
        storedKappaKernel(r.ctx->nBoundaryFaces(), r.thermo->alpha().boundary().data(),
                          r.fluid->thermoCpBoundary().data(), at ? at->boundary().data() : nullptr, r.kappaB.data());
        return;
    }
    if (r.aniso13) {
        normalKappaKernel(r.ctx->view(), r.thermo->settings().kappaTensor, r.kappaB.data());
        return;
    }
    boundaryKappaKernel(r.ctx->nBoundaryFaces(), r.thermo->mixtureView(), r.p->boundary().data(),
                        r.temperature().boundary().data(), at ? at->boundary().data() : nullptr, r.kappaB.data());
}

const scalar* ChtMultiRegionSolver::anisotropicQCorr(Region& r) {
    if (!r.aniso13) return nullptr;
    bool any = false;
    for (char u : r.unaligned) any = any || u;
    if (!any) return nullptr;
    const fv::volScalarField& T = r.temperature();
    const fv::volVectorField g = fv::fvc::grad(T, r.schemes->grad("grad(T)"));
    zeroedBoundaryArray(r.qCorrB, r.ctx->nBoundaryFaces());
    for (label i = 0; i < T.nPatches(); ++i) {
        if (!r.unaligned[static_cast<std::size_t>(i)]) continue;
        const fv::PatchField<scalar>& pf = T.patchField(i);
        if (pf.size() == 0) continue;
        anisotropicQCorrKernel(pf.size(), pf.start(), pf.boundaryStart(), r.ctx->mesh().view(),
                               r.thermo->settings().kappaTensor, g.boundary().data(), r.qCorrB.data());
    }
    return r.qCorrB.data();
}

struct ChtMultiRegionSolver::FilmSurfaceLink {
    Region* film = nullptr;
    Region* fluid = nullptr;
    label filmPatch = -1, fluidPatch = -1;
    Array<label> toFluid;  // per film surface face: the fluid face
    Array<label> toFilm;   // per fluid patch face: the film surface face
    scalar Cs = 0;
    // OpenFOAM 13 filmCloudTransfer: the fluid region's cloud puts its
    // parcels on this film (host copies of the face maps).
    bool cloud = false;
    // Decomposed runs where a film surface face and its fluid face can be
    // on different processors: the maps index the patch faces of every
    // processor (in rank order), and values go through allGathervOf.
    bool global = false;
    std::vector<label> fluidOf;  // per film surface face: the fluid patch face
    std::vector<label> filmOf;   // per fluid patch face: the film surface face
    // fromFluid: per fluid patch face values -> per film surface face;
    // fromFilm the other way. Collective in global mode.
    template <class T>
    std::vector<T> pull(const std::vector<T>& src, const std::vector<label>& of) const {
        std::vector<T> all;
        if (global) all = parallel::allGathervOf(src);
        const std::vector<T>& a = global ? all : src;
        std::vector<T> out(of.size());
        for (std::size_t k = 0; k < of.size(); ++k) out[k] = a[static_cast<std::size_t>(of[k])];
        return out;
    }
    template <class T>
    std::vector<T> fromFluid(const std::vector<T>& v) const {
        return pull(v, fluidOf);
    }
    template <class T>
    std::vector<T> fromFilm(const std::vector<T>& v) const {
        return pull(v, filmOf);
    }
    // Global mode: the other region's values on this region's faces,
    // refreshed by refreshFilmLinkCaches at fixed points of the time step
    // (a condition's update may run on some processors only, so it must not
    // exchange values itself).
    Array<Vec3> mUc, mUb;
    Array<scalar> mRho, mMu, mRhoT, mDc, mP;
    // VoFFilmTransfer (the fluid is a compressibleVoF region) with the
    // film's filmVoFTransfer.
    bool vofTransfer = false;
};

// The fluid side of a film surface: a fluid region's or a compressibleVoF
// region's velocity, density and laminar dynamic viscosity (the mixture's
// in a VoF region, where nuEff = mu/rho of the mixture).
fv::volVectorField& ChtMultiRegionSolver::filmNbrU(Region& b) {
    return b.vof ? b.vof->velocityField() : b.fluid->velocityField();
}
const scalar* ChtMultiRegionSolver::filmNbrRhoB(Region& b) {
    return b.vof ? b.vof->rho().boundary().data() : b.fluid->rho().boundary().data();
}
const scalar* ChtMultiRegionSolver::filmNbrMuB(Region& b) {
    return b.vof ? b.vof->mixtureMu()->boundary().data() : b.thermo->mu().boundary().data();
}
const scalar* ChtMultiRegionSolver::filmNbrRhoThermoB(Region& b) {
    return b.vof ? b.vof->rho().boundary().data() : wallDensity(b);
}

namespace {
// Nearest-centre map from the faces of one patch to another's (face indices
// of the other region, from toStart).
std::vector<label> nearestFaces(const std::vector<Vec3>& from, const std::vector<Vec3>& to, label toStart) {
    std::vector<label> out(from.size(), -1);
    for (std::size_t k = 0; k < from.size(); ++k) {
        scalar best = std::numeric_limits<scalar>::max();
        for (std::size_t j = 0; j < to.size(); ++j) {
            const scalar d = magSqr(to[j] - from[k]);
            if (d < best) {
                best = d;
                out[k] = toStart + static_cast<label>(j);
            }
        }
    }
    return out;
}

// Decomposed runs: true if every face of either patch has its nearest face
// of the other on its own processor (no processor holds a nearer one), so
// that the local nearest-face maps are the global ones.
bool facesOnSameProcessors(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
    auto flat = [](const std::vector<Vec3>& v) {
        std::vector<scalar> f;
        for (const Vec3& x : v) f.insert(f.end(), {x.x, x.y, x.z});
        return f;
    };
    auto unflat = [](const std::vector<scalar>& f) {
        std::vector<Vec3> v;
        for (std::size_t i = 0; i + 2 < f.size(); i += 3) v.push_back(Vec3{f[i], f[i + 1], f[i + 2]});
        return v;
    };
    const std::vector<Vec3> ga = unflat(parallel::allGathervOf(flat(a)));
    const std::vector<Vec3> gb = unflat(parallel::allGathervOf(flat(b)));
    auto local = [](const std::vector<Vec3>& from, const std::vector<Vec3>& to, const std::vector<Vec3>& all) {
        for (const Vec3& x : from) {
            scalar dl = std::numeric_limits<scalar>::max(), dg = dl;
            for (const Vec3& y : to) dl = std::min(dl, magSqr(y - x));
            for (const Vec3& y : all) dg = std::min(dg, magSqr(y - x));
            if (dg < dl) return false;
        }
        return true;
    };
    return !parallel::any(!(local(a, b, gb) && local(b, a, ga)));
}
}  // namespace

void ChtMultiRegionSolver::setUpFilmSurfaces() {
    for (auto& rp : regions_) {
        Region& r = *rp;
        if (!r.film13) continue;
        const auto& patches = r.ctx->patches();
        for (std::size_t i = 0; i < patches.size(); ++i) {
            const Patch& p = patches[i];
            if (p.type != "mappedFilmSurface") continue;
            const std::string where = "region " + r.name + ", patch " + p.name;
            Region* s = nullptr;
            for (auto& q : regions_)
                if (q->name == p.mapping.sampleRegion) s = q.get();
            if (!s || !((s->fluid && s->pimple) || s->vof))
                io::refuse("film", where + ": mappedFilmSurface next to region " + p.mapping.sampleRegion +
                                       " (a transient fluid or compressibleVoF region is supported)");
            auto link = std::make_shared<FilmSurfaceLink>();
            link->film = &r;
            link->fluid = s;
            link->filmPatch = static_cast<label>(i);
            const auto& sp = s->ctx->patches();
            for (std::size_t k = 0; k < sp.size(); ++k)
                if (sp[k].name == p.mapping.samplePatch) link->fluidPatch = static_cast<label>(k);
            if (link->fluidPatch < 0)
                throw std::runtime_error(where + ": samplePatch " + p.mapping.samplePatch + " not found in region " +
                                         s->name);
            const Patch& q = sp[static_cast<std::size_t>(link->fluidPatch)];
            const std::vector<Vec3> cf = mappingCentres(r, link->filmPatch);
            const std::vector<Vec3> cq = mappingCentres(*s, link->fluidPatch);
            link->global = parallel::active() && !facesOnSameProcessors(cf, cq);
            if (link->global) {
                link->fluidOf = nearestFaces(cf, parallel::allGathervOf(cq), 0);
                link->filmOf = nearestFaces(cq, parallel::allGathervOf(cf), 0);
            } else {
                link->fluidOf = nearestFaces(cf, cq, 0);
                link->filmOf = nearestFaces(cq, cf, 0);
                std::vector<label> a(link->fluidOf), b(link->filmOf);
                for (label& x : a) x += q.start;
                for (label& x : b) x += p.start;
                link->toFluid.assign(a);
                link->toFilm.assign(b);
            }
            FilmSurfaceLink* L = link.get();
            // The film's surface velocity.
            fv::volVectorField& Uf = r.film13->velocityField();
            auto* hookU = dynamic_cast<fv::RegionHookPatchField<Vec3>*>(&Uf.patchField(link->filmPatch));
            if (Uf.patchField(link->filmPatch).type() == "filmSurfaceVelocity" && hookU) {
                const io::Dictionary& pd = r.film13->velocityData().patches[i].dict;
                L->Cs = static_cast<scalar>(pd.getOrDefault<double>("Cs", 0.0));
                hookU->setHook([this, L](fv::RegionHookPatchField<Vec3>& pf, const fv::PatchUpdateArgs&) {
                    Region& f = *L->film;
                    Region& b = *L->fluid;
                    const Patch& fp = f.ctx->patches()[static_cast<std::size_t>(L->filmPatch)];
                    if (L->global) {
                        filmSurfaceVelocityMappedKernel(
                            fp.size, fp.start, f.ctx->mesh().view(), L->mUc.data(), L->mRho.data(), L->mMu.data(),
                            L->mRhoT.data(), L->mDc.data(), f.film13->velocityField().boundary().data(),
                            f.thermo->mu().boundary().data(), f.film13->density().boundary().data(), L->Cs,
                            pf.refValue().data(), pf.valueFraction().data());
                        return;
                    }
                    filmSurfaceVelocityKernel(fp.size, fp.start, f.ctx->mesh().view(), b.ctx->mesh().view(),
                                              L->toFluid.data(), filmNbrU(b).internal().data(), filmNbrRhoB(b),
                                              filmNbrMuB(b), L->Cs > 0 ? filmNbrRhoB(b) : filmNbrRhoThermoB(b),
                                              f.film13->velocityField().boundary().data(),
                                              f.thermo->mu().boundary().data(), f.film13->density().boundary().data(),
                                              L->Cs, pf.refValue().data(), pf.valueFraction().data());
                });
            }
            // The fluid's velocity on its side: the film's surface velocity.
            fv::volVectorField& Ub = filmNbrU(*s);
            if (auto* h = dynamic_cast<fv::RegionHookPatchField<Vec3>*>(&Ub.patchField(link->fluidPatch))) {
                h->setHook([L](fv::RegionHookPatchField<Vec3>& pf, const fv::PatchUpdateArgs&) {
                    Region& f = *L->film;
                    if (L->global) {
                        mem::copyBackendToBackend(pf.refValue().data(), L->mUb.data(), sizeof(Vec3) * pf.size());
                        return;
                    }
                    mapPatchValuesKernel(pf.size(), f.ctx->nInternalFaces(), L->toFilm.data(),
                                         f.film13->velocityField().boundary().data(), pf.refValue().data());
                });
            }
            // The film's external pressure.
            if (r.film13->pressureField().patchField(link->filmPatch).type() == "mappedFilmPressure") {
                r.film13->setBeforePe([L] {
                    Region& f = *L->film;
                    Region& b = *L->fluid;
                    const Patch& fp = f.ctx->patches()[static_cast<std::size_t>(L->filmPatch)];
                    fv::volScalarField& pf = f.film13->pressureField();
                    if (L->global) {
                        std::vector<label> iota(static_cast<std::size_t>(fp.size));
                        for (label k = 0; k < fp.size; ++k) iota[static_cast<std::size_t>(k)] = k;
                        Array<label> id(iota);
                        mappedFilmPressureKernel(fp.size, fp.start, f.ctx->mesh().view(), 0, id.data(), L->mP.data(),
                                                 pf.boundary().data(), pf.internal().data());
                    } else
                        mappedFilmPressureKernel(fp.size, fp.start, f.ctx->mesh().view(), b.ctx->nInternalFaces(),
                                                 L->toFluid.data(), b.p->boundary().data(), pf.boundary().data(),
                                                 pf.internal().data());
                    pf.touch();
                });
            }
            // filmCloudTransfer: the film patch of the fluid's cloud.
            if (r.film13->cloudTransfer() && r.film13->surfacePatch() == link->filmPatch && (s->pimple || s->vof)) {
                lagrangian::KinematicCloud* c = s->pimple ? s->pimple->foundationCloud() : s->vof->foundationCloud();
                if (c && c->surfaceFilmModel()) {
                    if (c->filmAttached())
                        io::refuse("filmCloudTransfer", where + ": a cloud next to more than one film patch");
                    c->attachFilm({q.name});
                    link->cloud = true;
                }
            }
            // VoFFilmTransfer / filmVoFTransfer.
            if (s->vof && s->vof->filmTransferActive() && s->vof->filmTransferPatch() == link->fluidPatch) {
                if (!r.film13->vofTransfer() || r.film13->surfacePatch() != link->filmPatch)
                    io::refuse("VoFFilmTransfer", "region " + s->name + ": VoFFilmTransfer on patch " + q.name +
                                                      " needs a filmVoFTransfer fvModel in film region " + r.name);
                link->vofTransfer = true;
            }
            filmLinks_.push_back(std::move(link));
        }
    }
    refreshFilmLinkCaches(nullptr);
    for (auto& rp : regions_) {
        bool linked = false;
        for (auto& l : filmLinks_)
            if (l->vofTransfer && (l->film == rp.get() || l->fluid == rp.get())) linked = true;
        if (!linked && ((rp->vof && rp->vof->filmTransferActive()) || (rp->film13 && rp->film13->vofTransfer())))
            io::refuse("VoFFilmTransfer", "region " + rp->name +
                                              ": a VoFFilmTransfer/filmVoFTransfer fvModel without its other side "
                                              "(a compressibleVoF region and a film next to each other)");
    }
    for (auto& rp : regions_)
        if (rp->pimple || rp->vof)
            if (lagrangian::KinematicCloud* c = rp->pimple ? rp->pimple->foundationCloud() : rp->vof->foundationCloud())
                if (c->surfaceFilmModel() && !c->filmAttached())
                    io::refuse("filmCloudTransfer", "region " + rp->name +
                                                        ": the cloud's cloudFilmTransfer has no film region with a "
                                                        "filmCloudTransfer fvModel next to it");
}

void ChtMultiRegionSolver::refreshFilmLinkCaches(Region* r) {
    for (auto& lp : filmLinks_) {
        FilmSurfaceLink& L = *lp;
        if (!L.global) continue;
        Region& f = *L.film;
        Region& b = *L.fluid;
        const Patch& fp = f.ctx->patches()[static_cast<std::size_t>(L.filmPatch)];
        const Patch& bp = b.ctx->patches()[static_cast<std::size_t>(L.fluidPatch)];
        if (!r || r == &f) {
            // The fluid side of the film's surface velocity and pressure.
            const label nb = bp.size, bo = bp.start - b.ctx->nInternalFaces();
            Array<Vec3> uc(nb);
            Array<scalar> dc(nb);
            faceCellsVecKernel(nb, bp.start, b.ctx->mesh().view(), filmNbrU(b).internal().data(), uc.data());
            patchDeltaCoeffsKernel(nb, bp.start, b.ctx->mesh().view(), dc.data());
            auto slice = [&](const scalar* d) {
                std::vector<scalar> all(static_cast<std::size_t>(b.ctx->nBoundaryFaces()));
                mem::copyBackendToHost(all.data(), d, all.size() * sizeof(scalar));
                return std::vector<scalar>(all.begin() + bo, all.begin() + bo + nb);
            };
            L.mUc.assign(L.fromFluid(uc.toHost()));
            L.mDc.assign(L.fromFluid(dc.toHost()));
            L.mRho.assign(L.fromFluid(slice(filmNbrRhoB(b))));
            L.mMu.assign(L.fromFluid(slice(filmNbrMuB(b))));
            L.mRhoT.assign(L.fromFluid(slice(L.Cs > 0 ? filmNbrRhoB(b) : filmNbrRhoThermoB(b))));
            L.mP.assign(L.fromFluid(slice(b.p->boundary().data())));
        }
        if (!r || r == &b) {
            // The film's surface velocity on the fluid's faces.
            const std::vector<Vec3> ub = f.film13->velocityField().boundary().toHost();
            const auto o = ub.begin() + (fp.start - f.ctx->nInternalFaces());
            L.mUb.assign(L.fromFilm(std::vector<Vec3>(o, o + fp.size)));
        }
    }
}

void ChtMultiRegionSolver::correctVoFFilmTransfer(Region& r) {
    for (auto& lp : filmLinks_) {
        FilmSurfaceLink& L = *lp;
        if (!L.vofTransfer) continue;
        Region& f = *L.film;
        Region& b = *L.fluid;
        const Patch& fp = f.ctx->patches()[static_cast<std::size_t>(L.filmPatch)];
        if (&r == &f) {
            // filmVoFTransfer::correct: the VoF's alpha and deltaCoeffs, mapped.
            f.film13->correctVoFTransfer(L.fromFluid(b.vof->filmTransferAlphaBoundary()),
                                         L.fromFluid(b.vof->filmTransferDeltaCoeffs()));
        } else if (&r == &b) {
            // VoFFilmTransfer::correct: the film's delta on its surface patch, mapped.
            const std::vector<scalar> db = f.film13->delta().boundary().toHost();
            const auto o = db.begin() + (fp.start - f.ctx->nInternalFaces());
            b.vof->correctFilmTransfer(L.fromFilm(std::vector<scalar>(o, o + fp.size)));
        }
    }
}

void ChtMultiRegionSolver::refreshVoFFilmTransfer(Region& r) {
    refreshFilmLinkCaches(&r);
    for (auto& lp : filmLinks_) {
        FilmSurfaceLink& L = *lp;
        if (!L.vofTransfer) continue;
        Region& f = *L.film;
        Region& b = *L.fluid;
        std::vector<scalar> m, e;
        std::vector<Vec3> u;
        if (&r == &f) {
            b.vof->filmTransferRates(m, e, u);
            f.film13->setVoFTransferRates(L.fromFluid(m), L.fromFluid(e), L.fromFluid(u));
        } else if (&r == &b) {
            f.film13->vofTransferRates(m, e, u);
            b.vof->setFilmTransferRates(L.fromFilm(m), L.fromFilm(e), L.fromFilm(u));
        }
    }
}

// clouds::correct of the fluid region of a film link with a cloud:
// CloudFilmTransfer::cacheFilmFields (the film thickness and the carrier
// velocity on the film patch), the cloud's evolve, then the parcels it put
// on the film as the film's sources (filmCloudTransfer).
void ChtMultiRegionSolver::evolveRegionCloud(Region& r) {
    lagrangian::KinematicCloud* c = r.pimple ? r.pimple->foundationCloud() : r.vof ? r.vof->foundationCloud() : nullptr;
    if (!c) return;
    FilmSurfaceLink* L = nullptr;
    for (auto& l : filmLinks_)
        if (l->cloud && l->fluid == &r) L = l.get();
    const Patch* fp = nullptr;
    if (L) {
        Region& f = *L->film;
        fp = &r.ctx->patches()[static_cast<std::size_t>(L->fluidPatch)];
        const Patch& sp = f.ctx->patches()[static_cast<std::size_t>(L->filmPatch)];
        Array<scalar> dF(sp.size);
        faceCellsKernel(sp.size, sp.start, f.ctx->mesh().view(), f.film13->delta().internal().data(), dF.data());
        const std::vector<scalar> delta = L->fromFilm(dF.toHost());
        // The patch's boundary values only.
        std::vector<Vec3> Uw(static_cast<std::size_t>(fp->size));
        if (fp->size > 0)
            mem::copyBackendToHost(Uw.data(), filmNbrU(r).boundary().data() + (fp->start - r.ctx->nInternalFaces()),
                                   sizeof(Vec3) * Uw.size());
        c->setFilmState(delta, Uw);
        if (f.film13->ejecting()) {
            // cacheFilmFields: the film's ejected parcels of its last
            // ejection correct, mapped to the cloud's patch faces.
            const IsothermalFilmSolver::Ejected e = f.film13->ejectedToCloud();
            std::vector<lagrangian::KinematicCloud::FilmEject> fs(static_cast<std::size_t>(sp.size));
            for (std::size_t j = 0; j < fs.size(); ++j)
                fs[j] = lagrangian::KinematicCloud::FilmEject{e.mass[j], e.d[j], e.rho[j], e.T[j], e.Cp[j], e.U[j]};
            c->setFilmEjection(L->fromFilm(fs));
        }
    }
    if (r.pimple)
        r.pimple->evolveFoundationCloud();
    else
        r.vof->evolveFoundationCloud();
    if (!L) return;
    // parcelFromCloud sums per fluid patch face; the film takes them over
    // the faces' areas (fromNeighbour).
    std::vector<double> m(static_cast<std::size_t>(fp->size), 0.0), e(m);
    std::vector<Vec3> u(static_cast<std::size_t>(fp->size), Vec3{});
    for (const lagrangian::KinematicCloud::FilmHit& h : c->takeFilmHits()) {
        const auto k = static_cast<std::size_t>(h.patchFace);
        m[k] += h.mass;
        e[k] += h.energy;
        u[k] = u[k] + h.momentum;
    }
    Region& f = *L->film;
    const MeshGeometry& g = r.ctx->mesh().hostGeometry();
    std::vector<scalar> mA(static_cast<std::size_t>(fp->size)), eA(mA);
    std::vector<Vec3> uA(static_cast<std::size_t>(fp->size));
    for (label j = 0; j < fp->size; ++j) {
        const auto jj = static_cast<std::size_t>(j);
        const scalar magSf = mag(g.faceAreas[static_cast<std::size_t>(fp->start + j)]);
        mA[jj] = scalar(m[jj]) / magSf;
        eA[jj] = scalar(e[jj]) / magSf;
        uA[jj] = u[jj] / magSf;
    }
    f.film13->setCloudTransfer(L->fromFluid(mA), L->fromFluid(uA), L->fromFluid(eA));
}

// sampleMode nearestPatchFaceAMI between regions (v2412 mappedPatchBase):
// the neighbour patch's faces (of every processor, in rank order) and the
// faceAreaWeightAMI weights of those each face overlaps. The coupling then
// runs the gathered update with the weighted sums of the neighbour's
// face-cell T, kappa*deltaCoeffs and qr.
void ChtMultiRegionSolver::setUpAmiCoupling(Region& r, Region& s, Coupling& c, const PatchMapping& mp,
                                            const std::string& where) {
    if (mp.amiMethod != "faceAreaWeightAMI")
        io::refuse("mappedSampleMode", where + "AMIMethod " + mp.amiMethod + " (faceAreaWeightAMI is supported)");
    if (mp.amiLowWeightCorrection > 0) io::refuse("mappedSampleMode", where + "lowWeightCorrection");
    if (mp.amiReverse) io::refuse("mappedSampleMode", where + "reverseTarget/flipNormals true");
    if (c.twoPhase || c.multiphase || c.thermalInertia || c.implicit || r.film13 || s.film13)
        io::refuse("coupledTemperature", where + "sampleMode nearestPatchFaceAMI with " +
                                             (c.twoPhase || c.multiphase ? std::string("Euler regions")
                                              : c.thermalInertia         ? std::string("thermalInertia")
                                              : c.implicit               ? std::string("useImplicit true")
                                                                         : std::string("film regions")));
    auto polyMeshOf = [](Region& x) -> const PolyMesh* {
        if (x.solid) return x.cs ? &x.cs->polyMesh() : nullptr;
        return x.fluid ? &x.fluid->polyMeshRef() : nullptr;
    };
    const PolyMesh* me = polyMeshOf(r);
    const PolyMesh* nb = polyMeshOf(s);
    if (!me || !nb)
        io::refuse("mappedSampleMode", where + "sampleMode nearestPatchFaceAMI next to this kind of region");
    auto faces = [](const PolyMesh& m, const Patch& q) {
        std::vector<double> out;
        for (label i = 0; i < q.size; ++i) {
            const label f = q.start + i;
            out.push_back(static_cast<double>(m.faceSize(f)));
            for (label k = 0; k < m.faceSize(f); ++k) {
                const Vec3& x = m.points[static_cast<std::size_t>(m.face(f)[k])];
                out.insert(out.end(), {double(x.x), double(x.y), double(x.z)});
            }
        }
        return out;
    };
    auto unpack = [](const std::vector<double>& in) {
        std::vector<std::vector<Vec3>> out;
        for (std::size_t at = 0; at < in.size();) {
            const auto n = static_cast<std::size_t>(in[at++]);
            std::vector<Vec3> poly;
            for (std::size_t k = 0; k < n; ++k, at += 3)
                poly.push_back(Vec3{scalar(in[at]), scalar(in[at + 1]), scalar(in[at + 2])});
            out.push_back(std::move(poly));
        }
        return out;
    };
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(c.patch)];
    const Patch& q = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)];
    std::vector<double> tgt = faces(*nb, q);
    if (parallel::active()) tgt = parallel::allGathervOf(tgt);
    FaceAreaWeightControls ctl;
    ctl.requireMatch = mp.amiRequireMatch;
    ctl.maxDistance2 = mp.amiMaxDistance2;
    ctl.minCosAngle = mp.amiMinCosAngle;
    FaceAreaWeights w = faceAreaWeights(unpack(faces(*me, p)), unpack(tgt), ctl);
    // (requireMatch false: an uncovered face takes zero neighbour values,
    // as OpenFOAM's weighted sum.)
    if (mp.amiRequireMatch)
        for (label k = 0; k < p.size; ++k)
            if (w.offsets[static_cast<std::size_t>(k)] == w.offsets[static_cast<std::size_t>(k) + 1])
                throw std::runtime_error(where + "face " + std::to_string(k) + " overlaps no face of patch " + q.name +
                                         " of region " + s.name + " (sampleMode nearestPatchFaceAMI)");
    c.ami = true;
    c.gathered = true;
    c.amiOffsets = std::move(w.offsets);
    c.amiFaces = std::move(w.faces);
    c.amiWeights = std::move(w.weights);
    c.nbrFaceHost.assign(static_cast<std::size_t>(p.size), 0);
    c.nbrT.resize(p.size);
    c.nbrKDelta.resize(p.size);
}

std::vector<Vec3> ChtMultiRegionSolver::mappingCentres(Region& r, label patchi) const {
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(patchi)];
    const MeshGeometry& g = r.ctx->mesh().hostGeometry();
    std::vector<Vec3> out(g.faceCentres.begin() + p.start, g.faceCentres.begin() + p.start + p.size);
    if (!r.film13 || p.type != "mappedFilmSurface") return out;
    // The film wall face of each surface face's cell.
    // (FvMesh face numbering, which puts coupled faces before the boundary.)
    const std::vector<label>& owner = r.film13->hostOwner();
    std::vector<label> wallFace(static_cast<std::size_t>(r.ctx->nCells()), -1);
    for (const Patch& w : r.ctx->patches())
        if (w.type == "filmWall" || w.type == "mappedFilmWall")
            for (label k = 0; k < w.size; ++k) wallFace[static_cast<std::size_t>(owner[w.start + k])] = w.start + k;
    for (label k = 0; k < p.size; ++k) {
        const label wf = wallFace[static_cast<std::size_t>(owner[p.start + k])];
        if (wf < 0) throw std::runtime_error("region " + r.name + ", patch " + p.name + ": a film surface face without a film wall face in its cell");
        out[static_cast<std::size_t>(k)] = g.faceCentres[static_cast<std::size_t>(wf)];
    }
    return out;
}

void ChtMultiRegionSolver::refreshFilmKappa(Region& r) {
    boundaryKappaKernel(r.ctx->nBoundaryFaces(), r.thermo->mixtureView(), r.p->boundary().data(),
                        r.temperature().boundary().data(), nullptr, r.kappaB.data());
}

// Density on the boundary faces (thermalInertia): the solid's rho, the
// thermodynamic density of a fluid.
const scalar* ChtMultiRegionSolver::wallDensity(Region& r) {
    if (!r.fluid && r.rho) return r.rho->boundary().data();
    if (!r.rhoWall) r.rhoWall = std::make_unique<fv::volScalarField>(*r.ctx, "rhoWall", scalar(0), "calculated");
    r.thermo->rho(*r.rhoWall);
    return r.rhoWall->boundary().data();
}

std::shared_ptr<cht_detail::HumidityWall> ChtMultiRegionSolver::parseHumidityWall(Region& r, label patchi,
                                                                                  const io::Dictionary& pd,
                                                                                  const std::string& where) {
    using H = cht_detail::HumidityWall;
    auto h = std::make_shared<H>();
    const label n = r.ctx->patches()[static_cast<std::size_t>(patchi)].size;
    for (const char* k : {"qr", "qrNbr"}) {
        const std::string q = pd.getOrDefault<std::string>(k, "none");
        if (q != "none") io::refuse("coupledTemperature", where + "humidityTemperatureCoupledMixed " + k + " " + q);
    }
    if (pd.getOrDefault<std::string>("Tnbr", "T") != "T") io::refuse("coupledTemperature", where + "Tnbr other than T");
    // Written by OpenFOAM, not read back (the constructor starts dry).
    for (const char* k : {"fluid", "mass", "refValue", "refGradient", "valueFraction", "alphaAni", "alpha"})
        if (const io::Entry* e = pd.findEntry(k)) e->markUsed();
    const std::size_t m = static_cast<std::size_t>(n);
    h->mass.assign(m, 0.0);
    h->myKDelta.assign(m, 0.0);
    h->dmHfg.assign(m, 0.0);
    h->mpCpTp.assign(m, 0.0);
    h->Told.assign(m, 0.0);
    h->thickness.assign(m, 0.0);
    if (!pd.found("mode")) return h;  // the solid side
    if (r.solid) io::refuse("coupledTemperature", where + "humidityTemperatureCoupledMixed mode in a solid region");
    h->fluid = true;
    const std::string mode = pd.get<std::string>("mode");
    if (mode == "condensation") {
        h->mode = H::condensation;
    } else if (mode == "evaporation") {
        h->mode = H::evaporation;
    } else if (mode == "condensationAndEvaporation") {
        h->mode = H::condensationAndEvaporation;
    } else if (mode == "constantMass") {
        io::refuse("coupledTemperature", where + "humidityTemperatureCoupledMixed mode constantMass");
    } else {
        throw std::runtime_error(where + "unknown mode " + mode +
                                 " (constantMass, condensation, evaporation, condensationAndEvaporation)");
    }
    h->specie = pd.getOrDefault<std::string>("specie", "none");
    h->pName = pd.getOrDefault<std::string>("p", "p");
    h->UName = pd.getOrDefault<std::string>("U", "U");
    h->rhoName = pd.getOrDefault<std::string>("rho", "rho");
    h->muName = pd.getOrDefault<std::string>("mu", "thermo:mu");
    if (h->pName != "p" || h->UName != "U" || h->rhoName != "rho" || h->muName != "thermo:mu")
        io::refuse("coupledTemperature", where + "humidityTemperatureCoupledMixed with renamed p, U, rho or mu");
    h->Mcomp = pd.get<double>("carrierMolWeight");
    h->L = pd.get<double>("L");
    h->Tvap = pd.get<double>("Tvap");
    const io::Dictionary* liquids = pd.findDict("liquid");
    if (!liquids) throw std::runtime_error(where + "missing liquid dictionary");
    const io::Dictionary* ld = liquids->findDict(h->specie);
    if (!ld) throw std::runtime_error(where + "liquid has no entry for specie " + h->specie);
    if (!thermo::isLiquid(h->specie))
        io::refuse("liquidProperties", where + "liquid " + h->specie + " is not implemented");
    const io::Dictionary* coeffs = nullptr;
    if (ld->found("defaultCoeffs")) {
        if (!ld->get<bool>("defaultCoeffs")) coeffs = ld->findDict(h->specie + "Coeffs");
    } else {
        coeffs = ld;
    }
    h->liquid = thermo::makeLiquid(h->specie, coeffs);
    if (pd.found("thickness")) {
        // Initial water film: mass = thickness rho_l(1e5 Pa, T) |Sf|.
        const std::vector<double> th = io::readPatchEntry(pd, "thickness", 1, m);
        const std::vector<scalar> Tb = r.temperature().boundary().toHost();
        const Patch& p = r.ctx->patches()[static_cast<std::size_t>(patchi)];
        const label b0 = p.start - r.ctx->nInternalFaces();
        const auto& Sf = r.ctx->mesh().hostGeometry().faceAreas;
        for (std::size_t k = 0; k < m; ++k)
            h->mass[k] = th[k] * h->liquid.rho(Tb[static_cast<std::size_t>(b0) + k]) *
                         mag(Sf[static_cast<std::size_t>(p.start) + k]);
    }
    return h;
}

cht_detail::ExternalWall ChtMultiRegionSolver::parseExternalWall(Region& r, label patchi) {
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(patchi)];
    const io::Dictionary& pd = r.temperatureData().patches[static_cast<std::size_t>(patchi)].dict;
    const std::string where = "region " + r.name + ", patch " + p.name + ": ";
    const std::size_t n = static_cast<std::size_t>(p.size);
    cht_detail::ExternalWall w;
    w.patch = patchi;
    if (r.thermo->T().patchField(patchi).type() == fv::foundationExternalTemperatureType())
        return parseFoundationExternalWall(r, patchi);
    const std::string own = r.solid ? "solidThermo" : "fluidThermo";
    const std::string kappaMethod = pd.getOrDefault<std::string>("kappaMethod", own);
    if (kappaMethod == "directionalSolidThermo" && r.solid && r.thermo->settings().anisotropic) {
        // alphaAni names the solid's kappa/Cp tensor field: "aniAlpha"
        // (v2606's thermo) or "Anialpha" (v2412's solidFoam).
        const std::string an = pd.get<std::string>("alphaAni");
        if (an != "aniAlpha" && an != "Anialpha")
            io::refuse("externalWallHeatFluxTemperature",
                       where + "alphaAni " + an + " (the solid's aniAlpha or Anialpha is supported)");
        if (parallel::active())
            io::refuse("externalWallHeatFluxTemperature",
                       where + "kappaMethod directionalSolidThermo in decomposed runs");
        w.directional = true;
    } else if (kappaMethod != own)
        io::refuse("externalWallHeatFluxTemperature", where + "kappaMethod " + kappaMethod + " in a " +
                                                          (r.solid ? "solid" : "fluid") + " region (" + own +
                                                          " is supported)");
    if (pd.found("kappa")) pd.findEntry("kappa")->markUsed();  // only read by kappaMethod lookup
    const std::string mode = pd.get<std::string>("mode");
    if (mode == "power") {
        w.mode = cht_detail::ExternalWall::power;
        scalar area = 0;
        const auto& Sf = r.ctx->mesh().hostGeometry().faceAreas;
        for (label k = 0; k < p.size; ++k) area += mag(Sf[static_cast<std::size_t>(p.start + k)]);
        area = parallel::sum(area);
        // From v2006 Q is a Function1 of time (written as "constant 5");
        // v1912 reads a number.
        if (io::esiSince(2006)) {
            w.Qfn = fv::Function1<scalar>::New("Q", pd);
            w.area = area;
        } else {
            w.Qflux = static_cast<scalar>(pd.get<double>("Q")) / area;
        }
    } else if (mode == "flux") {
        w.mode = cht_detail::ExternalWall::flux;
        // q and h: PatchFunction1s in OpenFOAM.com (constant ones here).
        const std::vector<double> q = io::readPatchFunction1Constant(pd, "q", 1, n);
        w.q.assign(std::vector<scalar>(q.begin(), q.end()));
    } else if (mode == "coefficient") {
        w.mode = cht_detail::ExternalWall::coefficient;
        const std::vector<double> h = io::readPatchFunction1Constant(pd, "h", 1, n);
        w.h.assign(std::vector<scalar>(h.begin(), h.end()));
        w.Ta = fv::Function1<scalar>::New("Ta", pd);
        if (pd.found("thicknessLayers")) {
            const std::vector<double> t = pd.get<std::vector<double>>("thicknessLayers");
            const std::vector<double> k = pd.get<std::vector<double>>("kappaLayers");
            if (t.size() != k.size())
                throw std::runtime_error(where + "thicknessLayers and kappaLayers differ in length");
            double res = 0;
            for (std::size_t j = 0; j < t.size(); ++j)
                if (k[j] > 0) res += t[j] / k[j];
            w.solidRes = static_cast<scalar>(res);
        }
    } else {
        throw std::runtime_error(where + "mode " + mode + " (power, flux or coefficient expected)");
    }
    w.relaxation = static_cast<scalar>(pd.getOrDefault<double>("relaxation", 1));
    w.emissivity = static_cast<scalar>(pd.getOrDefault<double>("emissivity", 0));
    w.qrRelaxation = static_cast<scalar>(pd.getOrDefault<double>("qrRelaxation", 1));
    const std::string qr = pd.getOrDefault<std::string>("qr", "none");
    if (qr != "none" && qr != "qr")
        io::refuse("externalWallHeatFluxTemperature", where + "qr " + qr + " (qr or none is supported)");
    w.wantQr = qr != "none";
    if (w.wantQr) {
        std::vector<double> prev(n, 0.0);
        if (pd.found("qrPrevious")) prev = io::readPatchEntry(pd, "qrPrevious", 1, n);
        w.qrPrevious.assign(std::vector<scalar>(prev.begin(), prev.end()));
    }
    for (const char* k : {"thermalInertia"})
        if (const io::Entry* e = pd.findEntry(k)) e->markUsed();  // not read by v1912
    return w;
}

namespace {
// OpenFOAM 13 externalTemperature settings of patch `patchi` (dictionary pd).
cht_detail::ExternalWall readFoundationExternalWall(const fv::FvContext& ctx, const io::Dictionary& pd, label patchi,
                                                    const std::string& where) {
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    const std::size_t n = static_cast<std::size_t>(p.size);
    cht_detail::ExternalWall w;
    w.patch = patchi;
    w.foundation = true;
    const auto& Sf = ctx.mesh().hostGeometry().faceAreas;
    for (label k = 0; k < p.size; ++k) w.area += mag(Sf[static_cast<std::size_t>(p.start + k)]);
    w.area = parallel::sum(w.area);
    if (pd.found("Q")) w.Qfn = fv::Function1<scalar>::New("Q", pd);
    if (pd.found("q")) w.qfn = fv::Function1<scalar>::New("q", pd);
    // OpenFOAM 14: h is a field (uniform value) or a dictionary of type
    // externalWallLayersHeatTransferCoefficient (h in series with the
    // layers, before the radiative part is added) or
    // wallLayersHeatTransferCoefficient (the layers alone); bare
    // thicknessLayers/kappaLayers are not read.
    const bool of14 = io::foundationBannerVersion(io::notices().caseDir()) >= 14;
    if (of14 && pd.isDict("h")) {
        const io::Dictionary& hd = pd.subDict("h");
        const std::string type = hd.get<std::string>("type");
        if (type != "externalWallLayersHeatTransferCoefficient" && type != "wallLayersHeatTransferCoefficient")
            io::refuse("externalTemperature", where + "h of type " + type +
                                                  " (externalWallLayersHeatTransferCoefficient, "
                                                  "wallLayersHeatTransferCoefficient or a uniform value is supported)");
        const std::vector<double> t = hd.get<std::vector<double>>("thicknessLayers");
        const std::vector<double> k = hd.get<std::vector<double>>("kappaLayers");
        if (t.size() != k.size() || t.empty())
            throw std::runtime_error(where + "h: thicknessLayers and kappaLayers differ in length or are empty");
        double hl = 0;
        for (std::size_t j = 0; j < t.size(); ++j) hl += t[j] / k[j];
        hl = 1 / hl;
        if (type == "externalWallLayersHeatTransferCoefficient") hl = 1 / (1 / hd.get<double>("h") + 1 / hl);
        w.hfn = fv::Function1<scalar>::NewOrDefault("h", io::Dictionary(), static_cast<scalar>(hl));
    } else if (pd.found("h")) {
        w.hfn = fv::Function1<scalar>::New("h", pd);
    }
    if (pd.found("emissivity")) {
        w.haveEmissivity = true;
        w.emissivity = static_cast<scalar>(pd.get<double>("emissivity"));
        if (w.emissivity < 0 || w.emissivity > 1) throw std::runtime_error(where + "emissivity must be in 0..1");
    }
    if (w.hfn || pd.found("emissivity")) w.Ta = fv::Function1<scalar>::New("Ta", pd);
    if (of14 && (pd.found("thicknessLayers") || pd.found("kappaLayers"))) {
        for (const char* key : {"thicknessLayers", "kappaLayers"})
            if (const io::Entry* e = pd.findEntry(key)) e->markUsed();
        io::notices().ignored(pd, "thicknessLayers",
                              "OpenFOAM 14's externalTemperature does not read thicknessLayers and kappaLayers (it "
                              "reads layers from h { type externalWallLayersHeatTransferCoefficient; ... }); the "
                              "wall has no layers");
    } else if (pd.found("thicknessLayers") || pd.found("kappaLayers")) {
        if (pd.found("emissivity"))
            throw std::runtime_error(where + "emissivity and thicknessLayers/kappaLayers are incompatible");
        const std::vector<double> t = pd.get<std::vector<double>>("thicknessLayers");
        const std::vector<double> k = pd.get<std::vector<double>>("kappaLayers");
        if (t.size() != k.size()) throw std::runtime_error(where + "thicknessLayers and kappaLayers differ in length");
        double res = 0;
        for (std::size_t j = 0; j < t.size(); ++j) res += t[j] / k[j];
        w.solidRes = static_cast<scalar>(res);
    }
    w.relaxation = static_cast<scalar>(pd.getOrDefault<double>("relaxation", 1));
    w.qrRelaxation = static_cast<scalar>(pd.getOrDefault<double>("qrRelaxation", 1));
    if (pd.found("qr")) {
        const std::string qr = pd.get<std::string>("qr");
        if (qr != "qr") io::refuse("externalTemperature", where + "qr " + qr + " (qr is supported)");
        w.wantQr = true;
        std::vector<double> prev(n, 0.0);
        if (pd.found("qrPrevious")) prev = io::readPatchEntry(pd, "qrPrevious", 1, n);
        w.qrPrevious.assign(std::vector<scalar>(prev.begin(), prev.end()));
    }
    return w;
}
}  // namespace

cht_detail::ExternalWall ChtMultiRegionSolver::parseFoundationExternalWall(Region& r, label patchi) {
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(patchi)];
    const io::Dictionary& pd = r.thermo->Tdata().patches[static_cast<std::size_t>(patchi)].dict;
    return readFoundationExternalWall(*r.ctx, pd, patchi,
                                      "region " + r.name + ", patch " + p.name + ": externalTemperature: ");
}

cht_detail::LumpedMassWall ChtMultiRegionSolver::parseLumpedMassWall(Region& r, label patchi) {
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(patchi)];
    const io::Dictionary& pd = r.temperatureData().patches[static_cast<std::size_t>(patchi)].dict;
    const std::string where = "region " + r.name + ", patch " + p.name + ": ";
    const std::string own = r.solid ? "solidThermo" : "fluidThermo";
    const std::string kappaMethod = pd.getOrDefault<std::string>("kappaMethod", own);
    if (kappaMethod != own)
        io::refuse("lumpedMassWallTemperature", where + "kappaMethod " + kappaMethod + " in a " +
                                                    (r.solid ? "solid" : "fluid") + " region (" + own +
                                                    " is supported)");
    if (pd.found("kappa")) pd.findEntry("kappa")->markUsed();  // only read by kappaMethod lookup
    cht_detail::LumpedMassWall w;
    w.patch = patchi;
    w.Cp = static_cast<scalar>(pd.get<double>("Cp"));
    w.mass = static_cast<scalar>(pd.get<double>("mass"));
    return w;
}

// OpenFOAM 14 coupledTemperature `h`: this side's and the neighbour's
// per-face coefficients (the neighbour's mapped onto this patch). False
// when neither side has one.
std::vector<scalar> ChtMultiRegionSolver::layerConductance(const Region& r, const Coupling& c) const {
    std::vector<scalar> h;
    if (c.hType == 1) h.assign(static_cast<std::size_t>(r.ctx->patches()[c.patch].size), c.hValue);
    if (c.hType == 2) {
        h = r.disp->patchNormalGap(c.patch);
        for (scalar& v : h) v = c.hKappa / std::max(v, scalar(1e-15));
    }
    return h;
}

bool ChtMultiRegionSolver::refreshLayerConductance(Region& r, Coupling& c, const Region& s) {
    const Coupling* nc = nullptr;
    for (const Coupling& q : s.couplings)
        if (q.patch == c.nbrPatch) nc = &q;
    const bool any = c.hType != 0 || (nc && nc->hType != 0);
    if (!any) return false;
    if (c.gathered || c.intersection || c.thermalInertia || c.implicit)
        io::refuse("coupledTemperature",
                   "region " + r.name + ", patch " + r.ctx->patches()[c.patch].name +
                       ": h with a decomposed, intersection, thermalInertia or implicit coupling");
    if (c.hType != 0) c.hMeF.assign(layerConductance(r, c));
    if (nc && nc->hType != 0) {
        const std::vector<scalar> hn = layerConductance(s, *nc);
        const std::vector<label> g = c.nbrFace.toHost();
        const label s0 = s.ctx->patches()[nc->patch].start;
        std::vector<scalar> m(g.size());
        for (std::size_t k = 0; k < g.size(); ++k) m[k] = hn[static_cast<std::size_t>(g[k] - s0)];
        c.hNbrF.assign(m);
    }
    return true;
}

// The previous time step's wall temperature for thermalInertia, as
// OpenFOAM's T.oldTime() on the patch: taken at the first update of each
// step, except in the first step of the run, whose first update keeps the
// wall values of the start time's file (OpenFOAM's lazily created old time)
// and whose next update takes the wall values that update produced (the old
// time is stored again at the next access; restarted runs differ from an
// uninterrupted one there).
void ChtMultiRegionSolver::updateWallOldTemperature(Region& r, Coupling& c, const fv::MixedPatchField<scalar>& mp,
                                                    const fv::volScalarField& T) {
    const long long idx = time_->timeIndex();
    const label off = mp.start() - r.ctx->nInternalFaces();
    if (c.toldIndex != idx) {
        if (c.toldLazy == 1) {
            c.toldLazy = 2;
        } else {
            copyPatchKernel(mp.size(), off, T.boundary().data(), c.Told.data());
            // (the start-up update before the time loop takes the file's
            // values for the first step; a first copy in the first step is
            // that step's first update)
            c.toldLazy = c.toldIndex >= 0 ? 0 : startingUp_ ? 1 : 2;
        }
        c.toldIndex = idx;
    } else if (c.toldLazy == 2) {
        copyPatchKernel(mp.size(), off, T.boundary().data(), c.Told.data());
        c.toldLazy = 0;
    }
}

void ChtMultiRegionSolver::updateCoupledTemperature(Region& r, bool externalWalls) {
    fv::volScalarField& T = r.temperature();
    if (r.couplings.empty() && r.externalWalls.empty() && r.lumpedWalls.empty()) return;
    updateBoundaryKappa(r);
    for (const cht_detail::ExternalWall& w : r.externalWalls)
        if (w.directional) directionalWallKappa(r, w.patch);
    for (cht_detail::LumpedMassWall& w : r.lumpedWalls) {
        // v1912: once per time index, when the energy equation is first
        // assembled (not at the setup); Tp -= Q/(mass Cp) dt with
        // Q = gSum(kappa snGrad magSf).
        if (!externalWalls || w.lastIndex == time_->timeIndex()) continue;
        w.lastIndex = time_->timeIndex();
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(w.patch));
        const scalar Q = parallel::sum(lumpedWallHeat(mp.size(), mp.start(), r.ctx->mesh().view(), r.kappaB.data(),
                                                      T.internal().data(), mp.refValue().data()));
        const scalar dT = -(Q / w.mass / w.Cp) * static_cast<scalar>(time_->deltaT());
        lumpedWallKernel(mp.size(), mp.boundaryStart(), dT, T.boundary().data(), mp.refValue().data(),
                         mp.refGrad().data(), mp.valueFraction().data());
    }
    for (cht_detail::ExternalWall& w : r.externalWalls) {
        if (!externalWalls) break;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(w.patch));
        if (mp.size() == 0) continue;
        const scalar Ta = w.Ta ? static_cast<scalar>(w.Ta->value(time_->value())) : scalar(0);
        if (w.foundation) {
            const double t = time_->value();
            scalar q0 = 0;
            if (w.Qfn) q0 += static_cast<scalar>(w.Qfn->value(t)) / w.area;
            if (w.qfn) q0 += static_cast<scalar>(w.qfn->value(t));
            const scalar h = w.hfn ? static_cast<scalar>(w.hfn->value(t)) : scalar(0);
            foundationExternalWallKernel(
                mp.size(), mp.start(), r.ctx->mesh().view(), r.kappaB.data(), T.boundary().data(), T.internal().data(),
                w.Qfn || w.qfn, q0, w.qr ? w.qr->boundary().data() : nullptr, w.qrRelaxation, w.qrPrevious.data(),
                w.hfn || w.haveEmissivity, h, w.emissivity, static_cast<scalar>(stefanBoltzmann()), Ta, w.solidRes,
                w.relaxation, mp.refValue().data(), mp.refGrad().data(), mp.valueFraction().data());
            continue;
        }
        if (w.Qfn) w.Qflux = static_cast<scalar>(w.Qfn->value(time_->value())) / w.area;
        externalWallKernel(mp.size(), mp.start(), r.ctx->mesh().view(), static_cast<int>(w.mode), r.kappaB.data(),
                           T.boundary().data(), w.Qflux, w.q.data(), w.h.data(), Ta, w.solidRes, w.emissivity,
                           static_cast<scalar>(stefanBoltzmann()), w.qr ? w.qr->boundary().data() : nullptr,
                           w.qrRelaxation, w.qrPrevious.data(), w.relaxation, mp.refValue().data(), mp.refGrad().data(),
                           mp.valueFraction().data());
    }
    for (Coupling& c : r.couplings) {
        if (c.humidity) {
            // Not updated at setup: OpenFOAM's first update is in the first
            // energy equation (the constructor's coefficients until then).
            if (externalWalls) updateHumidityWall(r, c);
            continue;
        }
        if (c.twoPhase) {
            updateTwoPhaseCoupling(r, c);
            continue;
        }
        if (c.multiphase) {
            if (!r.euler || c.phase == r.coupledPhase) updateMultiphaseCoupling(r, c);
            continue;
        }
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(c.patch));
        Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
        if (c.implicit) {
            if (c.TpPrev.size() != mp.size()) c.TpPrev = Array<scalar>(mp.size());
            const scalar* tb = T.boundary().data() + mp.boundaryStart();
            scalar* tp = c.TpPrev.data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { tp[k] = tb[k]; });
        }
        if (c.gathered) {
            // Every processor contributes its sample patch faces, also when
            // its own part of this patch is empty.
            updateBoundaryKappa(s);
            const Patch& q = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)];
            // The sampled columns, side by side in one array: one copy to
            // the host and one gather (each processor's block holds its
            // columns in turn).
            // thermalInertia also: the neighbour's cell and wall
            // temperatures, kappa deltaCoeffs and wall heat capacity.
            const label nq = q.size;
            const int nCol = 2 + (c.qrNbr ? 1 : 0) + (c.thermalInertia ? 4 : 0);
            Array<scalar> cols(nCol * nq);
            scalar* col = cols.data();
            sampleFacesKernel(nq, q.start, s.ctx->mesh().view(), s.kappaB.data(), s.temperature().internal().data(),
                              s.temperature().boundary().data(), c.contactRes > 0 && !c.layersInSeries, col, col + nq);
            int next = 2;
            const int qCol = c.qrNbr ? next++ : -1;
            if (c.qrNbr)
                copyPatchKernel(nq, q.start - s.ctx->nInternalFaces(), c.qrNbr->boundary().data(), col + qCol * nq);
            const int iCol = c.thermalInertia ? next : -1;
            if (c.thermalInertia) {
                sampleFacesKernel(nq, q.start, s.ctx->mesh().view(), s.kappaB.data(), s.temperature().internal().data(),
                                  s.temperature().boundary().data(), false, col + iCol * nq, col + (iCol + 2) * nq);
                copyPatchKernel(nq, q.start - s.ctx->nInternalFaces(), s.temperature().boundary().data(),
                                col + (iCol + 1) * nq);
                wallHeatCapacityKernel(nq, q.start, s.ctx->mesh().view(), s.thermo->mixtureView(),
                                       s.p->boundary().data(), s.temperature().boundary().data(), wallDensity(s),
                                       col + (iCol + 3) * nq);
            }
            std::vector<int> counts;
            const std::vector<scalar> all = parallel::allGathervOf(cols.toHost(), &counts);
            std::vector<std::vector<scalar>> gathered(static_cast<std::size_t>(nCol));
            {
                std::size_t at = 0;
                for (const int n : counts) {
                    const std::size_t m = static_cast<std::size_t>(n / nCol);
                    for (int j = 0; j < nCol; ++j) {
                        auto& g = gathered[static_cast<std::size_t>(j)];
                        g.insert(g.end(), all.begin() + static_cast<std::ptrdiff_t>(at + j * m),
                                 all.begin() + static_cast<std::ptrdiff_t>(at + (j + 1) * m));
                    }
                    at += static_cast<std::size_t>(n);
                }
            }
            const std::vector<scalar>& Tall = gathered[0];
            const std::vector<scalar>& Kall = gathered[1];
            const std::vector<scalar> Qall = c.qrNbr ? gathered[static_cast<std::size_t>(qCol)] : std::vector<scalar>{};
            std::vector<scalar> iTC, iTB, iKD, iM;
            if (c.thermalInertia) {
                iTC = gathered[static_cast<std::size_t>(iCol)];
                iTB = gathered[static_cast<std::size_t>(iCol + 1)];
                iKD = gathered[static_cast<std::size_t>(iCol + 2)];
                iM = gathered[static_cast<std::size_t>(iCol + 3)];
            }
            // wallDensity fills processor ghosts on first use (collective).
            const scalar* rhoMeW = c.thermalInertia ? wallDensity(r) : nullptr;
            if (mp.size() == 0) continue;
            std::vector<scalar> Tf(c.nbrFaceHost.size()), Kf(c.nbrFaceHost.size()), Qf(Qall.empty() ? 0 : Tf.size());
            if (c.ami) {
                // AMI: each face takes the weighted sum over the neighbour
                // faces it overlaps (AMIInterpolation::interpolateToSource).
                for (std::size_t k = 0; k < Tf.size(); ++k) {
                    scalar t = 0, kd = 0, q = 0;
                    for (label e = c.amiOffsets[k]; e < c.amiOffsets[k + 1]; ++e) {
                        const std::size_t j = static_cast<std::size_t>(c.amiFaces[static_cast<std::size_t>(e)]);
                        const scalar w = static_cast<scalar>(c.amiWeights[static_cast<std::size_t>(e)]);
                        t += w * Tall[j];
                        kd += w * Kall[j];
                        if (!Qall.empty()) q += w * Qall[j];
                    }
                    Tf[k] = t;
                    Kf[k] = kd;
                    if (!Qall.empty()) Qf[k] = q;
                }
            } else {
                for (std::size_t k = 0; k < Tf.size(); ++k) {
                    Tf[k] = Tall[static_cast<std::size_t>(c.nbrFaceHost[k])];
                    Kf[k] = Kall[static_cast<std::size_t>(c.nbrFaceHost[k])];
                    if (!Qall.empty()) Qf[k] = Qall[static_cast<std::size_t>(c.nbrFaceHost[k])];
                }
            }
            c.nbrT.assign(Tf);
            c.nbrKDelta.assign(Kf);
            if (c.qrNbr) c.nbrQr.assign(Qf);
            coupledTemperatureGatheredKernel(mp.size(), mp.start(), r.ctx->mesh().view(), r.kappaB.data(), c.contactRes,
                                             c.layersInSeries, c.nbrT.data(), c.nbrKDelta.data(),
                                             c.qr ? c.qr->boundary().data() : nullptr,
                                             c.qrNbr ? c.nbrQr.data() : nullptr, mp.refValue().data(),
                                             mp.refGrad().data(), mp.valueFraction().data(), c.baffleLayers, c.layerR,
                                             c.nbrLayerR, c.hOwn, c.hNbr, c.qs.size() ? c.qs.data() : nullptr,
                                             c.qsFirst, c.qrRelax, c.qrPrevious.size() ? c.qrPrevious.data() : nullptr);
            if (c.thermalInertia) {
                // As below (AMI is refused with thermalInertia at setup).
                updateWallOldTemperature(r, c, mp, T);
                const std::size_t nf = c.nbrFaceHost.size();
                std::vector<scalar> tc(nf), tb(nf), kd(nf), m(nf);
                for (std::size_t k = 0; k < nf; ++k) {
                    const std::size_t j = static_cast<std::size_t>(c.nbrFaceHost[k]);
                    tc[k] = iTC[j];
                    tb[k] = iTB[j];
                    kd[k] = iKD[j];
                    m[k] = iM[j];
                }
                Array<scalar> dTC(tc), dTB(tb), dKD(kd), dM(m);
                coupledInertiaGatheredKernel(mp.size(), mp.start(), r.ctx->mesh().view(), r.thermo->mixtureView(),
                                             r.p->boundary().data(), T.boundary().data(), rhoMeW, r.kappaB.data(),
                                             c.contactRes, dTC.data(), dTB.data(), dKD.data(), dM.data(), c.Told.data(),
                                             scalar(1) / static_cast<scalar>(time_->deltaT()), mp.refValue().data(),
                                             mp.valueFraction().data());
            }
            continue;
        }
        if (c.intersection) {
            // OpenFOAM 13 coupledTemperature with an intersection mapping:
            // the neighbour's kappa*deltaCoeffs*T and kappa*deltaCoeffs,
            // each area-weighted (fromNeighbour), give refValue and the
            // value fraction.
            if (mp.size() == 0) continue;
            if (c.thermalInertia)
                io::refuse("coupledTemperature", "region " + r.name + ", patch " + r.ctx->patches()[c.patch].name +
                                                     ": thermalInertia with method intersection");
            updateBoundaryKappa(s);
            const Patch& q = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)];
            Array<scalar> Tq(q.size), Kq(q.size);
            sampleFacesKernel(q.size, q.start, s.ctx->mesh().view(), s.kappaB.data(), s.thermo->T().internal().data(),
                              s.thermo->T().boundary().data(), c.contactRes > 0, Tq.data(), Kq.data());
            const std::vector<scalar> Th = Tq.toHost(), Kh = Kq.toHost();
            std::vector<scalar> qh;
            if (c.qrNbr) {
                const std::vector<scalar> qb = c.qrNbr->boundary().toHost();
                const auto b0 = static_cast<std::ptrdiff_t>(q.start - s.ctx->nInternalFaces());
                qh.assign(qb.begin() + b0, qb.begin() + b0 + q.size);
            }
            const std::size_t n = static_cast<std::size_t>(mp.size());
            std::vector<scalar> Tf(n), Kf(n), Qf(qh.empty() ? 0 : n);
            for (std::size_t k = 0; k < n; ++k) {
                double w = 0, kt = 0, kd = 0, qq = 0;
                for (label i = c.xOffsets[k]; i < c.xOffsets[k + 1]; ++i) {
                    const auto j = static_cast<std::size_t>(c.xFaces[static_cast<std::size_t>(i)]);
                    const double a = c.xAreas[static_cast<std::size_t>(i)];
                    // OpenFOAM 14 h of the neighbour side: on its own faces,
                    // before the mapping.
                    const double kj = c.hNbr > 0 ? Kh[j] * (c.hNbr / (c.hNbr + Kh[j])) : Kh[j];
                    w += a;
                    kt += a * kj * Th[j];
                    kd += a * kj;
                    if (!qh.empty()) qq += a * qh[j];
                }
                if (!(w > 0))
                    throw std::runtime_error("region " + r.name + ", patch " + r.ctx->patches()[c.patch].name +
                                             ": face " + std::to_string(k) + " overlaps no face of " + q.name);
                Kf[k] = static_cast<scalar>(kd / w);
                Tf[k] = static_cast<scalar>(kt / kd);
                if (!qh.empty()) Qf[k] = static_cast<scalar>(qq / w);
            }
            c.nbrT.assign(Tf);
            c.nbrKDelta.assign(Kf);
            if (c.qrNbr) {
                c.nbrQr.resize(mp.size());
                c.nbrQr.assign(Qf);
            }
            // OpenFOAM 13/14 anisotropic solids: qCorr of this side plus the
            // neighbour's, area-weighted onto this side's faces.
            const scalar* qcMe = anisotropicQCorr(r);
            const scalar* qcNbr = anisotropicQCorr(s);
            Array<scalar> qCorrF;
            if (qcMe || qcNbr) {
                std::vector<scalar> own(n, scalar(0)), nb;
                if (qcMe) {
                    const std::vector<scalar> qb = r.qCorrB.toHost();
                    const auto b0 = static_cast<std::size_t>(mp.start() - r.ctx->nInternalFaces());
                    for (std::size_t k = 0; k < n; ++k) own[k] = qb[b0 + k];
                }
                if (qcNbr) nb = s.qCorrB.toHost();
                const auto qb0 = static_cast<std::size_t>(q.start - s.ctx->nInternalFaces());
                for (std::size_t k = 0; k < n && qcNbr; ++k) {
                    double w = 0, qq = 0;
                    for (label i = c.xOffsets[k]; i < c.xOffsets[k + 1]; ++i) {
                        const auto j = static_cast<std::size_t>(c.xFaces[static_cast<std::size_t>(i)]);
                        const double a = c.xAreas[static_cast<std::size_t>(i)];
                        w += a;
                        qq += a * nb[qb0 + j];
                    }
                    own[k] += static_cast<scalar>(qq / w);
                }
                qCorrF = Array<scalar>(mp.size());
                qCorrF.assign(own);
            }
            coupledTemperatureGatheredKernel(
                mp.size(), mp.start(), r.ctx->mesh().view(), r.kappaB.data(), c.contactRes, c.layersInSeries,
                c.nbrT.data(), c.nbrKDelta.data(), c.qr ? c.qr->boundary().data() : nullptr,
                c.qrNbr ? c.nbrQr.data() : nullptr, mp.refValue().data(), mp.refGrad().data(),
                mp.valueFraction().data(), c.baffleLayers, c.layerR, c.nbrLayerR, c.hOwn, 0,
                c.qs.size() ? c.qs.data() : nullptr, c.qsFirst, c.qrRelax,
                c.qrPrevious.size() ? c.qrPrevious.data() : nullptr, qCorrF.size() ? qCorrF.data() : nullptr);
            continue;
        }
        if (mp.size() == 0) continue;
        updateBoundaryKappa(s);
        const fv::volScalarField& Tn = s.temperature();
        const bool hLayers = refreshLayerConductance(r, c, s);
        coupledTemperatureKernel(mp.size(), mp.start(), r.ctx->mesh().view(), s.ctx->mesh().view(), r.kappaB.data(),
                                 s.kappaB.data(), c.contactRes, c.layersInSeries, Tn.internal().data(),
                                 Tn.boundary().data(), c.nbrFace.data(), c.qr ? c.qr->boundary().data() : nullptr,
                                 c.qrNbr ? c.qrNbr->boundary().data() : nullptr, mp.refValue().data(),
                                 mp.refGrad().data(), mp.valueFraction().data(), c.baffleLayers, c.layerR, c.nbrLayerR,
                                 c.hOwn, c.hNbr, hLayers && c.hMeF.size() ? c.hMeF.data() : nullptr,
                                 hLayers && c.hNbrF.size() ? c.hNbrF.data() : nullptr,
                                 c.qs.size() ? c.qs.data() : nullptr, c.qsFirst, c.qrRelax,
                                 c.qrPrevious.size() ? c.qrPrevious.data() : nullptr, anisotropicQCorr(r),
                                 anisotropicQCorr(s));
        if (c.thermalInertia) {
            // The wall temperature of the previous time step.
            updateWallOldTemperature(r, c, mp, T);
            const scalar* rhoMe = wallDensity(r);
            const scalar* rhoNbr = wallDensity(s);
            coupledInertiaKernel(mp.size(), mp.start(), r.ctx->mesh().view(), s.ctx->mesh().view(),
                                 r.thermo->mixtureView(), s.thermo->mixtureView(), r.p->boundary().data(),
                                 T.boundary().data(), rhoMe, s.p->boundary().data(), Tn.boundary().data(), rhoNbr,
                                 r.kappaB.data(), s.kappaB.data(), c.contactRes, Tn.internal().data(), c.nbrFace.data(),
                                 c.Told.data(), scalar(1) / static_cast<scalar>(time_->deltaT()), mp.refValue().data(),
                                 mp.valueFraction().data());
        }
    }
}

void ChtMultiRegionSolver::updateHumidityWall(Region& r, Coupling& c) {
    cht_detail::HumidityWall& h = *c.humidity;
    fv::volScalarField& T = r.temperature();
    auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(c.patch));
    const label n = mp.size();
    Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
    // The fluid side's coupling back to this wall (solid side: its water's
    // heat capacity and latent heat).
    const Coupling* back = nullptr;
    if (!h.fluid)
        for (const Coupling& x : s.couplings)
            if (x.nbrPatch == c.patch && regions_[static_cast<std::size_t>(x.nbrRegion)].get() == &r) back = &x;
    const bool backFluid = back && back->humidity && back->humidity->fluid;
    // Decomposed runs (gathered coupling): every processor's neighbour-side
    // values, in the rank order of nbrFaceHost, also from processors whose
    // part of this wall is empty.
    std::vector<scalar> gK, gKDelta, gT;
    std::vector<double> gMpCp, gDmHfg;
    if (c.gathered) {
        updateBoundaryKappa(s);
        const Patch& q = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)];
        Array<scalar> Tq(q.size), KDq(q.size), Kq(q.size);
        sampleFacesKernel(q.size, q.start, s.ctx->mesh().view(), s.kappaB.data(), s.temperature().internal().data(),
                          s.temperature().boundary().data(), false, Tq.data(), KDq.data());
        copyPatchKernel(q.size, q.start - s.ctx->nInternalFaces(), s.kappaB.data(), Kq.data());
        const std::vector<scalar> Tall = parallel::allGathervOf(Tq.toHost());
        const std::vector<scalar> KDall = parallel::allGathervOf(KDq.toHost());
        const std::vector<scalar> Kall = parallel::allGathervOf(Kq.toHost());
        std::vector<double> mpAll, dmAll;
        if (!h.fluid) {
            const std::size_t qn = static_cast<std::size_t>(q.size);
            mpAll = parallel::allGathervOf(backFluid ? back->humidity->mpCpTp : std::vector<double>(qn, 0.0));
            dmAll = parallel::allGathervOf(backFluid ? back->humidity->dmHfg : std::vector<double>(qn, 0.0));
        }
        if (n == 0) {
            // The film thickness is written by every processor once the
            // wall has been updated (a collective write).
            h.toldIndex = time_->timeIndex();
            return;
        }
        for (label j : c.nbrFaceHost) {
            const std::size_t g = static_cast<std::size_t>(j);
            gT.push_back(Tall[g]);
            gKDelta.push_back(KDall[g]);
            gK.push_back(Kall[g]);
            if (!h.fluid) {
                gMpCp.push_back(mpAll[g]);
                gDmHfg.push_back(dmAll[g]);
            }
        }
    }
    if (n == 0) return;
    updateBoundaryKappa(s);
    const FvMeshView me = r.ctx->mesh().view();
    const label start = mp.start();
    const label b0 = start - r.ctx->nInternalFaces();
    const std::size_t m = static_cast<std::size_t>(n);
    // This side's wall and face cells.
    Array<scalar> a(n), dcA(n), KnA(n), dcnA(n), TnA(n);
    copyPatchKernel(n, b0, T.boundary().data(), a.data());
    const std::vector<scalar> Tp = a.toHost();
    faceCellsKernel(n, start, me, T.internal().data(), a.data());
    const std::vector<scalar> Tin = a.toHost();
    copyPatchKernel(n, b0, r.kappaB.data(), a.data());
    const std::vector<scalar> K = a.toHost();
    patchDeltaCoeffsKernel(n, start, me, dcA.data());
    const std::vector<scalar> dc = dcA.toHost();
    if (!c.gathered)
        neighbourFacesKernel(n, s.ctx->mesh().view(), c.nbrFace.data(), s.kappaB.data(),
                             s.temperature().internal().data(), KnA.data(), dcnA.data(), TnA.data());
    // (gathered: nbrDc unused, KDeltaNbr comes as gKDelta)
    const std::vector<scalar> nbrK = c.gathered ? gK : KnA.toHost(),
                              nbrDc = c.gathered ? std::vector<scalar>() : dcnA.toHost(),
                              nbrIntFld = c.gathered ? gT : TnA.toHost();
    // The wall temperature of the previous time step (T.oldTime()).
    if (h.toldIndex != time_->timeIndex()) {
        for (std::size_t k = 0; k < m; ++k) h.Told[k] = Tp[k];
        h.toldIndex = time_->timeIndex();
    }
    const auto& Sf = r.ctx->mesh().hostGeometry().faceAreas;
    std::vector<double> magSf(m), myKDelta(m), KDeltaNbr(m);
    for (std::size_t k = 0; k < m; ++k) {
        magSf[k] = mag(Sf[static_cast<std::size_t>(start) + k]);
        myKDelta[k] = K[k] * dc[k];
        KDeltaNbr[k] = c.gathered ? gKDelta[k] : nbrK[k] * nbrDc[k];
    }
    if (h.fluid) {
        const double dt = time_->deltaT();
        fv::volScalarField* Y = r.fluid->functionObjectScalar(h.specie);
        if (!Y)
            throw std::runtime_error("region " + r.name + ": humidityTemperatureCoupledMixed needs the field " +
                                     h.specie + " (a scalarTransport function object in this region)");
        auto* Yp = dynamic_cast<fv::MixedPatchField<scalar>*>(&Y->patchField(c.patch));
        if (!Yp || Yp->kind() != fv::MixedPatchField<scalar>::Kind::fixedGradient)
            throw std::runtime_error("region " + r.name + ": the " + h.specie + " condition on patch " +
                                     r.ctx->patches()[static_cast<std::size_t>(c.patch)].name +
                                     " must be fixedGradient (humidityTemperatureCoupledMixed)");
        faceCellsKernel(n, start, me, Y->internal().data(), a.data());
        const std::vector<scalar> Yi = a.toHost();
        Array<Vec3> uA(n);
        faceCellsVecKernel(n, start, me, r.fluid->U().internal().data(), uA.data());
        const std::vector<Vec3> Ui = uA.toHost();
        copyPatchKernel(n, b0, r.p->boundary().data(), a.data());
        const std::vector<scalar> pp = a.toHost();
        copyPatchKernel(n, b0, r.fluid->rho().boundary().data(), a.data());
        const std::vector<scalar> rhop = a.toHost();
        copyPatchKernel(n, b0, r.thermo->mu().boundary().data(), a.data());
        const std::vector<scalar> mup = a.toHost();
        const thermo::LiquidProperties& liq = h.liquid;
        const double Mv = liq.W;
        std::vector<double> Yvp(m, 0.0), cp(m, 0.0), hfg(m, 0.0), htc(m, 1e15), liquidRho(m, 0.0), dm(m, 0.0);
        // Drop-wise condensation Nusselt correlation (Bergman et al.).
        const auto htcCondensation = [](double Tsat) {
            return (Tsat > 295 && Tsat < 373) ? 51104 + 2044 * Tsat : 255510.0;
        };
        const bool condense = h.mode != cht_detail::HumidityWall::evaporation;
        const bool evaporate = h.mode != cht_detail::HumidityWall::condensation;
        for (std::size_t k = 0; k < m; ++k) {
            const double Tf = Tp[k], Tint = Tin[k], pf = pp[k], muf = mup[k], rhof = rhop[k];
            const double nuf = muf / rhof;
            const double pSat = liq.pv(Tint);
            const double TSat = liq.pvInvert(pSat);
            const double Re = mag(Ui[k]) * h.L / nuf;
            cp[k] = liq.Cp(Tf);
            hfg[k] = liq.hl(Tf);
            const double invMwmean = Yi[k] / Mv + (1.0 - Yi[k]) / h.Mcomp;
            const double Xv = Yi[k] / invMwmean / Mv;
            const double RH = std::min(Xv * pf / pSat, 1.0);
            constexpr double RHmin = 0.01;
            double Tdew = -1e15;
            if (RH > RHmin) {
                // Magnus formula for water vapour.
                const double b = 243.5, cc = 17.65, TintDeg = Tint - 273;
                Tdew = b * (std::log(RH) + (cc * TintDeg) / (b + TintDeg)) /
                           (cc - std::log(RH) - ((cc * TintDeg) / (b + TintDeg))) +
                       273;
            }
            if (Tf < Tdew && RH > RHmin && condense) {
                htc[k] = htcCondensation(TSat) * nbrK[k] / h.L;
                const double htcTotal = 1.0 / ((1.0 / myKDelta[k]) + (1.0 / htc[k]));
                const double q = (Tint - Tf) * htcTotal * magSf[k];
                dm[k] = q / hfg[k] / magSf[k];
                h.mass[k] += q / hfg[k] * dt;
                const double Dab = liq.D(pf, Tf);
                Yvp[k] = -std::min(dm[k] / Dab / rhof, static_cast<double>(Yi[k]) * dc[k]);
            } else if (Tf > h.Tvap && h.mass[k] > 0.0 && evaporate) {
                const double Dab = liq.D(pf, Tf);
                const double Sc = nuf / Dab;
                const double Sh =
                    Re < 5.0e5 ? 0.664 * std::sqrt(Re) * std::cbrt(Sc) : 0.037 * std::pow(Re, 0.8) * std::cbrt(Sc);
                const double Ys = Mv * pSat / (Mv * pSat + h.Mcomp * (pf - pSat));
                const double hm = Dab * Sh / h.L;
                const double Yinf = std::max(static_cast<double>(Yi[k]), 0.0);
                dm[k] = -rhof * hm * std::max((Ys - Yinf), 0.0) / (1.0 - Ys);
                Yvp[k] = -dm[k] / Dab / rhof;
                h.mass[k] += dm[k] * magSf[k] * dt;
                htc[k] = htcCondensation(TSat) * nbrK[k] / h.L;
            } else if (Tf > Tdew && Tf < h.Tvap && h.mass[k] > 0.0) {
                htc[k] = htcCondensation(TSat) * nbrK[k] / h.L;
            }
            liquidRho[k] = liq.rho(Tf);
        }
        for (std::size_t k = 0; k < m; ++k) {
            h.mass[k] = std::max(h.mass[k], 0.0);
            h.thickness[k] = h.mass[k] / liquidRho[k] / magSf[k];
            myKDelta[k] = 1.0 / ((1.0 / myKDelta[k]) + (1.0 / htc[k]));
            h.mpCpTp[k] = h.mass[k] * cp[k] / dt / magSf[k];
            h.dmHfg[k] = dm[k] * hfg[k];
        }
        Yp->refGrad().assign(std::vector<scalar>(Yvp.begin(), Yvp.end()));
    }
    // The fluid side's water: its heat capacity and latent heat.
    std::vector<double> mpCpTpNbr(m, 0.0), dmHfgNbr(m, 0.0);
    if (!h.fluid && c.gathered) {
        mpCpTpNbr = gMpCp;
        dmHfgNbr = gDmHfg;
    } else if (!h.fluid) {
        if (backFluid) {
            const label q0 = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)].start;
            const std::vector<label> nf = c.nbrFace.toHost();
            for (std::size_t k = 0; k < m; ++k) {
                const std::size_t j = static_cast<std::size_t>(nf[k] - q0);
                mpCpTpNbr[k] = back->humidity->mpCpTp[j];
                dmHfgNbr[k] = back->humidity->dmHfg[j];
            }
        }
    }
    std::vector<scalar> vf(m), rv(m);
    for (std::size_t k = 0; k < m; ++k) {
        const double dmHfg = dmHfgNbr[k] + h.dmHfg[k];
        const double mpCpdt = mpCpTpNbr[k] + h.mpCpTp[k];
        const double alpha = KDeltaNbr[k] + mpCpdt;
        vf[k] = static_cast<scalar>(alpha / (alpha + myKDelta[k]));
        rv[k] = static_cast<scalar>((KDeltaNbr[k] * nbrIntFld[k] + mpCpdt * h.Told[k] + dmHfg) / alpha);
    }
    mp.valueFraction().assign(vf);
    mp.refValue().assign(rv);
}

namespace {

// turbulentTemperatureTwoPhaseRadCoupledMixed, solid side: the liquid's and
// vapour's alpha kappaEff deltaCoeffs on the fluid's faces (patch-local
// arrays aL.., indexed by the matched face less nbrStart).
void twoPhaseSolidSideKernel(label n, label s0, const FvMeshView me, const FvMeshView nb, const label* nbrFace,
                             label nbrStart, const scalar* kappaB, const scalar* aL, const scalar* kL, const scalar* TL,
                             const scalar* aV, const scalar* kV, const scalar* TV, scalar* refValue, scalar* refGrad,
                             scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = s0 + k;
            const label g = nbrFace[k];
            const label j = g - nbrStart;
            const scalar KDelta = kappaB[f - me.nInternalFaces] * me.deltaCoeffs[f];
            const scalar KL = aL[j] * kL[j] * nb.deltaCoeffs[g];
            const scalar KV = aV[j] * kV[j] * nb.deltaCoeffs[g];
            const scalar c = TL[j] * KL + TV[j] * KV;
            const scalar KLV = KL + KV;
            vf[k] = KLV / (KLV + KDelta);
            refValue[k] = c / KLV;
            refGrad[k] = 0;
        });
}

// Fluid (liquid) side: the solid's kappa deltaCoeffs and face-cell T, with
// the vapour's conductance beside it.
void twoPhaseFluidSideKernel(label n, label s0, const FvMeshView me, const FvMeshView nb, const label* nbrFace,
                             const scalar* kappaNbr, const scalar* Tnbr, const scalar* aL, const scalar* kL,
                             const scalar* aV, const scalar* kV, const scalar* TV, scalar* refValue, scalar* refGrad,
                             scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = s0 + k;
            const label g = nbrFace[k];
            const scalar KDeltaNbr = kappaNbr[g - nb.nInternalFaces] * nb.deltaCoeffs[g];
            const scalar TcNbr = Tnbr[nb.owner[g]];
            const scalar KV = aV[k] * kV[k] * me.deltaCoeffs[f];
            const scalar KL = aL[k] * kL[k] * me.deltaCoeffs[f];
            const scalar c = TcNbr * KDeltaNbr + TV[k] * KV;
            const scalar a = KV + KDeltaNbr;
            vf[k] = a / (a + KL);
            refValue[k] = c / a;
            refGrad[k] = 0;
        });
}

}  // namespace

void ChtMultiRegionSolver::updateTwoPhaseCoupling(Region& r, Coupling& c) {
    fv::volScalarField& T = r.temperature();
    auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(c.patch));
    Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
    if (c.gathered)
        io::refuse("coupledTemperature", "region " + r.name + ": two-phase coupled walls in decomposed runs");
    if (mp.size() == 0) return;
    Array<scalar> aL, kL, TL, aV, kV, TV;
    if (r.solid) {
        updateBoundaryKappa(r);
        s.euler->wallPhaseData(c.liquid, c.nbrPatch, aL, kL, TL);
        s.euler->wallPhaseData(c.vapour, c.nbrPatch, aV, kV, TV);
        twoPhaseSolidSideKernel(mp.size(), mp.start(), r.ctx->mesh().view(), s.ctx->mesh().view(), c.nbrFace.data(),
                                s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)].start, r.kappaB.data(),
                                aL.data(), kL.data(), TL.data(), aV.data(), kV.data(), TV.data(), mp.refValue().data(),
                                mp.refGrad().data(), mp.valueFraction().data());
    } else {
        updateBoundaryKappa(s);
        r.euler->wallPhaseData(c.liquid, c.patch, aL, kL, TL);
        r.euler->wallPhaseData(c.vapour, c.patch, aV, kV, TV);
        twoPhaseFluidSideKernel(mp.size(), mp.start(), r.ctx->mesh().view(), s.ctx->mesh().view(), c.nbrFace.data(),
                                s.kappaB.data(), s.temperature().internal().data(), aL.data(), kL.data(), aV.data(),
                                kV.data(), TV.data(), mp.refValue().data(), mp.refGrad().data(),
                                mp.valueFraction().data());
    }
}

namespace {

// OpenFOAM 13 multiphaseCoupledTemperature: sums of alpha kappaEff and
// alpha kappaEff Tc over phases (first phase: assigned).
void accumulatePhaseKernel(label n, bool first, const scalar* a, const scalar* k, const scalar* T, scalar* sK,
                           scalar* sKT) {
    parallel_for(
        n, VELA_LAMBDA(label m) {
            const scalar ak = a[m] * k[m];
            sK[m] = first ? ak : sK[m] + ak;
            sKT[m] = first ? ak * T[m] : sKT[m] + ak * T[m];
        });
}

// The solid's coupledTemperature: every phase of the fluid beside it
// (patch-local sums indexed by the matched face less nbrStart).
void multiphaseSolidSideKernel(label n, label s0, const FvMeshView me, const FvMeshView nb, const label* nbrFace,
                               label nbrStart, const scalar* kappaB, const scalar* sK, const scalar* sKT,
                               scalar* refValue, scalar* refGrad, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = s0 + k;
            const label g = nbrFace[k];
            const label j = g - nbrStart;
            const scalar S = sK[j] * nb.deltaCoeffs[g];
            const scalar ST = sKT[j] * nb.deltaCoeffs[g];
            vf[k] = S / (kappaB[f - me.nInternalFaces] * me.deltaCoeffs[f] + S);
            refValue[k] = ST / S;
            refGrad[k] = 0;
        });
}

// One phase's multiphaseCoupledTemperature: the other phases' sums plus
// the solid's kappa deltaCoeffs and face-cell T.
void multiphaseFluidSideKernel(label n, label s0, const FvMeshView me, const FvMeshView nb, const label* nbrFace,
                               const scalar* kappaNbr, const scalar* Tnbr, const scalar* aI, const scalar* kI,
                               const scalar* sK, const scalar* sKT, bool others, scalar* refValue, scalar* refGrad,
                               scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = s0 + k;
            const label g = nbrFace[k];
            const scalar d = me.deltaCoeffs[f];
            const scalar KN = kappaNbr[g - nb.nInternalFaces] * nb.deltaCoeffs[g];
            const scalar S = (others ? sK[k] * d : scalar(0)) + KN;
            const scalar ST = (others ? sKT[k] * d : scalar(0)) + KN * Tnbr[nb.owner[g]];
            vf[k] = S / (aI[k] * kI[k] * d + S);
            refValue[k] = ST / S;
            refGrad[k] = 0;
        });
}

// The fluid's phase sums on its own patch faces, times its deltaCoeffs:
// the columns a solid beside it gathers in a decomposed run.
void phaseSumsDeltaKernel(label n, label s0, const FvMeshView m, const scalar* sK, const scalar* sKT, scalar* S,
                          scalar* ST) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const scalar d = m.deltaCoeffs[s0 + k];
            S[k] = sK[k] * d;
            ST[k] = sKT[k] * d;
        });
}

// As multiphaseSolidSideKernel, with the neighbour's sums (times its
// deltaCoeffs) already matched to this patch's faces.
void multiphaseSolidSideGatheredKernel(label n, label s0, const FvMeshView me, const scalar* kappaB, const scalar* S,
                                       const scalar* ST, scalar* refValue, scalar* refGrad, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = s0 + k;
            vf[k] = S[k] / (kappaB[f - me.nInternalFaces] * me.deltaCoeffs[f] + S[k]);
            refValue[k] = ST[k] / S[k];
            refGrad[k] = 0;
        });
}

// As multiphaseFluidSideKernel, with the solid's kappa deltaCoeffs and
// face-cell T already matched to this patch's faces.
void multiphaseFluidSideGatheredKernel(label n, label s0, const FvMeshView me, const scalar* KN, const scalar* TN,
                                       const scalar* aI, const scalar* kI, const scalar* sK, const scalar* sKT,
                                       bool others, scalar* refValue, scalar* refGrad, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const scalar d = me.deltaCoeffs[s0 + k];
            const scalar S = (others ? sK[k] * d : scalar(0)) + KN[k];
            const scalar ST = (others ? sKT[k] * d : scalar(0)) + KN[k] * TN[k];
            vf[k] = S / (aI[k] * kI[k] * d + S);
            refValue[k] = ST / S;
            refGrad[k] = 0;
        });
}

}  // namespace

void ChtMultiRegionSolver::updateMultiphaseCoupling(Region& r, Coupling& c) {
    Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
    Region& e = r.solid ? s : r;
    fv::volScalarField& T = r.solid ? r.temperature() : r.euler->phaseThermo(c.phase).T();
    auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(c.patch));
    if (c.gathered && c.ami)
        io::refuse("coupledTemperature",
                   "region " + r.name + ": multiphaseCoupledTemperature walls on AMI couples in decomposed runs");
    if (!c.gathered && mp.size() == 0) return;
    const label ePatch = r.solid ? c.nbrPatch : c.patch;
    Array<scalar> a, k, Tc, aI, kI, sK, sKT;
    bool first = true;
    for (int j = 0; j < e.euler->nPhases(); ++j) {
        if (!r.solid && j == c.phase) {
            e.euler->wallPhaseData13(j, ePatch, aI, kI, Tc);
            continue;
        }
        e.euler->wallPhaseData13(j, ePatch, a, k, Tc);
        if (first) {
            sK.resize(a.size());
            sKT.resize(a.size());
        }
        accumulatePhaseKernel(a.size(), first, a.data(), k.data(), Tc.data(), sK.data(), sKT.data());
        first = false;
    }
    if (c.gathered) {
        // Decomposed: every processor samples its part of the neighbour
        // patch (also when its own part of this patch is empty), and the
        // gathered columns are matched to this patch's faces.
        const Patch& q = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)];
        const label nq = q.size;
        Array<scalar> cols(2 * nq);
        if (r.solid) {
            // The fluid's sums over all phases (computed above on its patch).
            phaseSumsDeltaKernel(nq, q.start, s.ctx->mesh().view(), sK.data(), sKT.data(), cols.data(),
                                 cols.data() + nq);
        } else {
            updateBoundaryKappa(s);
            sampleFacesKernel(nq, q.start, s.ctx->mesh().view(), s.kappaB.data(), s.temperature().internal().data(),
                              s.temperature().boundary().data(), false, cols.data() + nq, cols.data());
        }
        std::vector<int> counts;
        const std::vector<scalar> all = parallel::allGathervOf(cols.toHost(), &counts);
        if (r.solid) updateBoundaryKappa(r);
        if (mp.size() == 0) return;
        // Each processor's block holds its first column, then its second.
        std::vector<std::size_t> blockAt(counts.size() + 1, 0);
        for (std::size_t i = 0; i < counts.size(); ++i)
            blockAt[i + 1] = blockAt[i] + static_cast<std::size_t>(counts[i]);
        std::vector<scalar> A(c.nbrFaceHost.size()), B(c.nbrFaceHost.size());
        for (std::size_t m = 0; m < A.size(); ++m) {
            // nbrFaceHost: the index in the gathered patch (processor blocks
            // of nq faces each, in rank order).
            std::size_t g = static_cast<std::size_t>(c.nbrFaceHost[m]), i = 0, off = 0;
            while (g >= off + static_cast<std::size_t>(counts[i] / 2)) {
                off += static_cast<std::size_t>(counts[i] / 2);
                ++i;
            }
            const std::size_t at = blockAt[i], nqi = static_cast<std::size_t>(counts[i] / 2);
            A[m] = all[at + (g - off)];
            B[m] = all[at + nqi + (g - off)];
        }
        Array<scalar> dA, dB;
        dA.assign(A);
        dB.assign(B);
        if (r.solid)
            multiphaseSolidSideGatheredKernel(mp.size(), mp.start(), r.ctx->mesh().view(), r.kappaB.data(), dA.data(),
                                              dB.data(), mp.refValue().data(), mp.refGrad().data(),
                                              mp.valueFraction().data());
        else
            multiphaseFluidSideGatheredKernel(mp.size(), mp.start(), r.ctx->mesh().view(), dA.data(), dB.data(),
                                              aI.data(), kI.data(), sK.data(), sKT.data(), !first, mp.refValue().data(),
                                              mp.refGrad().data(), mp.valueFraction().data());
        return;
    }
    if (r.solid) {
        updateBoundaryKappa(r);
        multiphaseSolidSideKernel(mp.size(), mp.start(), r.ctx->mesh().view(), s.ctx->mesh().view(), c.nbrFace.data(),
                                  s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)].start, r.kappaB.data(),
                                  sK.data(), sKT.data(), mp.refValue().data(), mp.refGrad().data(),
                                  mp.valueFraction().data());
    } else {
        updateBoundaryKappa(s);
        multiphaseFluidSideKernel(mp.size(), mp.start(), r.ctx->mesh().view(), s.ctx->mesh().view(), c.nbrFace.data(),
                                  s.kappaB.data(), s.temperature().internal().data(), aI.data(), kI.data(), sK.data(),
                                  sKT.data(), !first, mp.refValue().data(), mp.refGrad().data(),
                                  mp.valueFraction().data());
    }
}

// constAnIso solids: kappa/Cp as a tensor, on cells and boundary faces.
fv::volSymmTensorField ChtMultiRegionSolver::anisotropicAlpha(Region& r) {
    const thermo::FluidThermo& th = *r.thermo;
    fv::volSymmTensorField a(*r.ctx, "taniAlpha", SymmTensor{}, "calculated");
    if (th.zoneMixture()) {
        // pureZoneMixture (v2606 heSolidThermo::aniAlpha): each cell its
        // zone's kappa/Cp; zeroGradient boundary (the face cell's value).
        zoneAnisotropicAlphaKernel(*r.ctx, th.mixtureView(), th.zoneKappaTensors().data(), th.zoneOfCells().data(),
                                   r.p->internal().data(), th.T().internal().data(), a.internal().data(),
                                   a.boundary().data());
        a.updateGhosts();
        return a;
    }
    anisotropicAlphaKernel(r.ctx->nCells(), th.properties(), th.settings().kappaTensor, r.p->internal().data(),
                           th.T().internal().data(), a.internal().data());
    anisotropicAlphaKernel(r.ctx->nBoundaryFaces(), th.properties(), th.settings().kappaTensor, r.p->boundary().data(),
                           th.T().boundary().data(), a.boundary().data());
    return a;
}

void ChtMultiRegionSolver::directionalWallKappa(Region& r, label patchi) {
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(patchi)];
    if (p.size == 0) return;
    const thermo::FluidThermo& th = *r.thermo;
    const bool z = th.zoneMixture();
    directionalKappaKernel(r.ctx->mesh().view(), p.start, p.size, th.mixtureView(),
                           z ? th.zoneKappaTensors().data() : nullptr, z ? th.zoneOfCells().data() : nullptr,
                           th.settings().kappaTensor, r.p->internal().data(), th.T().internal().data(),
                           r.p->boundary().data(), th.T().boundary().data(), r.kappaB.data());
}

fv::fvScalarMatrix ChtMultiRegionSolver::zoneHeatDiffusion(Region& r) {
    thermo::FluidThermo& th = *r.thermo;
    // OpenFOAM 14 zonalMixture solids (foamMultiRun / foamRun solid):
    // -fvc::laplacian(kappa, T) - fvm::laplacianCorrection(kappa/Cv, e),
    // the same matrix as v2606's heatDiffusion.
    const bool foundation = io::foundationDialect() && th.settings().zonalZones;
    if ((!solidFoam_ && !foundation) || (io::foundationDialect() && !foundation) || r.betav || implicitEnergy_ ||
        r.moved)
        io::refuse("thermophysicalProperties",
                   "region " + r.name +
                       ": zone mixtures outside a solidFoam or OpenFOAM 14 solid run without betavSolid "
                       "or a moving mesh");
    fv::volScalarField& h = th.he();
    const fv::volScalarField& T = th.T();
    const auto& lap = r.schemes->laplacian("laplacian(alpha,h)");
    const auto& grad = r.schemes->grad("grad(h)");
    const auto& lapK = r.schemes->laplacian("laplacian(kappa,T)");
    const auto& gradT = r.schemes->grad("grad(T)");
    const FvMeshView m = r.ctx->mesh().view();
    // OpenFOAM's fvc::laplacian takes the boundary snGrad from each
    // condition's coefficients. h's were just updated (with T evaluated)
    // but its face values were not, so on the energy's mixed and gradient
    // patches the normal flux of fvc::laplacian(A, h) is
    // gamma_n (vf (refValue - h_c) deltaCoeffs + (1 - vf) refGrad), not
    // from the stored face values; the tangential part keeps the values.
    const auto coefficientFlux = [&](fv::fvScalarMatrix& L, const scalar* gammaN) {
        Array<scalar> d;
        zeroedBoundaryArray(d, r.ctx->nBoundaryFaces());
        for (label i = 0; i < h.nPatches(); ++i) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&h.patchField(i));
            if (!mp || mp->size() == 0 || mp->coupled() || mp->isEmpty()) continue;
            zoneCoefficientFluxKernel(m, mp->start(), mp->boundaryStart(), mp->size(), gammaN, h.internal().data(),
                                      h.boundary().data(), mp->valueFraction().data(), mp->refValue().data(),
                                      mp->refGrad().data(), d.data());
        }
        addBoundaryFaceSumsKernel(m, d.data(), L.source().data());
    };
    const auto finish = [&](fv::fvScalarMatrix L, const fv::volScalarField& lapA, const fv::volScalarField& lapKT) {
        // L - fvc::laplacian(A, h) + fvc::laplacian(K, T).
        zoneDiffusionSourceKernel(m, lapA.internal().data(), lapKT.internal().data(), L.source().data());
        return L;
    };
    // v2606 (solidFoam) in decomposed runs: the processor faces' he and T
    // as heSolidThermo leaves them (zoneProcessorGhostEsiKernel), pinned
    // in the ghosts while the equation is assembled.
    const label npgEsi = !foundation && parallel::active() ? r.ctx->nProcessorGhosts() : 0;
    const label g0Esi = r.ctx->processorGhostStart();
    const auto pinEsi = [&]() -> const scalar* {
        T.updateGhosts();
        r.p->updateGhosts();
        h.updateGhosts();
        const bool fromT = r.zoneHeFromT;
        Array<scalar> gD(npgEsi);
        zoneProcessorGhostEsiKernel(m, th.mixtureView(), g0Esi, g0Esi + npgEsi, fromT, r.p->internal().data(),
                                    h.internal().data(), T.internal().data(), gD.data());
        const scalar* pinned = fromT ? h.internal().data() : T.internal().data();
        r.ctx->pinGhosts(pinned, g0Esi, gD.toHost());
        h.updateGhosts();
        T.updateGhosts();
        r.zoneHeFromT = false;
        return pinned;
    };
    const auto unpinEsi = [&](const scalar* pinned) {
        r.ctx->unpinGhosts(pinned);
        h.updateGhosts();
        T.updateGhosts();
    };
    if (!th.settings().anisotropic) {
        fv::volScalarField kappa(*r.ctx, "thermo:kappa", scalar(0), "calculated");
        zoneKappaKernel(*r.ctx, th.mixtureView(), r.p->internal().data(), T.internal().data(), r.p->boundary().data(),
                        T.boundary().data(), kappa.internal().data(), kappa.boundary().data());
        kappa.updateGhosts();
        const label npg = foundation && parallel::active() ? r.ctx->nProcessorGhosts() : 0;
        fv::fvScalarMatrix L = [&] {
            if (npgEsi > 0) {
                const scalar* pinned = pinEsi();
                fv::surfaceScalarField kappaF(*r.ctx, "interpolate(kappa)");
                kappaF.values() = Array<scalar>(r.ctx->nFaces());
                th.alpha().updateGhosts();
                zoneProcessorKappaEsiKernel(m, th.mixtureView(), g0Esi, g0Esi + npgEsi, r.p->internal().data(),
                                            T.internal().data(), th.alpha().internal().data(),
                                            kappa.internal().data(), kappa.boundary().data(), kappaF.values().data());
                fv::fvScalarMatrix M = fv::fvm::laplacian(th.alpha(), h, lap, grad);
                const fv::volScalarField lA = fv::fvc::laplacian(th.alpha(), h, lap, grad);
                const fv::volScalarField lK = fv::fvc::laplacian(kappaF, T, lapK, gradT);
                unpinEsi(pinned);
                return finish(std::move(M), lA, lK);
            }
            if (npg == 0) {
                fv::fvScalarMatrix M = fv::fvm::laplacian(th.alpha(), h, lap, grad);
                const fv::volScalarField lA = fv::fvc::laplacian(th.alpha(), h, lap, grad);
                const fv::volScalarField lK = fv::fvc::laplacian(kappa, T, lapK, gradT);
                return finish(std::move(M), lA, lK);
            }
            T.updateGhosts();
            r.p->updateGhosts();
            th.alpha().updateGhosts();
            const label g0 = r.ctx->processorGhostStart();
            const auto faceGamma = [&](const fv::volScalarField& g, bool isKappa, const char* name) {
                fv::surfaceScalarField gf(*r.ctx, name);
                gf.values() = Array<scalar>(r.ctx->nFaces());
                zoneProcessorFaceGammaKernel(m, th.mixtureView(), g0, g0 + npg, isKappa, r.p->internal().data(),
                                             T.internal().data(), g.internal().data(), g.boundary().data(),
                                             gf.values().data());
                return gf;
            };
            h.updateGhosts();
            const bool pinH = r.zoneHeFromT;
            fv::volScalarField dHE(*r.ctx, "thermo:heMinusE", scalar(0), "calculated");
            zoneHeMinusEKernel(r.ctx->nCells(), th.mixtureView(), r.p->internal().data(), h.internal().data(),
                               T.internal().data(), dHE.internal().data());
            dHE.updateGhosts();
            Array<scalar> gD(npg);
            zoneProcessorGhostKernel(m, th.mixtureView(), g0, g0 + npg, pinH, r.p->internal().data(),
                                     h.internal().data(), T.internal().data(), dHE.internal().data(), gD.data());
            const scalar* pinned = pinH ? h.internal().data() : T.internal().data();
            r.ctx->pinGhosts(pinned, g0, gD.toHost());
            h.updateGhosts();
            T.updateGhosts();
            const fv::surfaceScalarField alphaF = faceGamma(th.alpha(), false, "interpolate(alpha)");
            const fv::surfaceScalarField kappaF = faceGamma(kappa, true, "interpolate(kappa)");
            // fvm::laplacianCorrection is uncorrected (nonOrthDeltaCoeffs).
            fv::LaplacianScheme lapU;
            lapU.snGrad.kind = fv::SnGradScheme::Kind::uncorrected;
            fv::fvScalarMatrix M = fv::fvm::laplacian(alphaF, h, lapU, grad);
            const fv::volScalarField lA = fv::fvc::laplacian(alphaF, h, lapU, grad);
            const fv::volScalarField lK = fv::fvc::laplacian(kappaF, T, lapK, gradT);
            r.ctx->unpinGhosts(pinned);
            h.updateGhosts();
            T.updateGhosts();
            r.zoneHeFromT = false;
            return finish(std::move(M), lA, lK);
        }();
        Array<scalar> gn(r.ctx->nBoundaryFaces());
        boundaryNormalGammaKernel(r.ctx->view(), nullptr, th.alpha().boundary().data(), gn.data());
        coefficientFlux(L, gn.data());
        return L;
    }
    const fv::volSymmTensorField a = anisotropicAlpha(r);
    Array<scalar> cpO, cpB;
    th.Cp(cpO, cpB);
    // Processor faces are internal faces whose neighbour is a ghost cell:
    // Cp needs the neighbour processor's values there too.
    Array<scalar> cpC(r.ctx->nCellsWithGhosts());
    {
        const scalar* src = cpO.data();
        scalar* dst = cpC.data();
        parallel_for(r.ctx->nCells(), VELA_LAMBDA(label c) { dst[c] = src[c]; });
    }
    r.ctx->fillGhosts(cpC.data());
    const scalar* pinned = npgEsi > 0 ? pinEsi() : nullptr;
    if (pinned)
        zoneProcessorCpEsiKernel(m, th.mixtureView(), g0Esi, g0Esi + npgEsi, r.p->internal().data(),
                                 T.internal().data(), cpC.data());
    Array<SymmTensor> Af(r.ctx->nFaces()), Kf(r.ctx->nFaces());
    zoneHarmonicFaceTensorsKernel(r.ctx->view(), a.internal().data(), a.boundary().data(), cpC.data(), cpB.data(),
                                  Af.data(), Kf.data());
    fv::fvScalarMatrix L = fv::fvm::laplacian(Af, h, lap, grad);
    const fv::volScalarField lA = fv::fvc::laplacian(Af, h, lap, grad);
    const fv::volScalarField lK = fv::fvc::laplacian(Kf, T, lapK, gradT);
    if (pinned) unpinEsi(pinned);
    L = finish(std::move(L), lA, lK);
    Array<scalar> gn(r.ctx->nBoundaryFaces());
    boundaryNormalGammaKernel(r.ctx->view(), Af.data(), nullptr, gn.data());
    coefficientFlux(L, gn.data());
    return L;
}

void ChtMultiRegionSolver::setUpSolidMotion(Region& r, const std::string& startTime, double t0) {
    // v2412 solidFoam on a moving mesh: a motion solver of the region's
    // points (velocityComponentLaplacian, displacementLaplacian, ...).
    const fv::MeshMotion& mo = *r.motion;
    if (parallel::active()) io::refuse("dynamicMesh", "solidFoam on a moving mesh in decomposed runs");
    if (mo.list() || mo.multi() || mo.bodyMotion() || mo.overset() || mo.interfaceTracking() || mo.topoChanger())
        io::refuse("dynamicMesh", "solidFoam on a moving mesh: " + mo.description() +
                                      " (a single motion solver or solid-body motion is supported)");
    if (r.betav) io::refuse("dynamicMesh", "solidFoam on a moving mesh with betavSolid");
    const PolyMesh& pm = r.cs->readMesh();
    if (!r.movedFromRestart) r.moved = std::make_unique<PolyMesh>(pm);
    if (t0 != 0 && !r.movedFromRestart) {
        const std::string f = r.cs->dataDir() + "/" + startTime + "/polyMesh/points";
        if (!io::fileExists(f)) io::refuse("dynamicMesh", "restarting a solidFoam mesh-motion run needs " + f);
        r.moved->points = io::readPoints(f);
    }
    if (!mo.solidBody()) r.lapMotion = LaplacianMotion::New(*r.ctx, *r.moved, pm.points, *r.cs, startTime, mo);
    r.meshPhi = Array<scalar>(r.ctx->nFaces());
    r.meshPhi.assign(std::vector<scalar>(static_cast<std::size_t>(r.ctx->nFaces()), scalar(0)));
    const io::Dictionary& sol = r.cs->fvSolution();
    const io::Dictionary* algo = sol.findDict("SIMPLE") ? sol.findDict("SIMPLE") : sol.findDict("PIMPLE");
    if (algo) {
        r.meshFluxCorr = algo->getOrDefault<bool>("meshFluxCorrection", false);
        moveMeshOuterCorrectors_ = algo->getOrDefault<bool>("moveMeshOuterCorrectors", false);
        if (algo->getOrDefault<bool>("checkMeshCourantNo", false))
            io::refuse("dynamicMesh", "solidFoam checkMeshCourantNo true");
        for (const char* k : {"correctPhi"}) (void)algo->findEntry(k);
    }
    log_ << "Mesh motion: " << (r.lapMotion ? r.lapMotion->description() : mo.description()) << "\n\n";
}

void ChtMultiRegionSolver::moveSolidMesh(Region& r, bool finalIter) {
    const double dt = time_->deltaT();
    const bool newStep = r.motionTimeIndex != time_->timeIndex();
    if (newStep) {
        r.stepStartPoints = r.moved->points;
        r.motionTimeIndex = time_->timeIndex();
    }
    if (r.lapMotion) {
        MotionSolveServices services;
        services.solver = [&r](const std::string& name) -> linalg::LinearSolver& { return r.linearSolver(name); };
        services.log = [this](const std::vector<linalg::SolverPerformance>& perf) {
            for (const auto& p : perf) log_ << p.str(std::max(1, case_->control().writePrecision)) << "\n";
        };
        services.deltaT0 = time_->deltaT0();
        r.moved->points = r.lapMotion->newPoints(*r.moved, time_->value(), dt, *r.schemes, finalIter, services);
    } else {
        r.moved->points = r.motion->points(time_->value());
    }
    r.mesh->movePoints(*r.moved, r.stepStartPoints, newStep);
    r.ctx->meshMoved();
    // mesh.phi() = swept volume / deltaT (zero on empty faces).
    const fv::FvView v = r.ctx->view();
    const scalar rDt = scalar(1) / static_cast<scalar>(dt);
    const scalar* sv = r.mesh->sweptVolumes().data();
    scalar* mp = r.meshPhi.data();
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { mp[f] = v.active(f) != 0 ? sv[f] * rDt : scalar(0); });
}

// The solver that runs a region's function objects: its fluid solver
// (buoyant or OpenFOAM 13 compressibleVoF), none for solids and films.
IncompressibleSolver* ChtMultiRegionSolver::functionObjectSolver(Region& r) { return r.functionSolver(); }

// A solid solve for the region's residuals function objects (OpenFOAM 13
// names the solid energy e).
void ChtMultiRegionSolver::recordSolidPerformance(Region& r, linalg::SolverPerformance perf) {
    if (io::foundationDialect() && perf.fieldName == "h") perf.fieldName = "e";
    r.performance[perf.fieldName].push_back({perf});
}

void ChtMultiRegionSolver::solveSolid(Region& r, bool finalIter) {
    thermo::FluidThermo& th = *r.thermo;
    fv::volScalarField& h = th.he();
    const FvMeshView m = r.ctx->mesh().view();
    r.finalIter = finalIter && transient_;
    const bool foundation = io::foundationDialect();
    th.rho(*r.rho);
    // v2412 with implicitly coupled walls: one assembly, solved with the
    // other regions (solveCoupledEnergy).
    const label nLoops = implicitEnergy_ ? 1 : r.nCorr > 0 ? r.nCorr : r.nNonOrthCorr + 1;
    // fvModels().correct() (OpenFOAM 13/14 solid::prePredictor).
    if (io::foundationDialect()) r.options->correctModels();
    for (label nonOrth = 0; nonOrth < nLoops; ++nonOrth) {
        // OpenFOAM 13/14 (nonOrthogonalSolutionControl::isFinal): the Final
        // settings apply in the last non-orthogonal pass only; the
        // relaxation factors' in steady runs too.
        const bool finalPass = !foundation || nonOrth == nLoops - 1;
        const std::string solverName = r.finalIter && finalPass ? h.name() + "Final" : h.name();
        // solidFoam corrects the thermo after every energy solution.
        if ((solidFoam_ || io::foundationDialect()) && nonOrth > 0) th.rho(*r.rho);
        // The coupled condition and the energy coefficients are updated
        // when the equation is assembled (OpenFOAM updateCoeffs).
        // OpenFOAM 13/14 anisotropic: the explicit laplacian of T sees the
        // wall temperatures of their last evaluation, before this update.
        Array<scalar> heWallsBefore;
        if (r.aniso13) heWallsBefore = th.heFromBoundaryT();
        updateCoupledTemperature(r);
        th.updateEnergyBoundaries();
        fv::fvScalarMatrix E = [&] {
            if (th.zoneMixture()) return zoneHeatDiffusion(r);
            const auto& lap = r.schemes->laplacian("laplacian(alpha,h)");
            const auto& grad = r.schemes->grad("grad(h)");
            if (th.settings().anisotropic && io::foundationDialect()) {
                // OpenFOAM 13/14 anisotropic: -fvc::laplacian(Kappa, T)
                // - fvm::laplacianCorrection((Sf & interpolate(Kappa/Cv) & Sf)
                // /magSf^2, e). With a constant Cv (constAnisoSolid) that is
                // laplacian(Kappa/Cv, e) with e's faces at e(Tw) of the walls
                // as they were before this update: OpenFOAM evaluates the
                // explicit part (tangential flux included) before the energy
                // conditions are updated.
                if (r.betav)
                    io::refuse("thermophysicalTransport", "region " + r.name + ": anisotropic with betavSolid");
                const fv::volSymmTensorField a = anisotropicAlpha(r);
                Array<scalar> kept = h.boundary().clone();
                h.boundary() = std::move(heWallsBefore);
                h.updateGhosts();
                fv::fvScalarMatrix L = fv::fvm::laplacian(a, h, lap, grad);
                h.boundary() = std::move(kept);
                h.updateGhosts();
                return L;
            }
            if (th.settings().anisotropic) {
                fv::volSymmTensorField a = anisotropicAlpha(r);
                if (r.betav) scaleByBetav(*r.betav, a);
                return fv::fvm::laplacian(a, h, lap, grad);
            }
            if (!r.betav) {
                if (!io::foundationDialect()) return fv::fvm::laplacian(th.alpha(), h, lap, grad);
                // OpenFOAM 13 isotropic solids: -fvc::laplacian(kappa, T)
                // - fvm::laplacianCorrection(kappa/Cv, e). Its explicit part
                // is the full laplacian of T, whose gradient (non-orthogonal
                // correction) sees the wall temperatures just evaluated, not
                // e's face values of the last evaluation. Same matrix as
                // laplacian(alpha, h) with h's faces at he(pw, Tw).
                Array<scalar> kept = h.boundary().clone();
                h.boundary() = th.heFromBoundaryT();
                h.updateGhosts();
                fv::fvScalarMatrix L = fv::fvm::laplacian(th.alpha(), h, lap, grad);
                h.boundary() = std::move(kept);
                h.updateGhosts();
                return L;
            }
            fv::volScalarField a(*r.ctx, "betavAlpha", fv::volScalarField::Unset{}, "calculated");
            a.internal() = th.alpha().internal().clone();
            a.boundary() = th.alpha().boundary().clone();
            scaleByBetav(*r.betav, a);
            return fv::fvm::laplacian(a, h, lap, grad);
        }();
        E.negate();
        if ((transient_ || solidFoam_ || r.transientSolid) && !r.steadyDdt) {
            // ddt(betav*rho, h): the old level of the product is its current
            // value.
            const scalar* rho = r.rho->internal().data();
            Array<scalar> betavRho;
            if (r.betav) {
                betavRho = r.rho->internal().clone();
                const scalar* b = r.betav->internal().data();
                scalar* br = betavRho.data();
                parallel_for(
                    r.ctx->nCells(), VELA_LAMBDA(label c) { br[c] = b[c] * br[c]; });
                rho = betavRho.data();
            }
            if (r.solidDdt == fv::DdtScheme::Kind::backward) {
                // fvm::ddt(betav*rho, h) with backward weights: the product
                // has no stored old levels, so each level takes its current
                // value (OpenFOAM's tmp product).
                fv::DdtScheme sch;
                sch.kind = fv::DdtScheme::Kind::backward;
                auto D =
                    fv::fvm::ddt(h, static_cast<scalar>(time_->deltaT()), sch, static_cast<scalar>(time_->deltaT0()));
                const scalar* dd = D.ldu().diag().data();
                const scalar* ds = D.source().data();
                scalar* ed = E.ldu().diag().data();
                scalar* es = E.source().data();
                parallel_for(
                    m.nCells, VELA_LAMBDA(label c) {
                        ed[c] += rho[c] * dd[c];
                        es[c] += rho[c] * ds[c];
                    });
            } else {
                solidDdtKernel(m, scalar(1) / static_cast<scalar>(time_->deltaT()), rho, h.oldTime().data(),
                               E.ldu().diag().data(), E.source().data(), solidFoam_ && r.moved != nullptr);
            }
        }
        r.options->addSup(E);  // == fvOptions(rho, h)
        if (solidFoam_ && r.moved && r.meshFluxCorr) {
            // hEqn -= fvc::div(fvc::interpolate(betav*rho*h)*mesh.phi()).
            fv::volScalarField rh(*r.ctx, "rhoh", fv::volScalarField::Unset{}, "calculated");
            rh.internal() = h.internal().clone();
            rh.boundary() = h.boundary().clone();
            {
                const scalar* rc = r.rho->internal().data();
                const scalar* rb = r.rho->boundary().data();
                const scalar* bc = r.betav ? r.betav->internal().data() : nullptr;
                const scalar* bb = r.betav ? r.betav->boundary().data() : nullptr;
                scalar* oc = rh.internal().data();
                scalar* ob = rh.boundary().data();
                parallel_for(r.ctx->nCells(), VELA_LAMBDA(label c) { oc[c] = (bc ? bc[c] * rc[c] : rc[c]) * oc[c]; });
                parallel_for(
                    r.ctx->nBoundaryFaces(), VELA_LAMBDA(label k) { ob[k] = (bb ? bb[k] * rb[k] : rb[k]) * ob[k]; });
            }
            fv::surfaceScalarField F = fv::fvc::interpolate(rh);
            {
                scalar* fv = F.values().data();
                const scalar* mp = r.meshPhi.data();
                parallel_for(r.ctx->nFaces(), VELA_LAMBDA(label f) { fv[f] *= mp[f]; });
            }
            const fv::volScalarField d = fv::fvc::div(F);
            const scalar* dv = d.internal().data();
            scalar* S = E.source().data();
            parallel_for(r.ctx->nCells(), VELA_LAMBDA(label c) { S[c] += m.V[c] * dv[c]; });
        }
        // chtMultiRegionFoam from v2112 relaxes the solid's equation before
        // it marks the final outer iteration (solveSolid.H), so the solid
        // takes "h", never "hFinal". v1912 to v2106 mark it first, and
        // solidFoam's PIMPLE loop marks it itself.
        const bool relaxFinal = r.finalIter && !(io::esiSince(2112) && !solidFoam_);
        const auto relaxOf = [&](const std::string& n) {
            return finalPass ? fv::relaxFactor(r.cs->fvSolution(), "equations", n, relaxFinal)
                             : fv::relaxFactorAsNamed(r.cs->fvSolution(), "equations", n);
        };
        // OpenFOAM 13 solids solve the internal energy e (VelaCFD: h with
        // Cp = Cv), so their factors are named e (looked up first: "default"
        // would match h).
        double a = foundation ? relaxOf("e") : scalar(-1);
        if (a < 0) a = relaxOf(h.name());
        if (a > 0) E.relax(static_cast<scalar>(a));
        r.options->constrain(E);
        if (implicitEnergy_) {
            EnergyBlock b;
            b.region = &r;
            b.E = std::make_unique<fv::fvScalarMatrix>(std::move(E));
            energyBlocks_.push_back(std::move(b));
            return;
        }
        for (const auto& perf : E.solve(r.linearSolver(solverName))) {
            log_ << perf.str(std::max(1, case_->control().writePrecision)) << "\n";
            r.firstResiduals.emplace(h.name(), perf.initialResidual);
            recordSolidPerformance(r, perf);
        }
        r.options->correct(h);
        // solidFoam and OpenFOAM 13/14's solid module correct the thermo
        // after each solution (non-orthogonal correctors see the new T).
        if (solidFoam_ || io::foundationDialect()) correctSolidThermo(r);
    }
    if (!solidFoam_ && !io::foundationDialect()) correctSolidThermo(r);
    r.options->checkApplied();
}

void ChtMultiRegionSolver::correctSolidThermo(Region& r) {
    thermo::FluidThermo& th = *r.thermo;
    th.correct();
    // Min/max T (OpenFOAM prints with the default precision of 6).
    const Array<scalar>& Tc = th.T().internal();
    const scalar* t = Tc.data();
    const label nc = r.ctx->nCells();
    scalar mn =
        -parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -t[c]; }, std::numeric_limits<scalar>::lowest());
    scalar mx =
        parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return t[c]; }, std::numeric_limits<scalar>::lowest());
    // OpenFOAM's min/max of a field include its (non-empty) patch values.
    const scalar* tb = th.T().boundary().data();
    for (label i = 0; i < th.T().nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = th.T().patchField(i);
        if (pf.size() == 0 || pf.isEmpty()) continue;
        const label b0 = pf.start() - r.ctx->nInternalFaces();
        mn = std::min(mn, -parallel_max<scalar>(
                              pf.size(), VELA_LAMBDA(label k) { return -tb[b0 + k]; },
                              std::numeric_limits<scalar>::lowest()));
        mx = std::max(mx, parallel_max<scalar>(
                              pf.size(), VELA_LAMBDA(label k) { return tb[b0 + k]; },
                              std::numeric_limits<scalar>::lowest()));
    }
    char buf[96];
    std::snprintf(buf, sizeof(buf), "Min/max T:%g %g\n", static_cast<double>(parallel::min(mn)),
                  static_cast<double>(parallel::max(mx)));
    log_ << buf;
}

scalar ChtMultiRegionSolver::solidDiffusionNumber() const {
    // Solid diffusion number of each region, max over its faces of
    // dc^2*kappa/(rho Cp)*deltaT (empty patches excluded), as OpenFOAM's
    // solidRegionDiffusionNo.
    scalar DiNum = 0;
    const scalar dt = static_cast<scalar>(time_->deltaT());
    for (const auto& rp : regions_) {
        const Region& r = *rp;
        if (!r.solid) continue;
        const FvMeshView m = r.ctx->mesh().view();
        const thermo::FluidThermo& th = *r.thermo;
        const scalar* pC = r.p->internal().data();
        const scalar* pB = r.p->boundary().data();
        const scalar* TC = th.T().internal().data();
        const scalar* TB = th.T().boundary().data();
        scalar mx = diffusionMax(m, 0, m.nInternalFaces, th.properties(), pC, TC, pB, TB);
        for (label i = 0; i < th.T().nPatches(); ++i) {
            const fv::PatchField<scalar>& pf = th.T().patchField(i);
            if (pf.size() == 0 || pf.isEmpty()) continue;
            mx = std::max(mx, diffusionMax(m, pf.start(), pf.size(), th.properties(), pC, TC, pB, TB));
        }
        mx = parallel::max(mx) * dt;
        log_ << "Region: " << (r.name.empty() ? "region0" : r.name) << " Diffusion Number max: " << num(mx) << "\n";
        DiNum = std::max(DiNum, mx);
    }
    return DiNum;
}

void ChtMultiRegionSolver::write() {
    case_->setTimePrecision(time_->control().timePrecision);
    for (auto& rp : regions_) {
        Region& r = *rp;
        // OpenFOAM 14 coupledTemperature with qrRelaxation writes the
        // relaxed flux (qrPrevious) for a restart.
        for (const Coupling& c : r.couplings) {
            if (!c.writeQrPrevious || !r.thermo) continue;
            const std::vector<scalar> v = c.qrPrevious.toHost();
            std::ostringstream os;
            os.precision(std::max(1, case_->control().writePrecision));
            bool uniform = !v.empty();
            for (scalar x : v) uniform = uniform && x == v.front();
            if (uniform) {
                os << "uniform " << v.front();
            } else {
                os << "nonuniform List<scalar> " << v.size() << "(";
                for (std::size_t k = 0; k < v.size(); ++k) os << (k ? " " : "") << v[k];
                os << ")";
            }
            r.thermo->TdataMutable().patches[static_cast<std::size_t>(c.patch)].dict.setText("qrPrevious", os.str());
        }
        if (r.cs) r.cs->setTimePrecision(time_->control().timePrecision);
        if (r.fluid) {
            r.fluid->writeFieldsRho();
            r.fluid->writeFoundationCloud(case_->dataDir() + "/" + time_->timeName() + "/" + r.name);
            continue;
        }
        if (r.euler) {
            r.euler->writeRegionFields();
            continue;
        }
        if (r.film13) {
            r.film13->writeRegionFields();
            continue;
        }
        if (r.vof) {
            r.vof->writeRegionFields();
            continue;
        }
        const io::FieldData Td = r.thermo->TwriteData();
        const io::FieldData pd = r.noPressureFile ? io::FieldData() : toFieldData(*r.p, r.pdata);
        const std::vector<io::FieldData> od = r.options->writeData();
        std::vector<const io::FieldData*> fields{&Td};
        if (!r.noPressureFile) fields.push_back(&pd);
        io::FieldData bd;
        if (r.betav) {
            bd = toFieldData(*r.betav, r.betavData);
            fields.push_back(&bd);
        }
        for (const auto& d : od) fields.push_back(&d);
        std::vector<io::FieldData> md;
        if (r.lapMotion) md = r.lapMotion->writeData();
        if (solidFoam_ && r.moved) {
            fv::surfaceScalarField mp(*r.ctx, "meshPhi");
            mp.values() = r.meshPhi.clone();
            md.push_back(toFieldData(mp, dimensions(0, 3, -1)));
        }
        for (const auto& d : md) fields.push_back(&d);
        r.cs->writeTime(time_->value(), fields, time_->timeIndex(), time_->deltaT(), time_->writtenDeltaT0());
        if (r.disp) r.disp->writeRegionFields();
        if (solidFoam_) {
            if (r.moved) {
                // The moved points: <time>/polyMesh/points, as OpenFOAM.
                const std::string tn = io::timeName(time_->value(), case_->control());
                io::writePoints(r.moved->points, r.cs->dir() + "/" + tn + "/polyMesh", tn + "/polyMesh",
                                case_->control().writeOptions());
            }
            r.options->write(r.cs->dir() + "/" + io::timeName(time_->value(), case_->control()) + "/" + r.name);
        } else {
            r.options->write(r.cs->dir() + "/" + time_->timeName() + "/" + r.name);
            // A moving solid's points, as OpenFOAM 13 writes them.
            if (r.moved) {
                const std::string rel = time_->timeName() + "/" + r.name + "/polyMesh";
                io::writePoints(r.moved->points, case_->dataDir() + "/" + rel, rel, case_->control().writeOptions());
            }
            // Its couples stitched again (also when only the other side moves).
            if (r.mesh)
                utilities::writeStitchedPolyFaces(*r.mesh, case_->dataDir(), time_->timeName() + "/" + r.name,
                                                  case_->control().writeOptions());
        }
    }
}

namespace {
// A field's values on OpenFOAM 13 couples between regions (no poly faces;
// the stitch after a fluid region's mesh swap is a new one): the mean of
// the stitched faces' values on every face (the coupled conditions are
// updated before they are used).
void uniformMappedWallValues(io::FieldData& f, const PolyMesh& mesh) {
    const int nc = f.nComponents;
    const auto meanText = [nc](const std::vector<double>& v, std::vector<double>* out) {
        std::vector<double> m(static_cast<std::size_t>(nc), 0.0);
        const std::size_t n = v.size() / static_cast<std::size_t>(nc);
        for (std::size_t i = 0; i < n; ++i)
            for (int j = 0; j < nc; ++j) m[static_cast<std::size_t>(j)] += v[i * nc + j];
        for (double& x : m) x /= static_cast<double>(std::max<std::size_t>(n, 1));
        if (out) *out = m;
        std::ostringstream os;
        os.precision(17);
        os << "uniform ";
        if (nc == 1) {
            os << m[0];
        } else {
            os << "(";
            for (int k = 0; k < nc; ++k) os << m[static_cast<std::size_t>(k)] << (k + 1 < nc ? " " : "");
            os << ")";
        }
        return os.str();
    };
    for (std::size_t i = 0; i < f.patches.size() && i < mesh.patches.size(); ++i) {
        if (mesh.patches[i].type != "nonConformalMappedWall") continue;
        io::PatchFieldData& pd = f.patches[i];
        if (pd.hasValue && !pd.valueUniform) {
            std::vector<double> m;
            meanText(pd.value, &m);
            pd.value = m;
            pd.valueUniform = true;
        }
        for (const io::Entry* e : pd.dict.entries()) {
            if (!e->isStream() || e->keyword() == "value") continue;
            const io::TokenList& t = e->stream();
            if (t.size() < 2 || !t[0].isWord("nonuniform") || !t[1].compound || t[1].compound->isLabel ||
                t[1].compound->nComponents != nc)
                continue;
            pd.dict.setText(e->keyword(), meanText(t[1].compound->data, nullptr));
        }
    }
}
}  // namespace

bool ChtMultiRegionSolver::swapRegionMeshes() {
    Region* swapped = nullptr;
    for (auto& rp : regions_) {
        if (!rp->pimple || !rp->pimple->meshToMeshActive()) continue;
        if (!rp->pimple->changeMeshToMesh()) continue;
        swapped = rp.get();
        break;
    }
    if (!swapped) return false;
    for (auto& rp : regions_)
        if (rp.get() != swapped && !rp->solid)
            io::refuse("dynamicMesh", "region " + swapped->name +
                                          ": a meshToMesh swap in a foamMultiRun case with other fluid or film "
                                          "regions is not supported yet");
    auto st = std::make_shared<ResumeState>();
    {
        // The rebuilt region reads its mapped fields from the overlay, set
        // while it is built.
        std::unique_ptr<solvers::ResumeState> fluid = swapped->pimple->takeResumeState();
        io::setCaseOverlay(nullptr);
        st->regions[swapped->name].fluid = std::move(fluid);
    }
    {
        const std::filesystem::path dir =
            std::filesystem::temp_directory_path() /
            ("vela-regions-" + std::to_string(::getpid()) + "-" + std::to_string(time_->timeIndex()));
        std::filesystem::create_directories(dir);
        st->snapshotDir = dir.string();
    }
    io::WriteOptions wo;
    wo.binary = true;
    for (auto& rp : regions_) {
        Region& r = *rp;
        if (!r.solid) continue;
        const std::string dir = st->snapshotDir + "/" + r.name;
        std::filesystem::create_directories(dir);
        std::vector<io::FieldData> fields{r.thermo->TwriteData()};
        if (!r.noPressureFile) fields.push_back(toFieldData(*r.p, r.pdata));
        if (r.betav) fields.push_back(toFieldData(*r.betav, r.betavData));
        for (io::FieldData& d : r.options->writeData()) fields.push_back(std::move(d));
        for (io::FieldData& f : fields) {
            uniformMappedWallValues(f, r.cs->polyMesh());
            io::writeField(dir + "/" + f.name, f, time_->timeName(), wo);
        }
        auto overlay = std::make_shared<io::CaseOverlay>();
        overlay->time = io::TimeDir{time_->value(), time_->timeName()};
        overlay->mesh = r.cs->polyMesh();
        overlay->extras = r.cs->meshExtras();
        overlay->fieldDir = dir;
        ResumeState::RegionState& rs = st->regions[r.name];
        rs.overlay = std::move(overlay);
        if (r.moved) rs.moved = std::make_shared<const PolyMesh>(*r.moved);
    }
    st->time = std::move(time_);
    st->cpu0 = cpu0_;
    resumeOut_ = std::move(st);
    return true;
}

std::shared_ptr<ChtMultiRegionSolver::ResumeState> ChtMultiRegionSolver::takeResumeState() {
    carriedChtState() = resumeOut_.get();
    return std::move(resumeOut_);
}

void ChtMultiRegionSolver::resume(std::shared_ptr<ResumeState> st) {
    carriedChtState() = nullptr;
    time_ = std::move(st->time);
    cpu0_ = st->cpu0;
    for (auto& rp : regions_)
        if (rp->solid) rp->ctx->registry().setTime(time_->value());
    resuming_ = true;
}

void ChtMultiRegionSolver::scanUnreadNotices() {
    if (unreadScanned_) return;
    unreadScanned_ = true;
    // libs: nothing to load (as single-region runs, io::checkCaseSupport).
    const io::Dictionary& control = case_->control().dict;
    if (const io::Entry* e = control.findEntry("libs", false, false)) {
        if (io::knownLibraries(*e))
            e->markUsed();
        else
            io::notices().ignored(control, "libs",
                                  "OpenFOAM libraries cannot be loaded; VelaCFD has its own implementations");
    }
    io::notices().scanUnread();
    io::notices().report(log_);
}

int ChtMultiRegionSolver::run() {
    if (!filmRegionNames_.empty() || vofRegions_) return runFoamMultiRun();
    // OpenFOAM 13 multiphaseEuler fluid regions: foamMultiRun's loop.
    for (const auto& rp : regions_)
        if (rp->euler && rp->euler->of13()) return runFoamMultiRun();
    // solidDisplacement regions: foamMultiRun's step order (their D after
    // the energy).
    for (const auto& rp : regions_)
        if (rp->disp) return runFoamMultiRun();
    // OpenFOAM 13 foamMultiRun cases of fluid and solid regions: its step
    // order (every region's predictors, then the pressure correctors), its
    // alphat timing and its solid energy placement.
    // Steady cases too: OpenFOAM 13 runs them through the same loop (its
    // PIMPLE loop in SIMPLE mode).
    if (io::foundationCompressibleForms() && case_->control().dict.findDict("regionSolvers")) {
        bool plain = true;
        for (const auto& rp : regions_)
            if (!rp->solid && !rp->pimple && !rp->simple) plain = false;
        if (plain) return runFoamMultiRun();
    }
    const io::Dictionary* pimple = case_->fvSolution().findDict("PIMPLE");
    const label nOuter = transient_ && pimple ? pimple->getOrDefault<label>("nOuterCorrectors", 1) : 1;
    const io::Dictionary* algo = case_->fvSolution().findDict(transient_ ? "PIMPLE" : "SIMPLE");
    const io::Dictionary* coupling = algo ? algo->findDict("energyCoupling") : nullptr;
    if (coupling) {
        for (const auto& rp : regions_)
            if (rp->euler)
                io::refuse("energyCoupling", "energyCoupling loops with two-phase Euler fluid regions");
        if (solidFoam_) io::refuse("energyCoupling", "energyCoupling in solidFoam");
        if (transient_ && nOuter <= 1)
            io::notices().ignored(*algo, "energyCoupling",
                                  "PIMPLE energyCoupling runs only with nOuterCorrectors > 1 (OpenFOAM too)");
    }
    // Adjustable time step on the fluid Courant numbers (maxCo) and the
    // solid diffusion numbers (maxDi): OpenFOAM setInitialMultiRegionDeltaT
    // and setMultiRegionDeltaT.
    const io::ControlDict& control = case_->control();
    const bool adjust = transient_ && control.adjustTimeStep;
    const double maxCo = control.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDi = control.dict.getOrDefault<double>("maxDi", 10.0);
    constexpr double small = 1e-15;
    bool anyFluid = false;
    for (const auto& rp : regions_) anyFluid = anyFluid || !rp->solid;
    // compressibleMultiRegionCourantNo: the largest over the fluid regions.
    const auto courant = [&] {
        scalar co = 0;
        bool twoPhase = false;
        for (const auto& rp : regions_) {
            if (rp->solid) continue;
            scalar mean = 0, mx = 0;
            if (rp->euler) {
                // compressibleMultiRegionCourantNo.H of the two-phase solver
                // (its relative-velocity number is lost to a shadowed
                // variable in v1912 and v2412, which also keep the last
                // region's number; v2606 takes the largest of all).
                mx = rp->euler->chtCourantNumber(io::esiSince(2506));
                co = io::esiSince(2506) ? std::max(co, mx) : mx;
                twoPhase = true;
                continue;
            }
            rp->fluid->courantNumberRho(mean, mx);
            log_ << "Region: " << rp->name << " Courant Number mean: " << num(mean) << " max: " << num(mx) << "\n";
            co = std::max(co, mx);
        }
        if (twoPhase) log_ << "Courant Number max: " << num(co) << "\n";
        return static_cast<double>(co);
    };
    // (solidFoam has no initial adjustment.)
    if (transient_ && !solidFoam_) {
        double CoNum = anyFluid ? courant() : 0;
        double DiNum = solidDiffusionNumber();
        if (adjust && time_->timeIndex() == 0 && (CoNum > small || DiNum > small)) {
            CoNum = std::max(CoNum, small);
            DiNum = std::max(DiNum, small);
            const double dt = time_->deltaT();
            time_->setDeltaT(std::min(std::min(maxCo / CoNum, maxDi / DiNum) * dt, std::min(dt, control.maxDeltaT)));
            log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        }
    }
    long long nSteps = 0;
    while (time_->running()) {
        ++nSteps;
        if (transient_) {
            const double CoNum = anyFluid ? courant() : 0;
            const double DiNum = solidDiffusionNumber();
            if (adjust) {
                const double maxDeltaTFluid = maxCo / (CoNum + small);
                const double deltaTFluid = std::min(std::min(maxDeltaTFluid, 1.0 + 0.1 * maxDeltaTFluid), 1.2);
                const double maxDeltaTSolid = maxDi / (DiNum + small);
                time_->setDeltaT(std::min(std::min(deltaTFluid, maxDeltaTSolid) * time_->deltaT(), control.maxDeltaT));
                log_ << "deltaT = " << num(time_->deltaT()) << "\n";
            }
        } else {
            for (auto& rp : regions_)
                if (rp->fluid) rp->fluid->storePrevIterRho();
        }
        time_->increment();
        // The solids' time step data (the backward ddt reads the time
        // index: v2412 takes backward from the second step of a run, a
        // restart's first step included).
        for (auto& rp : regions_)
            if (rp->solid)
                rp->ctx->registry().setTimeStep(static_cast<double>(time_->deltaT()),
                                                static_cast<double>(time_->deltaT0()), time_->timeIndex(),
                                                time_->timeName());
        for (auto& rp : regions_)
            if (rp->fluid) rp->fluid->regionIncrementTime(time_->deltaT());
        for (auto& rp : regions_)
            if (rp->euler) rp->euler->regionIncrementTime(time_->deltaT());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        if (transient_) {
            for (auto& rp : regions_) {
                if (rp->solid) rp->thermo->storeOldTimes();
            }
        } else {
            for (auto& rp : regions_) {
                if (rp->transientSolid) rp->thermo->storeOldTimes();
            }
        }
        for (auto& rp : regions_)
            if (rp->euler) rp->euler->beginStep();
        for (auto& rp : regions_) {
            rp->firstResiduals.clear();
            rp->performance.clear();
        }
        for (label outer = 0; outer < nOuter; ++outer) {
            const bool finalIter = outer == nOuter - 1;
            for (auto& rp : regions_) {
                if (rp->solid) continue;
                log_ << "\nSolving for fluid region " << rp->name << "\n";
                solveFluid(*rp, outer == 0, finalIter);
            }
            for (auto& rp : regions_) {
                if (!rp->solid) continue;
                // solidFoam: mesh.controlledUpdate() at the first outer
                // corrector (moveMeshOuterCorrectors: every one).
                if (solidFoam_ && rp->moved && (outer == 0 || moveMeshOuterCorrectors_)) moveSolidMesh(*rp, finalIter);
                log_ << "\nSolving for solid region " << rp->name << "\n";
                solveSolid(*rp, finalIter);
            }
            if (implicitEnergy_) {
                // v2412: the energies together, then each fluid's pressure
                // correctors and turbulence.
                solveCoupledEnergy(finalIter);
                for (auto& rp : regions_) {
                    if (rp->solid) continue;
                    log_ << "\nSolving for fluid region " << rp->name << "\n";
                    if (rp->simple) {
                        rp->simple->iteratePressure();
                    } else {
                        rp->pimple->outerCorrectorPressure(finalIter, true);
                        rp->pimple->rhoFromThermo();
                    }
                }
            }
            // Additional loops for the energy only (OpenFOAM loopControl):
            // SIMPLE after each iteration, PIMPLE after the first of more
            // than one outer correctors.
            if (coupling && (!transient_ || (outer == 0 && nOuter > 1))) energyCouplingLoops(*coupling, finalIter);
        }
        // Steady solidFoam: OpenFOAM simpleControl ends the run once every
        // SIMPLE residualControl field is below its tolerance in the first
        // initial residual of this iteration, writing this iteration.
        const bool converged = solidFoam_ && !transient_ && solidSimpleConverged();
        if (converged) time_->forceWrite();
        const bool lastStep = converged || stopWriteNow_ || stopNoWriteNow_ || (stopAtNextWrite_ && time_->writeTime());
        if (time_->writeTime() || stopWriteNow_) write();
        char buf[128];
        std::snprintf(buf, sizeof(buf), "ExecutionTime = %g s  ClockTime = %d s\n\n", cpuSeconds() - cpu0_, 0);
        log_ << buf;
        // Entries nothing read during the first step (misspelt or unsupported
        // keywords in any region's files), as the single-region solvers.
        scanUnreadNotices();
        // Function objects run after the step (OpenFOAM: at the start of the
        // next loop, and once more with end() after the last step).
        for (auto& rp : regions_)
            if (IncompressibleSolver* f = rp->functionSolver()) f->executeFunctionObjects();
        if (solidFunctions_) solidFunctions_->execute();
        if (syncObjects_ && parallel::multiWorld()) fv::syncMappedDatabases();
        if (external_) {
            external_->execute(time_->timeIndex());
            using S = ExternalCoupled::Stop;
            const S stop = external_->stopRequest();
            if (!lastStep) {
                stopWriteNow_ = stop == S::writeNow;
                stopNoWriteNow_ = stop == S::noWriteNow;
                stopAtNextWrite_ = stop == S::nextWrite;
            }
        }
        if (converged) log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
        if (lastStep) break;
    }
    // VELA_PROFILE=2 or 3: per-kernel timing over all regions.
    if (prof::kernelTiming()) {
        mem::synchronize();
        prof::report(log_, nSteps > 0 ? static_cast<double>(nSteps) : 1.0, transient_ ? "step" : "iteration");
        log_ << "\n";
    }
    for (auto& rp : regions_)
        if (IncompressibleSolver* f = rp->functionSolver()) f->endFunctionObjects();
    if (solidFunctions_) solidFunctions_->end();
    if (external_) external_->end();
    log_ << "End\n\n" << std::flush;
    scanUnreadNotices();
    // Notices recorded during the run (a linear-solver fallback, say).
    io::notices().print(std::cerr, io::notices().showAll());
    io::notices().printSummary(log_);
    return 0;
}

// OpenFOAM 13 foamMultiRun with film or compressibleVoF regions: every
// outer corrector runs each stage over all regions in the regionSolvers
// order: prePredictor, momentumPredictor, thermophysicalPredictor (PIMPLE
// nEnergyCorrectors times), pressureCorrector, the transport correctors.
// The time step is the smallest of the regions' maxDeltaT, grown by at most
// 1.2 per step.
int ChtMultiRegionSolver::runFoamMultiRun() {
    std::vector<Region*> order;
    if (const io::Dictionary* rs = case_->control().dict.findDict("regionSolvers"))
        for (const io::Entry* e : rs->entries())
            for (auto& rp : regions_)
                if (rp->name == e->keyword()) order.push_back(rp.get());
    if (order.size() != regions_.size())
        io::refuse("film", "film and compressibleVoF regions outside a foamMultiRun regionSolvers case");
    for (Region* r : order)
        if (!r->solid && !r->film13 && !r->pimple && !r->vof && !(r->simple && filmRegionNames_.empty()) &&
            !(r->euler && r->euler->of13()))
            io::refuse("film", "region " + r->name + ": film regions next to this kind of region are not supported yet");
    // The fluid regions' stages (transient: an outer corrector; steady: an
    // iteration).
    const auto stages = [](Region* r) -> BuoyantSolver* {
        return r->pimple ? static_cast<BuoyantSolver*>(r->pimple.get()) : r->simple.get();
    };
    for (Region* r : order)
        if (r->fluid) r->fluid->keepThermoCp();
    const io::Dictionary* pimple = case_->fvSolution().findDict("PIMPLE");
    // OpenFOAM 13 pimpleMultiRegionControl: the outer loop runs in steady
    // (SIMPLE-mode) cases too.
    const label nOuter = pimple ? std::max<label>(1, pimple->getOrDefault<label>("nOuterCorrectors", 1)) : 1;
    const label nEnergy = pimple ? std::max<label>(1, pimple->getOrDefault<label>("nEnergyCorrectors", 1)) : 1;
    const io::ControlDict& control = case_->control();
    const bool adjust = control.adjustTimeStep && transient_;
    const double maxDeltaT = control.dict.found("maxDeltaT") ? control.maxDeltaT : 1e300;
    const double maxCo = control.dict.getOrDefault<double>("maxCo", 1e300);
    std::vector<scalar> co(order.size(), 0), alphaCo(order.size(), 0);
    const auto courant = [&] {
        for (std::size_t i = 0; i < order.size(); ++i) {
            scalar mean = 0;
            if (order[i]->vof) {
                scalar am = 0;
                order[i]->vof->courantNumbers(mean, co[i], am, alphaCo[i]);
                log_ << order[i]->name << " Courant Number mean: " << num(mean) << " max: " << num(co[i]) << "\n";
                log_ << order[i]->name << " Interface Courant Number mean: " << num(am) << " max: " << num(alphaCo[i])
                     << "\n";
                continue;
            }
            if (order[i]->euler) {
                // (the solver prints its own Courant numbers)
                order[i]->euler->of13RegionCourant(mean, co[i]);
                continue;
            }
            if (order[i]->film13)
                order[i]->film13->courantNumber(mean, co[i]);
            else if (order[i]->fluid)
                order[i]->fluid->courantNumberRho(mean, co[i]);
            else
                continue;
            log_ << order[i]->name << "  Courant Number mean: " << num(mean) << " max: " << num(co[i]) << "\n";
        }
    };
    const auto limit = [&](bool initial) {
        double dt = 1e300;
        for (std::size_t i = 0; i < order.size(); ++i) {
            if (order[i]->vof) {
                // OpenFOAM 13 VoFSolver::maxDeltaT, with the Courant numbers
                // of the solver's construction before the first step.
                if (initial) {
                    scalar m = 0, am = 0;
                    order[i]->vof->courantNumbers(m, co[i], am, alphaCo[i]);
                }
                double d = maxDeltaT;
                if (co[i] > std::numeric_limits<scalar>::epsilon()) d = std::min(d, maxCo / co[i] * time_->deltaT());
                if (alphaCo[i] > std::numeric_limits<scalar>::epsilon())
                    d = std::min(d, control.dict.get<double>("maxAlphaCo") / alphaCo[i] * time_->deltaT());
                dt = std::min(dt, d);
            } else if (order[i]->euler) {
                // multiphaseEuler: its Courant number from the construction
                // (correctCoNum) before the first step.
                if (initial) {
                    scalar m = 0;
                    order[i]->euler->of13RegionCourant(m, co[i]);
                }
                double d = maxDeltaT;
                if (co[i] > std::numeric_limits<scalar>::epsilon()) d = std::min(d, maxCo / co[i] * time_->deltaT());
                dt = std::min(dt, d);
            } else if (order[i]->film13) {
                dt = std::min(dt, order[i]->film13->maxDeltaT(initial ? scalar(0) : co[i]));
            } else if (order[i]->fluid) {
                // OpenFOAM 13 fluidSolver::maxDeltaT (its Courant number is
                // 0 before the first step).
                double d = maxDeltaT;
                if (!initial && co[i] > std::numeric_limits<scalar>::epsilon())
                    d = std::min(d, maxCo / co[i] * time_->deltaT());
                dt = std::min(dt, d);
            } else {
                dt = std::min(dt, maxDeltaT);
            }
        }
        return dt;
    };
    if (adjust && time_->timeIndex() == 0) {
        const double dt = limit(true);
        if (dt < 1e150) time_->setDeltaT(std::min(time_->deltaT(), dt));
    }
    while (resuming_ || time_->running()) {
        if (resuming_) {
            // Rebuilt after a region's mesh swap: the step goes on.
            resuming_ = false;
        } else {
            courant();
            if (adjust) {
                const double dt = limit(false);
                if (dt < 1e150) {
                    time_->setDeltaT(std::min(1.2 * time_->deltaT(), dt));
                    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
                }
            }
            time_->increment();
            for (Region* r : order) {
                if (r->film13) r->film13->regionIncrementTime(time_->deltaT());
                if (r->fluid) r->fluid->regionIncrementTime(time_->deltaT());
                if (r->vof) r->vof->regionIncrementTime(time_->deltaT());
                if (r->euler) r->euler->regionIncrementTime(time_->deltaT());
                if (r->disp) r->disp->regionIncrementTime(time_->deltaT());
            }
            // (OpenFOAM 13 prints the user time unit: CAD for an engine time)
            log_ << "Time = " << time_->timeName() << (case_->userTimeScale() != 1 ? "CAD" : "s") << "\n\n";
            // fluid::preSolve: a region's meshToMesh swap (the solver is rebuilt
            // and continues this step).
            if (swapRegionMeshes()) return 0;
        }
        mem::orderFreeBlocks();
        refreshFilmLinkCaches(nullptr);
        for (Region* r : order) {
            if (r->solid && (transient_ || r->transientSolid)) r->thermo->storeOldTimes();
            if (r->film13) r->film13->beginStep();
            if (r->pimple) r->pimple->beginStep();
            if (r->vof) r->vof->beginStepStage();
            if (r->simple) r->simple->clearSolverRecords();
            if (r->euler) r->euler->beginStep();
            r->firstResiduals.clear();
            r->performance.clear();
        }
        for (label outer = 0; outer < nOuter; ++outer) {
            const bool finalIter = outer == nOuter - 1;
            // foamMultiRun moveMesh: the regions move, then their couples are
            // stitched again on the new points of all of them.
            if (outer == 0 && movingRegions_) moveRegions(finalIter);
            // fvModels.correct(): the clouds evolve once per time step.
            refreshFilmLinkCaches(nullptr);
            for (Region* r : order) {
                if (outer == 0) evolveRegionCloud(*r);
                if (r->euler) r->euler->of13StageModels();
                if (r->film13) r->film13->correctEjection();
                if (outer == 0) correctVoFFilmTransfer(*r);
            }
            for (Region* r : order) {
                refreshVoFFilmTransfer(*r);
                if (r->film13) r->film13->prePredictor();
                if (r->pimple && outer == 0 && !r->pimple->foundationSimpleRho()) r->pimple->solveContinuity();
                if (r->vof) r->vof->prePredictorStage(outer + 1, finalIter);
                if (r->euler) r->euler->of13StagePre(finalIter);
            }
            for (Region* r : order)
                if (BuoyantSolver* f = stages(r)) f->foundationTransportPredict(outer == 0);
            for (Region* r : order) {
                refreshVoFFilmTransfer(*r);
                if (r->film13) r->film13->momentumPredictor(finalIter);
                if (BuoyantSolver* f = stages(r); f && f->foundationFlow())
                    f->foundationMomentum(finalIter && transient_);
                if (r->vof) r->vof->momentumPredictorStage(finalIter);
                if (r->euler) r->euler->of13StageMomentum(finalIter);
            }
            for (label energy = 0; energy < nEnergy; ++energy) {
                for (Region* r : order) {
                    refreshVoFFilmTransfer(*r);
                    if (r->film13)
                        r->film13->thermophysicalPredictor(finalIter);
                    else if (BuoyantSolver* f = stages(r))
                        f->foundationEnergy(finalIter && transient_);
                    else if (r->vof)
                        r->vof->thermophysicalPredictorStage(finalIter);
                    else if (r->euler)
                        r->euler->of13StageEnergy(finalIter);
                    else if (!r->disp || r->disp->thermalStress())
                        solveSolid(*r, finalIter && transient_);
                }
            }
            for (Region* r : order) {
                refreshVoFFilmTransfer(*r);
                if (r->film13) r->film13->pressureCorrector(finalIter);
                if (BuoyantSolver* f = stages(r); f && f->foundationFlow()) {
                    // Steady (SIMPLE mode): no final-iteration settings.
                    f->foundationPressure(finalIter && transient_, finalIter);
                    if (finalIter && r->pimple) f->rhoFromThermo();
                }
                if (r->vof) r->vof->pressureCorrectorStage(finalIter);
                if (r->disp) {
                    // solidDisplacement::pressureCorrector, with the
                    // region's temperature (thermal stress).
                    r->disp->setTemperature(r->thermo->T().internalToHost(), r->thermo->T().boundaryToHost());
                    r->disp->solveRegionDisplacement(finalIter);
                }
            }
            for (Region* r : order)
                if (r->euler) r->euler->of13StagePressure(finalIter);
            for (Region* r : order) {
                if (r->vof) r->vof->transportCorrectorStage(finalIter);
                if (r->euler) r->euler->of13StageTransport(finalIter);
            }
        }
        // Steady: OpenFOAM 13 pimpleMultiRegionControl ends the run once
        // every region's residualControl is met by the first initial
        // residual of each field in this iteration.
        const bool converged = !transient_ && foamMultiRunConverged(order);
        if (converged) time_->forceWrite();
        if (time_->writeTime()) write();
        char buf[128];
        std::snprintf(buf, sizeof(buf), "ExecutionTime = %g s  ClockTime = %d s\n\n", cpuSeconds() - cpu0_, 0);
        log_ << buf;
        // Entries nothing read during the first step (misspelt or unsupported
        // keywords in any region's files), as the single-region solvers.
        scanUnreadNotices();
        for (Region* r : order)
            if (IncompressibleSolver* f = r->functionSolver()) f->executeFunctionObjects();
        if (solidFunctions_) solidFunctions_->execute();
        if (converged) {
            log_ << "\nPIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            break;
        }
    }
    for (Region* r : order)
        if (IncompressibleSolver* f = r->functionSolver()) f->endFunctionObjects();
    if (solidFunctions_) solidFunctions_->end();
    log_ << "End\n\n" << std::flush;
    scanUnreadNotices();
    // Notices recorded during the run (a linear-solver fallback, say).
    io::notices().print(std::cerr, io::notices().showAll());
    io::notices().printSummary(log_);
    return 0;
}

// OpenFOAM simpleControl::criteriaSatisfied for steady solidFoam: each
// SIMPLE residualControl entry that names a solved field is compared with
// that field's first initial residual of the iteration; converged when at
// least one entry was checked and all of them are below.
bool ChtMultiRegionSolver::solidSimpleConverged() const {
    const io::Dictionary* algo = case_->fvSolution().findDict("SIMPLE");
    const io::Dictionary* rc = algo ? algo->findDict("residualControl") : nullptr;
    if (!rc || rc->entries().empty()) return false;
    bool checked = false, achieved = true;
    for (const auto& rp : regions_)
        for (const auto& [field, r0] : rp->firstResiduals) {
            const io::Entry* e = rc->findEntry(field);
            if (!e || !e->isStream()) continue;
            checked = true;
            achieved = achieved && r0 < rc->get<scalar>(field);
        }
    return checked && achieved;
}

// OpenFOAM 13 pimpleMultiRegionControl in SIMPLE mode: each region's
// PIMPLE (or SIMPLE) residualControl entries are compared with the initial
// residual of the field's first solution in this iteration (vectors: the
// largest component). A field not solved is skipped; converged when at
// least one field was checked and all checked fields are below. OpenFOAM 13
// solids solve the internal energy e (Vela names it h).
bool ChtMultiRegionSolver::foamMultiRunConverged(const std::vector<Region*>& order) {
    bool checked = false, achieved = true;
    for (const Region* r : order) {
        const io::Dictionary* solp = r->cs ? &r->cs->fvSolution() : nullptr;
        if (!solp) {
            auto it = regionFvSolution_.find(r->name);
            if (it == regionFvSolution_.end()) {
                io::ParseOptions po;
                po.caseDir = caseDir_;
                const std::string path = caseDir_ + "/system/" + r->name + "/fvSolution";
                it = regionFvSolution_
                         .emplace(r->name, io::fileExists(path) ? io::readDictionary(path, po) : io::Dictionary{})
                         .first;
            }
            solp = &it->second;
        }
        const io::Dictionary& sol = *solp;
        const io::Dictionary* algo = sol.findDict("PIMPLE");
        if (!algo) algo = sol.findDict("SIMPLE");
        const io::Dictionary* rc = algo ? algo->findDict("residualControl") : nullptr;
        if (!rc || rc->entries().empty()) continue;
        std::map<std::string, scalar> res;
        if (r->solid) {
            for (const auto& [field, r0] : r->firstResiduals) res.emplace(field == "h" ? "e" : field, r0);
        } else if (r->fluid && !r->film13 && !r->vof) {
            res = r->fluid->initialResiduals();
        } else {
            return false;  // film and VoF regions: their residuals are not recorded
        }
        for (const auto& [field, r0] : res) {
            const io::Entry* e = rc->findEntry(field);
            if (!e || !e->isStream()) continue;
            checked = true;
            achieved = achieved && r0 < rc->get<scalar>(field);
        }
    }
    return checked && achieved;
}

namespace {

// OpenFOAM wordRes matching of function object names: literal words, or
// regular expressions when quoted in the dictionary.
bool matchesName(const std::vector<std::string>& names, const std::string& n) {
    for (const std::string& w : names) {
        if (w == n) return true;
        try {
            if (std::regex_match(n, std::regex(w))) return true;
        } catch (const std::regex_error&) {
        }
    }
    return false;
}

std::vector<std::string> wordList(const io::Dictionary& d, const std::string& key) {
    return d.found(key) ? d.get<std::vector<std::string>>(key) : std::vector<std::string>{};
}

}  // namespace

// OpenFOAM's loopControl "energyCoupling" (chtMultiRegion(Simple)Foam):
// active while timeStart - deltaT/2 <= t <= timeEnd + deltaT/2; up to
// `iterations` passes solving only the fluid energy (frozen flow) and the
// solids. Before each pass the convergence entries are compared with the
// initial residual of each field's FIRST solution in this time step over
// all regions (all below: onConverged function objects fire and the loop
// stops); onLoop fires every `interval` passes, onEnd when the passes run
// out unconverged. Only externalCoupled acts on these calls.
void ChtMultiRegionSolver::energyCouplingLoops(const io::Dictionary& d, bool finalIter) {
    // OpenFOAM rereads the whole dictionary every step, used or not.
    const std::function<void(const io::Dictionary&)> markAll = [&](const io::Dictionary& x) {
        for (const io::Entry* e : x.entries()) {
            e->markUsed();
            if (e->isDict()) markAll(e->dict());
        }
    };
    markAll(d);
    if (!d.getOrDefault<bool>("enabled", true)) return;
    const double t = time_->value(), half = 0.5 * time_->deltaT();
    if (d.found("timeStart") && !(t >= d.get<double>("timeStart") - half)) return;
    if (d.found("timeEnd") && !(t <= d.get<double>("timeEnd") + half)) return;
    const label total = d.getOrDefault<label>("iterations", 0);
    const label interval = d.getOrDefault<label>("interval", 0);
    const io::Dictionary* conv = d.findDict("convergence");
    const std::vector<std::string> onLoop = wordList(d, "onLoop"), onConverged = wordList(d, "onConverged"),
                                   onEnd = wordList(d, "onEnd");
    const auto fire = [&](const std::vector<std::string>& names) {
        if (external_ && matchesName(names, external_->name())) external_->performCoupling(time_->timeIndex());
    };
    const auto converged = [&] {
        if (!conv || conv->entries().empty()) return false;
        bool checked = false, achieved = true;
        for (const auto& rp : regions_) {
            const std::map<std::string, scalar>& res = rp->fluid ? rp->fluid->initialResiduals() : rp->firstResiduals;
            for (const auto& [field, r0] : res) {
                const double tol = conv->getOrDefault<double>(field, -1);
                if (tol > 0) {
                    checked = true;
                    achieved = achieved && r0 < tol;
                }
            }
        }
        return checked && achieved;
    };
    bool isConverged = false;
    label index = 0;
    while (index < total) {
        ++index;
        isConverged = converged();
        if (isConverged) {
            fire(onConverged);
            return;
        }
        if (interval && index % interval == 0 && !onLoop.empty()) fire(onLoop);
        log_ << "\nenergyCoupling: " << index << '/' << total << "\n";
        for (auto& rp : regions_) {
            if (rp->solid) continue;
            log_ << "\nSolving for fluid region " << rp->name << "\n";
            rp->fluid->solveEnergy(finalIter && transient_);
        }
        for (auto& rp : regions_) {
            if (!rp->solid) continue;
            log_ << "\nSolving for solid region " << rp->name << "\n";
            solveSolid(*rp, finalIter);
        }
        if (implicitEnergy_) {
            solveCoupledEnergy(finalIter);
            for (auto& rp : regions_)
                if (rp->pimple) rp->pimple->rhoFromThermo();
        }
    }
    if (index && !isConverged && !onEnd.empty()) fire(onEnd);
}

// solveFluid.H: steady, one SIMPLE iteration of the region's buoyant
// solver (momentum, energy, p_rgh, turbulence); transient, one outer
// corrector (continuity on the first one, then momentum, energy, the
// pressure correctors and turbulence: v1912 corrects the turbulence on
// every outer corrector, whatever turbOnFinalIterOnly says).
// OpenFOAM 13 foamMultiRun moveMesh with moving regions: fvMesh::move of
// each region; the stitcher connects the regions' non-conformal couples
// once every connected region has moved, on all the new points. Here the
// solid regions take their new points first, the fluid region moves and
// stitches with them, then the solid regions stitch with the moved fluid.
void ChtMultiRegionSolver::intersectCoupling(Region& r, Coupling& c) {
    const auto polyOf = [](const Region& g) -> const PolyMesh& {
        if (g.pimple) return g.pimple->currentPolyMesh();
        if (g.simple) return g.simple->currentPolyMesh();
        if (g.moved) return *g.moved;
        return g.cs->polyMesh();
    };
    Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(c.patch)];
    const Patch& q = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)];
    const PolyMesh& pm = polyOf(r);
    const PolyMesh& qm = polyOf(s);
    // The centres and areas of the poly faces of the two patches (the fv
    // mesh numbers its faces differently with non-conformal couples).
    const auto patchGeometry = [](const PolyMesh& m, const Patch& pp) {
        MeshGeometry g;
        g.faceAreas.resize(static_cast<std::size_t>(m.nFaces()));
        g.faceCentres.resize(static_cast<std::size_t>(m.nFaces()));
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            geom::faceCentreAndArea(m.face(f), m.faceSize(f), m.points.data(), foundationGeometry(),
                                    g.faceCentres[static_cast<std::size_t>(f)],
                                    g.faceAreas[static_cast<std::size_t>(f)]);
        return g;
    };
    const MeshGeometry gp = patchGeometry(pm, pm.patches[static_cast<std::size_t>(c.patch)]);
    const MeshGeometry gq = patchGeometry(qm, qm.patches[static_cast<std::size_t>(c.nbrPatch)]);
    MeshOverlaps o = patchOverlapAreas(pm, gp, pm.patches[static_cast<std::size_t>(c.patch)], qm, gq,
                                       qm.patches[static_cast<std::size_t>(c.nbrPatch)], true);
    if (static_cast<label>(o.offsets.size()) != p.size + 1 ||
        pm.patches[static_cast<std::size_t>(c.patch)].size != p.size ||
        qm.patches[static_cast<std::size_t>(c.nbrPatch)].size != q.size)
        throw std::logic_error("intersectCoupling: patch sizes");
    c.xOffsets = std::move(o.offsets);
    c.xFaces = std::move(o.items);
    c.xAreas = std::move(o.amounts);
}

// A non-conformal couple between regions in a decomposed run: per face of
// this processor's patch, its partner in the neighbour patch's faces of all
// processors (the gathered list); the faces kept for a moving mesh beyond
// the stitched ones take the first face of that list (they have no area).
void ChtMultiRegionSolver::nonConformalGatheredMap(const Region& r, const Coupling& c, std::vector<label>& map) const {
    const Patch& p = r.ctx->patches()[static_cast<std::size_t>(c.patch)];
    const std::vector<label> partners = parallel::nonConformalMappedPartners(r.name, p.name, c.nbrCounts);
    if (static_cast<label>(partners.size()) > p.size)
        throw std::logic_error("region " + r.name + ", patch " + p.name + ": more stitched faces than kept");
    map.assign(static_cast<std::size_t>(p.size), 0);
    std::copy(partners.begin(), partners.end(), map.begin());
}

void ChtMultiRegionSolver::moveRegions(bool finalIter) {
    for (std::size_t i = 0; i < regions_.size(); ++i) {
        Region& r = *regions_[i];
        if (!r.moved) continue;
        r.stepStart = r.moved->points;
        std::vector<Vec3> p = r.motion->points(time_->value());
        r.moved->points.swap(p);
        if (parallel::nRanks() > 1)
            if (const auto ctx = parallel::regionDecomposedNcc(r.name)) parallel::updateDecomposedNccPoints(*ctx, *r.moved);
    }
    label movingFluids = 0;
    for (auto& rp : regions_)
        if (rp->pimple && rp->pimple->meshMoving()) ++movingFluids;
    if (movingFluids > 1) io::refuse("dynamicMesh", "more than one moving fluid region in a foamMultiRun case");
    for (auto& rp : regions_)
        if (rp->pimple) rp->pimple->foundationMoveMesh(finalIter);
    for (std::size_t i = 0; i < regions_.size(); ++i) {
        Region& r = *regions_[i];
        if (!r.solid || !r.restitch || !r.mesh) continue;
        // (a static solid: the mesh it read at the start, not read again)
        const PolyMesh& m = r.moved ? *r.moved : r.cs->polyMesh();
        const NonConformalStitchLayout before = nonConformalStitchLayout(*r.mesh);
        if (parallel::active()) {
            // (decomposed: the processor ghosts as built at the start)
            const MeshGeometry g = computeGeometry(m);
            Couplings cp = buildCouplings(m, g, std::vector<char>(m.patches.size(), 0));
            parallel::addProcessorCouplings(cp, m, g, parallel::processorPatches(m, r.cs->meshExtras()));
            r.mesh->movePoints(m, r.moved ? r.stepStart : m.points, true, &cp);
        } else {
            r.mesh->movePoints(m, r.moved ? r.stepStart : m.points, true);
        }
        remapNonConformalMappedPatchFields(*r.ctx, before, nonConformalStitchLayout(*r.mesh));
        r.ctx->meshMoved();
    }
    // OpenFOAM 13 recomputes the mapping of moved mapped patches.
    for (auto& rp : regions_)
        for (Coupling& c : rp->couplings) {
            if (c.intersection) intersectCoupling(*rp, c);
            if (c.nonConformalGathered) nonConformalGatheredMap(*rp, c, c.nbrFaceHost);
        }
}

void ChtMultiRegionSolver::solveFluid(Region& r, bool firstOuter, bool finalIter) {
    if (r.euler) {
        // solveFluid.H of chtMultiRegionTwoPhaseEulerFoam: fluid.solve(),
        // fluid.correct(), YEqns, UEqns, EEqns, pEqn, correctKinematics and
        // correctTurbulence, with the region's PIMPLE settings.
        r.euler->outerCorrector(finalIter);
        return;
    }
    // solveFluid.H: a frozen flow solves the energy alone (EEqn.H), without
    // continuity, momentum, pressure, turbulence or rho = thermo.rho().
    if (r.frozenFlow) {
        if (r.pimple && firstOuter) r.pimple->beginStep();
        r.fluid->solveEnergy(finalIter && transient_);
        return;
    }
    if (r.simple) {
        if (implicitEnergy_)
            r.simple->iterateBeforePressure();
        else
            r.simple->iterate();
        return;
    }
    BuoyantPimpleSolver& f = *r.pimple;
    if (firstOuter) {
        f.beginStep();
        f.solveContinuity();
    }
    // OpenFOAM 13 (foamMultiRun): alphat from the thermophysical transport's
    // predict() at the start of the iteration (a no-op for v1912 forms).
    f.foundationTransportPredict(firstOuter);
    if (implicitEnergy_) {
        f.outerCorrectorBeforePressure(finalIter);
        return;
    }
    f.outerCorrector(finalIter, true);
    if (finalIter) f.rhoFromThermo();
}

// ------------------------------------------- single-region externalTemperature
struct FoundationExternalTemperatures::Impl {
    BuoyantSolver* fluid = nullptr;
    std::vector<cht_detail::ExternalWall> walls;
    Array<scalar> kappaB;
};

FoundationExternalTemperatures::FoundationExternalTemperatures(BuoyantSolver& fluid) : impl_(std::make_unique<Impl>()) {
    impl_->fluid = &fluid;
    const fv::FvContext& ctx = fluid.context();
    fv::volScalarField& T = fluid.thermo().T();
    for (label patchi = 0; patchi < static_cast<label>(ctx.patches().size()); ++patchi) {
        if (T.patchField(patchi).type() != fv::foundationExternalTemperatureType()) continue;
        const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
        const io::Dictionary& pd = fluid.thermo().Tdata().patches[static_cast<std::size_t>(patchi)].dict;
        const std::string where = "patch " + p.name + ": externalTemperature: ";
        impl_->walls.push_back(readFoundationExternalWall(ctx, pd, patchi, where));
    }
    if (!impl_->walls.empty())
        impl_->kappaB.assign(std::vector<scalar>(static_cast<std::size_t>(ctx.nBoundaryFaces()), 0));
}

FoundationExternalTemperatures::~FoundationExternalTemperatures() = default;

bool FoundationExternalTemperatures::empty() const { return impl_->walls.empty(); }

void FoundationExternalTemperatures::update(double t) {
    BuoyantSolver& f = *impl_->fluid;
    thermo::FluidThermo& th = f.thermo();
    fv::volScalarField& T = th.T();
    const fv::FvContext& ctx = f.context();
    // kappaEff on the boundary, as for a fluid region of foamMultiRun.
    const fv::volScalarField* at = f.alphat();
    if (f.keepsThermoCp())
        storedKappaKernel(ctx.nBoundaryFaces(), th.alpha().boundary().data(), f.thermoCpBoundary().data(),
                          at ? at->boundary().data() : nullptr, impl_->kappaB.data());
    else
        boundaryKappaKernel(ctx.nBoundaryFaces(), th.mixtureView(), th.p().boundary().data(), T.boundary().data(),
                            at ? at->boundary().data() : nullptr, impl_->kappaB.data());
    for (cht_detail::ExternalWall& w : impl_->walls) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(w.patch));
        if (mp.size() == 0) continue;
        const scalar Ta = w.Ta ? static_cast<scalar>(w.Ta->value(t)) : scalar(0);
        scalar q0 = 0;
        if (w.Qfn) q0 += static_cast<scalar>(w.Qfn->value(t)) / w.area;
        if (w.qfn) q0 += static_cast<scalar>(w.qfn->value(t));
        const scalar h = w.hfn ? static_cast<scalar>(w.hfn->value(t)) : scalar(0);
        // qr from the fluid's radiation model (registered once it exists).
        if (w.wantQr && !w.qr) {
            w.qr = ctx.registry().scalarField("qr");
            if (!w.qr)
                io::refuse("externalTemperature", "patch " + ctx.patches()[static_cast<std::size_t>(w.patch)].name +
                                                      ": externalTemperature: qr (no radiation model provides qr)");
        }
        foundationExternalWallKernel(
            mp.size(), mp.start(), ctx.mesh().view(), impl_->kappaB.data(), T.boundary().data(), T.internal().data(),
            w.Qfn || w.qfn, q0, w.qr ? w.qr->boundary().data() : nullptr, w.qrRelaxation, w.qrPrevious.data(),
            w.hfn || w.haveEmissivity, h, w.emissivity, static_cast<scalar>(stefanBoltzmann()), Ta, w.solidRes,
            w.relaxation, mp.refValue().data(), mp.refGrad().data(), mp.valueFraction().data());
        // OpenFOAM writes the relaxed flux (qrPrevious) for a restart.
        if (w.qr) {
            const std::vector<scalar> v = w.qrPrevious.toHost();
            std::ostringstream os;
            os.precision(std::numeric_limits<scalar>::max_digits10);
            bool same = !v.empty();
            for (scalar x : v) same = same && x == v.front();
            if (same) {
                os << "uniform " << v.front();
            } else {
                os << "nonuniform List<scalar> " << v.size() << "(";
                for (std::size_t k = 0; k < v.size(); ++k) os << (k ? " " : "") << v[k];
                os << ")";
            }
            th.TdataMutable().patches[static_cast<std::size_t>(w.patch)].dict.setText("qrPrevious", os.str());
        }
    }
}

namespace {

// Rows of one region's energy equation in the coupled system: the matrix
// diagonal plus every boundary face's internal coefficient, the source
// plus the boundary coefficients of the faces that are not coupled
// implicitly (fvMatrix addBoundaryDiag/addBoundarySource, where implicit
// patches have no global patch).
void implicitRowsKernel(const fv::FvView v, const scalar* diag0, const scalar* source, const scalar* ic,
                        const scalar* bc, const scalar* implicitFace, scalar* d, scalar* b) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar sd = 0, sb = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label fc = v.m.cellFaces[k];
                if (fc < v.m.nInternalFaces) continue;
                const label bf = fc - v.m.nInternalFaces;
                const scalar a = v.boundaryActive[bf];
                sd += a * ic[bf];
                sb += a * (1 - implicitFace[bf]) * bc[bf];
            }
            d[c] = diag0[c] + sd;
            b[c] = source[c] + sb;
        });
}

// The cell of each boundary face.
void boundaryFaceCellsKernel(const FvMeshView m, label nb, label* out) {
    parallel_for(nb, VELA_LAMBDA(label b) { out[b] = m.owner[m.nInternalFaces + b]; });
}

// he(p, T) of a region's thermo on the faces [b0, b0 + n) of its boundary.
void boundaryEnergyKernel(const thermo::FluidThermo::MixtureView& mv, label b0, label n, const scalar* pb,
                          const scalar* Tb, scalar* out) {
    thermo::forThermoFaces(
        mv, b0, n, VELA_LAMBDA(label b, const thermo::ThermoProperties& tp) { out[b - b0] = tp.HE(pb[b], Tb[b]); });
}

// a * b rounded on its own, as the host assembly that these kernels
// replace computed it (nvcc would fuse a * b + c otherwise).
VELA_HD inline double mulRn(double a, double b) {
#if defined(__CUDA_ARCH__)
    return __dmul_rn(a, b);
#else
    return a * b;
#endif
}

// out[idx[k] - off] = v[k], k < n
void scatterKernel(label n, const label* idx, label off, const scalar* v, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[idx[k] - off] = v[k]; });
}

// jump[b0 + k] = hn[idx[k] - off] - hm[k]: the energy jump across a wall.
void jumpKernel(label n, const label* idx, label off, const scalar* hn, const scalar* hm, scalar* jump) {
    parallel_for(n, VELA_LAMBDA(label k) { jump[k] = hn[idx[k] - off] - hm[k]; });
}

// b[c] -= ic[f] * jump[f] over the implicit faces f of cell c, in face
// order (CSR offsets/faces).
void jumpSourceKernel(label nc, const label* offsets, const label* faces, const scalar* ic, const scalar* jump,
                      scalar* b) {
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar v = b[c];
            for (label k = offsets[c]; k < offsets[c + 1]; ++k) v -= mulRn(ic[faces[k]], jump[faces[k]]);
            b[c] = v;
        });
}

// U[dest[e]] = u[e], L[dest[e]] = l[e]
void placeCoeffsKernel(label n, const label* dest, const scalar* u, const scalar* l, scalar* U, scalar* L) {
    parallel_for(
        n, VELA_LAMBDA(label e) {
            U[dest[e]] = u[e];
            L[dest[e]] = l[e];
        });
}

// out[dest[k]] = -ic[face[k]]: a coupling face's coefficient.
void placeWallCoeffsKernel(label n, const label* dest, const label* face, const scalar* ic, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[dest[k]] = -ic[face[k]]; });
}

}  // namespace

namespace {

// The halo of the regions' combined energy matrix: each region's processor
// halo in turn (the same order on every processor), its owned cells at
// cellOffset and its slots at haloOffset of the combined arrays.
class BlockHalo final : public linalg::HaloExchange {
public:
    struct Part {
        std::shared_ptr<const linalg::HaloExchange> exchange;
        label cellOffset, haloOffset;
    };
    explicit BlockHalo(std::vector<Part> parts) : parts_(std::move(parts)) {}
    void update(const scalar* x, scalar* halo) const override {
        for (const Part& p : parts_) p.exchange->update(x + p.cellOffset, halo + p.haloOffset);
    }

private:
    std::vector<Part> parts_;
};

}  // namespace

void ChtMultiRegionSolver::setUpImplicitEnergy() {
    for (const auto& rp : regions_)
        for (const Coupling& c : rp->couplings) implicitEnergy_ = implicitEnergy_ || c.implicit;
    bool coupledField = false;
    case_->fvSolution().readIfPresent("coupledEnergyField", coupledField);
    implicitEnergy_ = implicitEnergy_ || coupledField;
    if (!implicitEnergy_) return;
    if (solidFoam_) io::refuse("coupledTemperature", "useImplicit coupled walls in solidFoam");
    for (const auto& rp : regions_)
        if (rp->frozenFlow)
            io::refuse("frozenFlow", "region " + rp->name + ": frozenFlow with useImplicit coupled walls");
    for (const auto& rp : regions_) {
        Region& r = *rp;
        if (r.euler || r.film13)
            io::refuse("coupledTemperature", "region " + r.name + ": implicitly coupled energies with " +
                                                 (r.euler ? "two-phase Euler" : "film") + " regions");
        for (const Coupling& c : r.couplings) {
            if (!c.implicit) continue;
            const std::string where =
                "region " + r.name + ", patch " + r.ctx->patches()[static_cast<std::size_t>(c.patch)].name + ": ";
            Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
            if (&s == &r) io::refuse("coupledTemperature", where + "useImplicit true within one region");
            const Coupling* back = nullptr;
            for (const Coupling& d : s.couplings)
                if (d.patch == c.nbrPatch) back = &d;
            if (!back || !back->implicit)
                io::refuse("coupledTemperature", where + "useImplicit true on one side of the coupled wall only");
            // One neighbour face per face, each way (conformal walls).
            const label myStart = r.ctx->patches()[static_cast<std::size_t>(c.patch)].start;
            const label nbStart = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)].start;
            const std::vector<label> fwd = c.nbrFace.toHost(), bwd = back->nbrFace.toHost();
            for (std::size_t k = 0; k < fwd.size(); ++k) {
                const label k2 = fwd[k] - nbStart;
                if (k2 < 0 || k2 >= static_cast<label>(bwd.size()) ||
                    bwd[static_cast<std::size_t>(k2)] != myStart + static_cast<label>(k))
                    io::refuse("coupledTemperature",
                               where + "useImplicit true on walls whose faces do not match one to one");
            }
        }
        if (r.fluid)
            r.fluid->setEnergySink([this, rr = &r](fv::fvScalarMatrix&& E) {
                EnergyBlock b;
                b.region = rr;
                b.E = std::make_unique<fv::fvScalarMatrix>(std::move(E));
                energyBlocks_.push_back(std::move(b));
            });
    }
}

// fvMatrix<scalar>::solveSegregated of v2412's assembled matrix: the
// regions' cells one after the other (in the order the equations were
// added: fluids, then solids), their faces, then one face per pair of
// implicitly coupled wall faces. Such a face's coefficient in the row of
// either cell is minus that side's internal coefficient (mixedEnergy
// manipulateMatrix), whose diagonal keeps it; its boundary coefficient is
// replaced by the energy jump -internalCoeff*(he_nbr(Tw) - he(Tw))
// (turbulentTemperatureRadCoupledMixed source()). The solver settings are
// those of the first equation's field (not the Final ones).
// The fixed part of the coupled energy assembly: per block the boundary
// face cells, the implicit-face mask, where each matrix coefficient goes in
// the assembled (sorted) face order and the implicit faces of each cell;
// per coupling face pair its cells and where its two coefficients come from.
struct ChtMultiRegionSolver::EnergyMaps {
    struct Block {
        const fv::FvContext* ctx = nullptr;
        label nb = 0;
        std::vector<label> faceCellHost;
        Array<label> faceCell;
        Array<scalar> mask;              // 1 on implicit faces
        Array<label> dest;               // matrix coefficient -> assembled slot
        Array<label> jumpOff, jumpFace;  // per cell: its implicit faces
        // coupling faces whose upper/lower coefficient is -ic of this block
        std::vector<label> upSlot, loSlot;  // before sorting
        Array<label> upDest, upFace, loDest, loFace;
        label nUp = 0, nLo = 0;
    };
    struct Pair {
        label l, u;
    };
    std::vector<Block> blocks;
    std::vector<Pair> pairs;
    // key: the couplings' face maps
    std::vector<std::pair<const label*, label>> nbrFaces;
    const linalg::LduAddressing* addr = nullptr;
};

void ChtMultiRegionSolver::solveCoupledEnergy(bool finalIter) {
    std::vector<EnergyBlock> blocks = std::move(energyBlocks_);
    energyBlocks_.clear();
    if (blocks.empty()) return;
    const std::size_t nB = blocks.size();
    std::vector<label> cellOff(nB + 1, 0), faceOff(nB + 1, 0), ifcOff(nB + 1, 0);
    std::vector<int> blockOf(regions_.size(), -1);
    for (std::size_t i = 0; i < nB; ++i) {
        const fv::FvContext& ctx = blocks[i].E->context();
        const linalg::LduAddressing& a = blocks[i].E->ldu().addressing();
        cellOff[i + 1] = cellOff[i] + ctx.nCells();
        faceOff[i + 1] = faceOff[i] + a.nFaces();
        ifcOff[i + 1] = ifcOff[i] + a.interfaces().nCoeffs;
        for (std::size_t k = 0; k < regions_.size(); ++k)
            if (regions_[k].get() == blocks[i].region) blockOf[k] = static_cast<int>(i);
    }
    // The fixed maps: made again when a block's mesh or a coupling's face
    // map changes.
    std::vector<std::pair<const label*, label>> nbrFaces;
    for (std::size_t i = 0; i < nB; ++i)
        for (const Coupling& c : blocks[i].region->couplings)
            if (c.implicit) nbrFaces.emplace_back(c.nbrFace.data(), c.nbrFace.size());
    bool fresh = !energyMaps_ || energyMaps_->blocks.size() != nB || energyMaps_->nbrFaces != nbrFaces;
    for (std::size_t i = 0; !fresh && i < nB; ++i)
        fresh = energyMaps_->blocks[i].ctx != &blocks[i].E->context() ||
                energyMaps_->blocks[i].nb != blocks[i].E->context().nBoundaryFaces();
    if (fresh) {
        auto maps = std::make_shared<EnergyMaps>();
        maps->nbrFaces = nbrFaces;
        maps->blocks.resize(nB);
        std::vector<std::vector<scalar>> implicitFace(nB);
        for (std::size_t i = 0; i < nB; ++i) {
            Region& r = *blocks[i].region;
            const fv::FvContext& ctx = blocks[i].E->context();
            EnergyMaps::Block& mb = maps->blocks[i];
            mb.ctx = &ctx;
            mb.nb = ctx.nBoundaryFaces();
            const label nIn = ctx.nInternalFaces();
            implicitFace[i].assign(static_cast<std::size_t>(mb.nb), 0);
            for (const Coupling& c : r.couplings) {
                if (!c.implicit) continue;
                const Patch& p = r.ctx->patches()[static_cast<std::size_t>(c.patch)];
                for (label k = 0; k < p.size; ++k) implicitFace[i][static_cast<std::size_t>(p.start - nIn + k)] = 1;
            }
            mb.mask.assign(implicitFace[i]);
            mb.faceCell = Array<label>(mb.nb);
            boundaryFaceCellsKernel(ctx.mesh().view(), mb.nb, mb.faceCell.data());
            mb.faceCellHost = mb.faceCell.toHost();
            // implicit faces of each cell, in face order
            const label nc = ctx.nCells();
            std::vector<label> off(static_cast<std::size_t>(nc) + 1, 0), faces;
            for (label bf = 0; bf < mb.nb; ++bf)
                if (implicitFace[i][static_cast<std::size_t>(bf)] != 0)
                    ++off[static_cast<std::size_t>(mb.faceCellHost[static_cast<std::size_t>(bf)]) + 1];
            for (label c = 0; c < nc; ++c) off[static_cast<std::size_t>(c) + 1] += off[static_cast<std::size_t>(c)];
            faces.resize(static_cast<std::size_t>(off.back()));
            std::vector<label> fill(off.begin(), off.end() - 1);
            for (label bf = 0; bf < mb.nb; ++bf)
                if (implicitFace[i][static_cast<std::size_t>(bf)] != 0)
                    faces[static_cast<std::size_t>(
                        fill[static_cast<std::size_t>(mb.faceCellHost[static_cast<std::size_t>(bf)])]++)] = bf;
            mb.jumpOff.assign(off);
            mb.jumpFace.assign(faces);
        }
        // Coupling faces: one per pair, made from the side in the earlier block.
        std::vector<std::vector<label>> upDest(nB), upFace(nB), loDest(nB), loFace(nB);
        for (std::size_t i = 0; i < nB; ++i) {
            Region& r = *blocks[i].region;
            const label nIn = blocks[i].E->context().nInternalFaces();
            for (const Coupling& c : r.couplings) {
                if (!c.implicit) continue;
                const int j = blockOf[static_cast<std::size_t>(c.nbrRegion)];
                if (j < 0) throw std::logic_error("solveCoupledEnergy: a coupled region added no energy equation");
                if (static_cast<std::size_t>(j) < i) continue;
                const std::size_t ju = static_cast<std::size_t>(j);
                Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
                const label nbIn = s.ctx->nInternalFaces();
                const Patch& p = r.ctx->patches()[static_cast<std::size_t>(c.patch)];
                const std::vector<label> nf = c.nbrFace.toHost();
                for (label k = 0; k < p.size; ++k) {
                    const label bm = p.start - nIn + k;
                    const label bn = nf[static_cast<std::size_t>(k)] - nbIn;
                    const label cm = cellOff[i] + maps->blocks[i].faceCellHost[static_cast<std::size_t>(bm)];
                    const label cn = cellOff[ju] + maps->blocks[ju].faceCellHost[static_cast<std::size_t>(bn)];
                    // its slot (before sorting): faceOff[nB] + pair index
                    const label slot = static_cast<label>(maps->pairs.size());
                    if (cm < cn) {
                        maps->pairs.push_back({cm, cn});
                        upDest[i].push_back(slot), upFace[i].push_back(bm);
                        loDest[ju].push_back(slot), loFace[ju].push_back(bn);
                    } else {
                        maps->pairs.push_back({cn, cm});
                        upDest[ju].push_back(slot), upFace[ju].push_back(bn);
                        loDest[i].push_back(slot), loFace[i].push_back(bm);
                    }
                }
            }
        }
        for (std::size_t i = 0; i < nB; ++i) {
            EnergyMaps::Block& mb = maps->blocks[i];
            for (auto* v : {&upDest[i], &loDest[i]})
                for (label& d : *v) d += faceOff[nB];
            mb.nUp = static_cast<label>(upDest[i].size());
            mb.nLo = static_cast<label>(loDest[i].size());
            mb.upSlot = upDest[i];
            mb.loSlot = loDest[i];
            mb.upFace.assign(upFace[i]);
            mb.loFace.assign(loFace[i]);
        }
        energyMaps_ = std::move(maps);
    }
    EnergyMaps& maps = *energyMaps_;
    const std::vector<EnergyMaps::Pair>& pairs = maps.pairs;
    const label nCells = cellOff[nB], nFaces = faceOff[nB] + static_cast<label>(pairs.size());
    // Decomposed runs: each block's processor halo, one after the other.
    std::vector<label> haloOff(nB + 1, 0);
    for (std::size_t i = 0; i < nB; ++i) haloOff[i + 1] = haloOff[i] + blocks[i].E->ldu().addressing().nHalo();
    if (!energyAddr_ || energyAddr_->nCells() != nCells || energyAddr_->nFaces() != nFaces) {
        std::vector<label> lo, up;
        lo.reserve(static_cast<std::size_t>(nFaces));
        up.reserve(static_cast<std::size_t>(nFaces));
        linalg::InterfaceAddressing ifc;
        for (std::size_t i = 0; i < nB; ++i) {
            const linalg::LduAddressing& a = blocks[i].E->ldu().addressing();
            for (label f = 0; f < a.nFaces(); ++f) {
                lo.push_back(cellOff[i] + a.hostLower()[static_cast<std::size_t>(f)]);
                up.push_back(cellOff[i] + a.hostUpper()[static_cast<std::size_t>(f)]);
            }
            const linalg::InterfaceAddressing& ri = a.interfaces();
            if (ri.empty()) continue;
            const label nci = cellOff[i + 1] - cellOff[i];
            for (std::size_t e = 0; e < ri.row.size(); ++e) {
                ifc.row.push_back(cellOff[i] + ri.row[e]);
                // halo columns (processor faces): this block's slots of the
                // combined halo, after all the cells
                ifc.col.push_back(ri.col[e] < nci ? cellOff[i] + ri.col[e] : nCells + haloOff[i] + (ri.col[e] - nci));
                ifc.coeff.push_back(ifcOff[i] + ri.coeff[e]);
                if (!ri.weight.empty() || !ifc.weight.empty()) {
                    ifc.weight.resize(ifc.row.size() - 1, 1);
                    ifc.weight.push_back(ri.weight.empty() ? scalar(1) : ri.weight[e]);
                }
                if (!ri.diagShare.empty() || !ifc.diagShare.empty()) {
                    ifc.diagShare.resize(ifc.row.size() - 1, 1);
                    ifc.diagShare.push_back(ri.diagShare.empty() ? (ri.weight.empty() ? scalar(1) : ri.weight[e])
                                                                 : ri.diagShare[e]);
                }
            }
        }
        if (!ifc.weight.empty()) ifc.weight.resize(ifc.row.size(), 1);
        if (!ifc.diagShare.empty()) ifc.diagShare.resize(ifc.row.size(), 1);
        ifc.nCoeffs = ifcOff[nB];
        for (const EnergyMaps::Pair& pr : pairs) {
            lo.push_back(pr.l);
            up.push_back(pr.u);
        }
        // lduPrimitiveMeshAssembly sorts the faces in upper-triangular order
        // (by lower cell, then upper cell), which the preconditioners see.
        std::vector<label>& order = energyFaceOrder_;
        order.resize(lo.size());
        for (std::size_t k = 0; k < order.size(); ++k) order[k] = static_cast<label>(k);
        std::stable_sort(order.begin(), order.end(), [&](label a, label b) {
            const std::size_t i = static_cast<std::size_t>(a), j = static_cast<std::size_t>(b);
            return lo[i] != lo[j] ? lo[i] < lo[j] : up[i] < up[j];
        });
        std::vector<label> slo(lo.size()), sup(up.size());
        for (std::size_t k = 0; k < order.size(); ++k) {
            slo[k] = lo[static_cast<std::size_t>(order[k])];
            sup[k] = up[static_cast<std::size_t>(order[k])];
        }
        energyAddr_.reset();  // the solver's cached hierarchies refer to it
        energySolver_.reset();
        maps.addr = nullptr;
        energyAddr_ = std::make_unique<linalg::LduAddressing>(nCells, slo, sup, std::move(ifc));
        if (haloOff[nB] > 0) {
            std::vector<BlockHalo::Part> parts;
            for (std::size_t i = 0; i < nB; ++i) {
                const linalg::LduAddressing& a = blocks[i].E->ldu().addressing();
                if (a.nHalo() == 0) continue;
                if (!a.haloExchange())
                    throw std::logic_error("solveCoupledEnergy: a region's matrix has halo columns but no exchange");
                parts.push_back({a.haloExchange(), cellOff[i], haloOff[i]});
            }
            energyAddr_->setHaloExchange(std::make_shared<BlockHalo>(std::move(parts)));
        }
    }
    if (maps.addr != energyAddr_.get()) {
        // where each block coefficient (faces, then interfaces) and each
        // coupling face goes once sorted
        std::vector<label> inv(static_cast<std::size_t>(energyAddr_->nCoeffs()));
        for (std::size_t k = 0; k < inv.size(); ++k) inv[k] = static_cast<label>(k);
        for (std::size_t k = 0; k < energyFaceOrder_.size(); ++k)
            inv[static_cast<std::size_t>(energyFaceOrder_[k])] = static_cast<label>(k);
        for (std::size_t i = 0; i < nB; ++i) {
            const label nf = faceOff[i + 1] - faceOff[i], ni = ifcOff[i + 1] - ifcOff[i];
            std::vector<label> dest(static_cast<std::size_t>(nf + ni));
            for (label f = 0; f < nf; ++f)
                dest[static_cast<std::size_t>(f)] = inv[static_cast<std::size_t>(faceOff[i] + f)];
            for (label e = 0; e < ni; ++e)
                dest[static_cast<std::size_t>(nf + e)] = inv[static_cast<std::size_t>(nFaces + ifcOff[i] + e)];
            maps.blocks[i].dest.assign(dest);
            EnergyMaps::Block& mb = maps.blocks[i];
            std::vector<label> up(mb.upSlot), lo(mb.loSlot);
            for (label& v : up) v = inv[static_cast<std::size_t>(v)];
            for (label& v : lo) v = inv[static_cast<std::size_t>(v)];
            mb.upDest.assign(up);
            mb.loDest.assign(lo);
        }
        maps.addr = energyAddr_.get();
    }
    // The assembled system, on the device.
    linalg::LduMatrix A(*energyAddr_);
    Array<scalar> x(nCells), b(nCells);
    for (std::size_t i = 0; i < nB; ++i) {
        Region& r = *blocks[i].region;
        fv::fvScalarMatrix& E = *blocks[i].E;
        const fv::FvContext& ctx = E.context();
        EnergyMaps::Block& mb = maps.blocks[i];
        const label nIn = ctx.nInternalFaces();
        // the energy jump on implicit faces: he of the neighbour minus he of
        // this side, both at this side's wall T (as it was before the
        // update of the assembly)
        Array<scalar> jump(mb.nb);
        linalg::fill(jump.span(), 0);
        for (const Coupling& c : r.couplings) {
            if (!c.implicit) continue;
            const Patch& p = r.ctx->patches()[static_cast<std::size_t>(c.patch)];
            const label b0 = p.start - nIn;
            Array<scalar> TbD = r.thermo->T().boundary().clone(), hMe(p.size);
            if (c.TpPrev.size() == p.size && p.size > 0)
                mem::copyBackendToBackend(TbD.data() + b0, c.TpPrev.data(),
                                          sizeof(scalar) * static_cast<std::size_t>(p.size));
            boundaryEnergyKernel(r.thermo->mixtureView(), b0, p.size, r.p->boundary().data(), TbD.data(), hMe.data());
            Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
            const Patch& q = s.ctx->patches()[static_cast<std::size_t>(c.nbrPatch)];
            const label nbIn = s.ctx->nInternalFaces(), q0 = q.start - nbIn;
            Array<scalar> TonNbrD = s.temperature().boundary().clone(), hNb(q.size);
            scatterKernel(p.size, c.nbrFace.data(), nbIn, TbD.data() + b0, TonNbrD.data());
            boundaryEnergyKernel(s.thermo->mixtureView(), q0, q.size, s.p->boundary().data(), TonNbrD.data(),
                                 hNb.data());
            jumpKernel(p.size, c.nbrFace.data(), nbIn + q0, hNb.data(), hMe.data(), jump.data() + b0);
        }
        const linalg::LduMatrix& Ai = std::as_const(E).ldu();
        implicitRowsKernel(ctx.view(), Ai.diag().data(), E.source().data(), E.internalCoeffs().data(),
                           E.boundaryCoeffs().data(), mb.mask.data(), A.diag().data() + cellOff[i],
                           b.data() + cellOff[i]);
        jumpSourceKernel(ctx.nCells(), mb.jumpOff.data(), mb.jumpFace.data(), E.internalCoeffs().data(), jump.data(),
                         b.data() + cellOff[i]);
        placeCoeffsKernel(mb.dest.size(), mb.dest.data(), Ai.upper().data(), Ai.lower().data(), A.upper().data(),
                          A.lower().data());
        placeWallCoeffsKernel(mb.nUp, mb.upDest.data(), mb.upFace.data(), E.internalCoeffs().data(), A.upper().data());
        placeWallCoeffsKernel(mb.nLo, mb.loDest.data(), mb.loFace.data(), E.internalCoeffs().data(), A.lower().data());
        if (ctx.nCells() > 0)
            mem::copyBackendToBackend(x.data() + cellOff[i], E.psi().internal().data(),
                                      sizeof(scalar) * static_cast<std::size_t>(ctx.nCells()));
    }
    Region& r0 = *blocks[0].region;
    const std::string name = blocks[0].E->psi().name();
    if (!energySolver_) {
        linalg::LinearSolver& own = r0.fluid ? r0.fluid->linearSolver(name) : r0.linearSolver(name);
        energySolver_ = linalg::makeSolver(own.controls());
    }
    if (haloOff[nB] > 0 &&
        (energySolver_->controls().solver == "GAMG" || energySolver_->controls().preconditioner == "GAMG"))
        io::refuse("coupledTemperature",
                   "GAMG for the coupled energy solve of useImplicit walls in decomposed runs (PCG and PBiCGStab "
                   "are supported)");
    if (energySolver_->controls().maxIter == 0) {
        // fvMatrix::solveSegregatedOrCoupled: no solution at all.
        for (std::size_t i = 0; i < nB; ++i)
            if (Region& r = *blocks[i].region; r.fluid) r.fluid->finishEnergy(finalIter);
        for (std::size_t i = 0; i < nB; ++i) {
            Region& r = *blocks[i].region;
            if (!r.solid) continue;
            r.options->correct(r.thermo->he());
            correctSolidThermo(r);
        }
        return;
    }
    linalg::SolverPerformance perf = energySolver_->solve(A, x.span(), b.cspan());
    perf.fieldName = name;
    perf.requireFinite();
    log_ << "\nSolving energy coupled regions \n";
    log_ << perf.str(std::max(1, case_->control().writePrecision)) << "\n";
    for (std::size_t i = 0; i < nB; ++i) {
        fv::volScalarField& he = blocks[i].E->psi();
        const label nc = cellOff[i + 1] - cellOff[i];
        // (the internal array also holds the ghost cells of coupled patches)
        if (nc > 0)
            mem::copyBackendToBackend(he.internal().data(), x.data() + cellOff[i],
                                      sizeof(scalar) * static_cast<std::size_t>(nc));
        he.correctBoundaryConditions();
        if (blocks[i].region->solid) {
            blocks[i].region->firstResiduals.emplace(he.name(), perf.initialResidual);
            linalg::SolverPerformance p = perf;
            p.fieldName = he.name();
            recordSolidPerformance(*blocks[i].region, p);
        }
    }
    // correctThermos.H: the fluids, then the solids.
    for (std::size_t i = 0; i < nB; ++i)
        if (Region& r = *blocks[i].region; r.fluid) r.fluid->finishEnergy(finalIter);
    for (std::size_t i = 0; i < nB; ++i) {
        Region& r = *blocks[i].region;
        if (!r.solid) continue;
        r.options->correct(r.thermo->he());
        correctSolidThermo(r);
    }
}

}  // namespace vela::solvers
