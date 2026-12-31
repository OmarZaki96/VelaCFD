// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// RAS eddy-viscosity models (OpenFOAM incompressible RASModels) and the
// standard wall functions they use.

#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/momentum_transport.hpp"

namespace vela::io {
bool foundationDialect();
}  // namespace vela::io

namespace vela::models {
// The default kMin, epsilonMin and omegaMin of a RAS model: v1912's SMALL
// (1e-15), OpenFOAM 13's small (machine epsilon).
inline scalar rasMinDefault() {
    return io::foundationDialect() && sizeof(scalar) == 8 ? scalar(2.2204460492503131e-16) : scalar(1e-15);
}
}  // namespace vela::models

namespace vela::models {

// Wall-function data for the wall patches of a mesh, built once at
// start-up on the host and kept on the device.
struct WallData {
    // The distances are OpenFOAM 13's (foundationNearWallDistance).
    bool of13 = false;
    // Near-wall distance of every boundary face of a wall patch (OpenFOAM
    // nearWallDist: smallest distance from the face cell's centre to the
    // point-connected faces of the patch); 0 elsewhere. [nBoundaryFaces]
    Array<scalar> y;
    // Boundary faces with an epsilon/omega wall function, grouped by cell:
    // wallCells[i] owns faces wallFaces[wallOffsets[i] .. wallOffsets[i+1]),
    // as boundary-face indices. Each face's corner weight is
    // 1/(number of such faces of its cell).
    Array<label> wallCells, wallOffsets, wallFaces;
    label nWallCells = 0;
    // 1 for cells in wallCells and for the face cells of fixedInternalValue
    // patches, else 0 (fvMatrix::setValues mask). [nCells]
    Array<scalar> wallCellMask;
    // Number of cells with mask 1 (the matrix is manipulated only if > 0).
    label nMaskedCells = 0;
    // Face cells of the fixedInternalValue patches (host; kept in the mask
    // when the ACMI weights change).
    std::vector<label> fixedInternalCells;
    // Weight of each boundary face's wall function, empty when all are 1:
    // the nonOverlapPatch of a cyclicACMI only acts where it is not
    // overlapped (1 - mask; OpenFOAM's updateWeightedCoeffs and weighted
    // manipulateMatrix). [nBoundaryFaces]
    Array<scalar> faceWeight;
    // 1 on the faces of epsilonWallFunction patches with lowReCorrection
    // (below yPlusLam: epsilon = 2 k nu/y^2, G = 0), empty when no patch
    // has it. [nBoundaryFaces]
    Array<scalar> lowRe;
    // OpenFOAM v2412 epsilon/omega wall-function blender (WallBlender) and
    // its exponent n of each boundary face, empty when every face is
    // stepwise (or not v2412). [nBoundaryFaces]
    Array<label> blender;
    Array<scalar> blendN;
    // Surface roughness z0 of each boundary face of an OpenFOAM v2412
    // atmEpsilonWallFunction/atmOmegaWallFunction patch (y + z0 in their
    // laws), empty when there is none. [nBoundaryFaces]
    Array<scalar> z0;
    // OpenFOAM 13 on stitched (non-conformal) meshes: the fraction of each
    // wall cell that its wall functions constrain, from its wall faces'
    // stitched (fv) and original (poly) areas, max((fv/poly - 0.1)/0.9, 0).
    // Empty when the mesh is not stitched (all fractions 1). [nWallCells]
    Array<scalar> cellFraction;
    // The same per cell (1 for fixedInternalValue cells, 0 elsewhere), and
    // the wall functions' values of the wall cells, for the fractional
    // fvMatrix::setValues. [nCells]
    Array<scalar> fractionMask;
    mutable Array<scalar> wallCellValue;
    // The patches with wall functions (makeWallData), for the faces of
    // couples between regions, which the poly mesh does not have.
    std::vector<bool> wallFunctionPatches;
};

// Sets the fractions above when `fvMesh` is stitched (else leaves them
// empty). Call after makeWallData.
// (wallDistance: also the wall distances across the stitched faces, at
// construction; a moved mesh sets them itself)
void setFoundationWallFractions(WallData& w, const PolyMesh& mesh, const FvMesh& fvMesh, bool wallDistance = true);

// OpenFOAM's wall functions (epsilon/omegaWallFunction::tolerance_): a
// weighted face only acts above this weight.
constexpr scalar wallFunctionWeightTolerance = 1e-5;

// Recomputes the cyclicACMI nonOverlapPatch weights (faceWeight) and the
// constrained-cell mask of `w` from the (moved) mesh.
void updateAcmiWallWeights(WallData& w, const PolyMesh& mesh);

// The wall-function values of a cell from the values v0, g0 accumulated
// over its wall faces (corner-weighted) and its current values v, g: faces
// of weight 1 set them, weighted faces (cyclicACMI nonOverlapPatch) blend
// them in face order, as OpenFOAM's updateCoeffs / updateWeightedCoeffs in
// patch order.
VELA_HD inline void applyWallFaceWeights(const scalar* faceWeight, const label* faces, label j0, label j1, scalar v0,
                                         scalar g0, scalar& v, scalar& g) {
    if (!faceWeight) {
        v = v0;
        g = g0;
        return;
    }
    for (label j = j0; j < j1; ++j) {
        const scalar w = faceWeight[faces[j]];
        if (w == scalar(1)) {
            v = v0;
            g = g0;
        } else if (wallFunctionWeightTolerance < w) {
            g = (scalar(1) - w) * g + w * g0;
            v = (scalar(1) - w) * v + w * v0;
        }
    }
}

// Near-wall distance of every boundary face (host), as OpenFOAM
// nearWallDist; 0 on faces of non-wall patches. [nBoundaryFaces]
std::vector<scalar> nearWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres);
// OpenFOAM 13's nearWallDist: the cell's distance to the nearest wall-face
// polygon of any wall patch, from a two-layer wall-face wave (the same on
// each of the cell's wall faces; v1912 measures each face within its own
// patch).
// ncc: the couplings of an OpenFOAM 13 non-conformal mesh, whose stitched
// faces the wall-face wave crosses as OpenFOAM 13's fv wave does.
std::vector<scalar> foundationNearWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                                               const Couplings* ncc = nullptr);

// Builds the wall-function data. wallFunctionPatch[i] marks the patches
// whose cells get epsilon/omega wall-function values.
// fixedInternalPatch: patches whose face cells are only held at their
// current values (OpenFOAM fixedInternalValue: matrix.setValues in
// boundaryManipulate), without a wall function.
// of13: the wall distance as OpenFOAM 13 (foundationNearWallDistance).
WallData makeWallData(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                      const std::vector<bool>& wallFunctionPatch, const std::vector<bool>& fixedInternalPatch = {},
                      bool of13 = false);

// Patches of a field file whose condition is fixedInternalValue.
std::vector<bool> fixedInternalValuePatches(const io::FieldData& data);

// Distance from each cell centre and boundary face centre to the nearest
// wall (patches of type wall), as OpenFOAM wallDist with the meshWave method
// and correctWalls: a face-cell wave of the nearest wall-face centre, with
// (if correctWalls) exact distances for the cells that share a face or a
// point with a wall.
// Boundary values include OpenFOAM's +SMALL (so wall faces are not 0).
// geom is in PolyMesh numbering (computeGeometry(mesh), not
// FvMesh::hostGeometry, whose faces are renumbered when there are coupled
// patches). With couplings (from buildCouplings), the wave crosses cyclic
// patches like OpenFOAM's FaceCellWave, carrying the wall point through the
// patch transform.
// The step that creates a field's old level: OpenFOAM copies the field at
// its first oldTime() call (in the equation's ddt), after the wall function
// has set the wall cells, so the old level (written as <name>_0) holds the
// wall-cell values. Copies them into the fresh old level (once).
void freshOldTimeWallCells(fv::volScalarField& f, const WallData& w);

struct WallDistance {
    std::vector<scalar> cells;          // [nCells]
    std::vector<scalar> boundary;       // [nBoundaryFaces]
    std::vector<Vec3> normals;          // [nCells] unit normal of the nearest wall face (if requested)
    std::vector<Vec3> boundaryNormals;  // [nBoundaryFaces] the same for boundary faces (if requested)
    std::vector<scalar> data;           // [nCells] wallData of the nearest wall face (if given)
    std::vector<scalar> faces;          // [nFaces] the wave's face distances (no SMALL, no wall
                                        // correction; GREAT where unreached)
};
// withNormals: also carry the wall-face normals (OpenFOAM wallDist n).
// wallData (per boundary face; read on wall faces): a scalar carried with
// the wall point, and yPlusCutOff > 0 stops the wave where distance/data
// exceeds it (OpenFOAM wallDistData<wallPointYPlus>, used by vanDriest).
// Extra wall seeds (OpenFOAM 13/14 non-conformal wall faces, e.g. of a
// nonConformalMappedWall): fv faces that are pieces of boundary poly face
// `face`, with their own centre and area. They seed the waves after the
// wall patches' own faces, in this order; the wallFace correction measures
// to the polygon of `face`, fanned about `polyCentre`.
struct ExtraWallSeeds {
    std::vector<label> face;
    std::vector<Vec3> centre, area;
    // Poly faces whose own (fv) face centre differs from the poly centre
    // (the stitch changed them), and that poly centre.
    std::vector<label> changedFace;
    std::vector<Vec3> polyCentre;
    bool empty() const { return face.empty(); }
};
WallDistance meshWaveWallDistance(const PolyMesh& mesh, const MeshGeometry& geom, bool correctWalls = true,
                                  const Couplings* couplings = nullptr, bool withNormals = false,
                                  const std::vector<scalar>* wallData = nullptr, scalar yPlusCutOff = 0,
                                  const std::vector<char>* skipWallFaces = nullptr, const Vec3* direction = nullptr,
                                  const ExtraWallSeeds* extraSeeds = nullptr);

// OpenFOAM v2412's exactDistance wall distance (serial): each cell centre's
// distance to the nearest point of the triangulated wall faces (cells);
// wall faces SMALL, other boundary faces their cell's value (coupled faces
// are left for the caller to evaluate). Not in single-precision builds.
// withNormals: also the unit normal of each cell's nearest wall triangle
// (distributedTriSurfaceMesh::getNormal), in normals.
WallDistance exactWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres, bool withNormals = false);

// OpenFOAM 13's meshWave wall distance correction (fvPatchDistWave::
// correct): a second face-cell wave carrying the nearest wall-face polygon
// for nCorrections layers (wall faces -> cells -> faces -> cells for 2),
// replacing the distance of every cell and boundary face it reaches with
// the exact distance to that polygon. Takes a wave without correctWalls.
// No transfer across coupled patches.
// skipWallFaces (per face, both waves): wall faces that seed nothing
// (OpenFOAM 13 wallDist minFaceFraction on non-conformal walls).
// wallData (per boundary face) and yPlusCutOff: as meshWaveWallDistance
// (OpenFOAM 13 WallLocationYPlus, vanDriest): the correction wave carries
// the wall face's data into d.data and rejects an update whose
// distance/data reaches yPlusCutOff.
void foundationCorrectWallDistance(const PolyMesh& mesh, const MeshGeometry& geom, label nCorrections, WallDistance& d,
                                   const Couplings* ncc = nullptr, const std::vector<char>* skipWallFaces = nullptr,
                                   const std::vector<scalar>* wallData = nullptr, scalar yPlusCutOff = 0,
                                   const ExtraWallSeeds* extraSeeds = nullptr);

// OpenFOAM v2412 wallFunctionBlenders (`blending`, `n`) of nutkWallFunction,
// nutUWallFunction, epsilonWallFunction and omegaWallFunction: how the
// viscous and log-law sublayer values combine on a wall face.
enum WallBlender : label { blendStepwise = 0, blendMax = 1, blendBinomial = 2, blendExponential = 3, blendTanh = 4 };

// The blended value of a face for the non-stepwise blenders; gA and gB are
// the exponential blender's Gamma = gA y+^4/(1 + gB y+) (0.01 and 5 for
// nut and omega, 0.001 and 1 for epsilon).
VELA_HD inline scalar wallBlend(label kind, scalar n, scalar vis, scalar lg, scalar yPlus, scalar gA, scalar gB) {
    if (kind == blendMax) return vis > lg ? vis : lg;
    if (kind == blendBinomial) return std::pow(std::pow(vis, n) + std::pow(lg, n), scalar(1) / n);
    if (kind == blendExponential) {
        const scalar y2 = yPlus * yPlus;
        const scalar gamma = gA * (y2 * y2) / (1 + gB * yPlus);
        const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
        const scalar invGamma = scalar(1) / (gamma + rootVSmall);
        return vis * std::exp(-gamma) + lg * std::exp(-invGamma);
    }
    // tanh
    const scalar b1 = vis + lg;
    const scalar b2 = std::pow(std::pow(vis, scalar(1.2)) + std::pow(lg, scalar(1.2)), scalar(1.0 / 1.2));
    const scalar t = scalar(0.1) * yPlus;
    const scalar t2 = t * t;
    const scalar phi = std::tanh(t2 * t2);
    return phi * b1 + (1 - phi) * b2;
}

// Wall-function constants (OpenFOAM nutWallFunction defaults).
struct WallFunctionCoeffs {
    scalar Cmu = 0.09, kappa = 0.41, E = 9.8;
    scalar yPlusLam() const;  // log-law / laminar intersection
};

// Base of the linear eddy-viscosity RAS models: nut field (read from
// <time>/nut with its wall-function boundary conditions) and nuEff = nu + nut.
class EddyViscosity : public IncompressibleMomentumTransport {
public:
    explicit EddyViscosity(const ModelContext& mc);
    const fv::volScalarField& nuEff() const override { return nuEff_; }
    const fv::volScalarField& nut() const { return nut_; }
    // The near-wall distances of the wall functions follow the mesh
    // (OpenFOAM nearWallDist::movePoints).
    void meshMoved() override;
    void acmiAreasChanged() override;
    void updateNearWallDistance() override;
    // Keeps the mapped nut (cells and patches) over validate().
    void validateMapped() override;
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "nut" ? &nut_ : IncompressibleMomentumTransport::findField(name);
    }

    // Building blocks for the derived models. Public because nvcc does not
    // allow device lambdas in private or protected member functions.
    // Updates nuEff = nu + nut on cells and boundary faces.
    void updateNuEff();
    void refreshViscosity(const fv::volScalarField* rhoNu) override {
        correctViscosity(rhoNu);
        updateNuEff();
    }
    // nut/sigma + nu on cells and boundary faces (DkEff, DepsilonEff, ...).
    fv::volScalarField diffusivity(const std::string& name, scalar sigma) const;
    // s (nut + nu) on cells and boundary faces (DReThetatEff, DgammaIntEff).
    fv::volScalarField scaledDiffusivity(const std::string& name, scalar s) const;
    // ddt(psi) + div(phi, psi) - laplacian(D, psi) with the case schemes
    // (ddt only for transient runs).
    // procD: decomposed runs, the diffusivity's processor-patch values (one
    // per face of KOmegaSST-style procFaces, FvMesh numbering) taking the
    // neighbour cell's value in the linear face interpolation.
    // The ghost slots of the processor faces (empty in serial runs and
    // with VELA_PROCESSOR_V1912=0): freezeGhosts() of a field whose
    // processor values v1912 leaves stale.
    // owners: also the slots' own cells (the owners of the processor faces).
    Array<label> processorGhostSlots(Array<label>* owners = nullptr) const;
    fv::fvScalarMatrix transportMatrix(fv::volScalarField& psi, const fv::volScalarField& D,
                                       const Array<label>* procFaces = nullptr,
                                       const Array<scalar>* procD = nullptr) const;
    // psi's boundary coefficients updated as OpenFOAM's fvMatrix
    // constructor does (once per time level). v1912's equations build their
    // right-hand-side matrices (fvOptions, fvm::Sp) first, so the explicit
    // terms of the left-hand side (fvc::grad(psi), the diffusivity's
    // boundary values) see the updated boundary values.
    void updateBoundaryCoeffs(fv::volScalarField& psi) const;
    // kLowReWallFunction patches of k: the wall k from the cell k (log law
    // above yPlusLam, the low-Re fit below), evaluated when the k equation
    // is assembled (OpenFOAM's fvMatrix constructor updates the patch
    // coefficients; the evaluation after the solve keeps them).
    void kLowReWallFunction(fv::volScalarField& k) const;
    // Compressible models (OpenFOAM's alpha*rho weighting): a *= rho per
    // cell (nothing when incompressible), and divU = div(phi) or, with a
    // mass flux, div(phi/interpolate(rho)).
    void rhoScale(Array<scalar>& a) const;
    fv::volScalarField divU() const;
    // Equation relaxation and solution with the "<name>[Final]" settings.
    void relax(fv::fvScalarMatrix& eqn, bool finalIter) const;
    // The wall functions' fvMatrix::setValues (after relax): OpenFOAM 13's
    // fractional form on stitched meshes.
    void setWallValues(fv::fvScalarMatrix& eqn, bool finalIter);
    // OpenFOAM 13 makes the old time of epsilon (omega) on the run's first
    // step when its equation first asks for it, after the wall functions
    // set the wall cells: on stitched meshes the partly set cells then
    // start from the set values. Called after the Foundation wall functions.
    void lazyWallOldTime(fv::volScalarField& psi);
    // relax() then the wall-function cells' values. OpenFOAM 13 sets the
    // wall functions' own stored cell values (a constraint applied first
    // does not change them); v1912 the field's values after the constraints.
    void relaxWallCells(fv::fvScalarMatrix& eqn, bool finalIter, const fv::volScalarField& f);
    void solve(fv::fvScalarMatrix& eqn, bool finalIter);
    // OpenFOAM bound(): clips psi to psiMin, replacing negative values by
    // the local average of max(psi, psiMin).
    void bound(fv::volScalarField& psi, scalar psiMin);
    // bound()'s effect on the processor patches (decomposed runs).
    void boundProcessorValues(fv::volScalarField& psi, scalar psiMin);
    void boundOversetV2412(fv::volScalarField& psi, scalar psiMin, const fv::Overset& ov);
    // epsilonWallFunction/omegaWallFunction start-up: the face values are
    // the patch cells' (OpenFOAM's constructors apply zero gradient, so a
    // "value uniform 0" from createBaffles does not trigger bounding).
    static void patchInternalStart(fv::volScalarField& psi, const std::vector<label>& patches);
    // Copies the boundary values of patch `patchi` into its fixed value, so
    // that correctBoundaryConditions() keeps them (calculated and
    // wall-function patches).
    static void fixPatchValues(fv::volScalarField& f, label patchi);
    // The same for alphat = rho*nut/Prt (OpenFOAM's EddyDiffusivity
    // correctAlphat): a plain fixed-value patch of the alphat file
    // (fixedValue, uniformFixedValue, ...) keeps its own value, since
    // OpenFOAM's fixed-value patch fields ignore the assignment.
    static void fixAlphatPatchValues(fv::volScalarField& f, label patchi);
    // After nut = f(k, ...) on all faces: wall-function and calculated nut
    // patches keep the new values (fixPatchValues); fixed-value patches of
    // the nut file (fixedValue, uniformFixedValue, ...) keep their own value,
    // since OpenFOAM's fixed-value patch fields ignore the assignment.
    void fixNutPatchValues();
    // Boundary-face values of nut from nutkWallFunction on the given patches.
    void nutkWallFunction(const fv::volScalarField& k, const std::vector<label>& patches);
    // nutUBlendedWallFunction on one patch: u_tau from the blended
    // viscous/log law (exponent n, default 4), iterated from the previous
    // wall nut, then nut_w = u_tau^2/|snGrad(U)| - nu.
    void nutUBlendedWallFunction(label patchi);
    // nutUSpaldingWallFunction on one patch: u_tau from Spalding's law by
    // Newton iteration (maxIter per face, tolerance 0.01) started from the
    // wall nut of the last update, then nut_w = max(0, u_tau^2/|snGrad(U)| - nu).
    void nutUSpaldingWallFunction(label patchi);
    // nutUWallFunction / nutURoughWallFunction on one patch: y+ from the
    // cell velocity by fixed-point iteration of the (rough) log law, then
    // nut_w = nu (y+ kappa/log(E y+) - 1) (smooth) or nu (y+^2/Re - 1)
    // (rough) where y+ > yPlusLam, else 0.
    void nutUWallFunction(label patchi, bool rough);
    void nutURough13WallFunction(label patchi);  // OpenFOAM 13/14 nutURoughWallFunction
    // nutkRoughWallFunction on the given patches: the k-based law with E
    // reduced by the roughness function of Ks+ (per-face Ks, Cs), limited
    // to [0.5, 2] times max(previous wall nut, nu).
    void nutkRoughWallFunction(const fv::volScalarField& k);
    // nutkAtmRoughWallFunction: the k-based law with the roughness height z0,
    // nut = nu (y+ kappa/ln(max((y + z0)/z0, 1 + 1e-4)) - 1).
    void nutkAtmRoughWallFunction(const fv::volScalarField& k);
    // nutUTabulatedWallFunction on one patch: u+ interpolated from the
    // constant/<uPlusTable> table of Re_y = |U_p| y/nu (uniform in x, or
    // in log10(x)), nut_w = max(0, (|U_p|/u+)^2/|snGrad(U)| - nu).
    void nutUTabulatedWallFunction(label patchi);
    // nutkFilmWallFunction (OpenFOAM v1912 surface films): u_tau from the
    // log law blown by the film's mass transfer m* = m/(y Cmu^0.25 sqrt(k))
    // (m: the film's phase-change mass of the face in the last film step),
    // nut_w = max(0, u_tau^2/|snGrad(U)| - nu); 0 without mass transfer.
    void nutkFilmWallFunction(const fv::volScalarField& k);
    void setWallMassTransfer(const scalar* m) override { wallMass_ = m; }
    struct KFilm {
        label patch;
        scalar B, yPlusCrit;
    };
    // nutURoughWallFunction settings of one patch (public: device lambdas
    // capture it).
    // kLowReWallFunction coefficients of one patch (public: device lambdas
    // capture it).
    struct KLowRe {
        label patch;
        scalar Ceps2, Ck, Bk, C;
        // v2412 and later: the condition's own Cmu, kappa and yPlusLam
        // (wallFunctionCoefficients from its dictionary); v1912 and the
        // Foundation releases take them from the nut wall function.
        bool ownCoeffs;
        scalar Cmu, kappa, yPlusLam;
    };
    struct URough {
        label patch;
        scalar height, constant, factor, tolerance;
        label maxIter;
        bool foundation = false;  // OpenFOAM 13/14 form (per-face Ks, Cs)
    };
    struct UPlusTable {
        label patch;
        Array<scalar> data;
        scalar x0, dx;
        bool log10, bound;
    };
    // Finds the nut wall-function patches of the nut file; throws for
    // wall functions that are not implemented.
    void readNutWallFunctions(const std::string& model);
    // All nut wall functions (OpenFOAM's evaluation in
    // nut.correctBoundaryConditions()). Needs wall_ to be set up.
    void nutWallFunctions(const fv::volScalarField& k);
    // OpenFOAM nutWallFunction::yPlus() of the nut wall function on patch
    // patchi, written to out[b] for the patch's boundary faces b (device
    // pointer, boundary-face numbering). False (nothing written) when the
    // patch has no nut wall function. Call after the nut update.
    bool wallFunctionYPlus(label patchi, scalar* out) const;
    // Wall-function data (nearWallDist y of the wall faces) and the patches
    // with nutUSpaldingWallFunction.
    const WallData& wallData() const { return wall_; }
    const std::vector<label>& nutUSpaldingPatches() const { return nutUSpaldingPatches_; }
    const std::vector<label>& nutkPatches() const { return nutkPatches_; }
    const WallFunctionCoeffs& wallFunctionCoeffs() const { return wf_; }

protected:
    bool nearWallStale_ = false;
    io::FieldData nutData_;
    fv::volScalarField nut_;
    // nut was mapped onto a refined mesh (validateMapped) and is not yet
    // the model's own function of k, epsilon, ... (until the next correct).
    bool nutMapped_ = false;
    fv::volScalarField nuEff_;
    WallFunctionCoeffs wf_;
    // The epsilonWallFunction's coefficients: the nut wall function's in
    // v1912, the epsilon condition's own (Cmu, kappa, E) in v2412.
    WallFunctionCoeffs epsWf_;
    bool epsOwnCoeffs_ = false;
    const WallFunctionCoeffs& epsWf() const { return epsOwnCoeffs_ ? epsWf_ : wf_; }
    // (Also omegaWallFunction's in v2412.)
    void readEpsilonWallCoeffs(const io::FieldData& epsData, const std::vector<label>& patches,
                               const std::string& model, const char* bc = "epsilonWallFunction");
    WallData wall_;  // set up by the derived model
    // Cells of the wall-patch faces (sorted) and the mesh topology they
    // belong to: meshMoved() copies only their centres from the device.
    std::vector<label> wallOwnerCells_;
    Array<label> wallOwnerCellsDev_;
    std::uint64_t wallOwnerTopology_ = 0;
    label wallOwnerNCells_ = -1;
    ModelContext mc_;
    const PolyMesh& polyMesh_;
    std::vector<label> nutkPatches_, nutUBlendedPatches_, nutUSpaldingPatches_, nutLowRePatches_;
    std::vector<label> nutUPatches_, nutkRoughPatches_, nutkAtmRoughPatches_;
    std::vector<URough> nutURoughPatches_;
    Array<scalar> nutKs_, nutCs_;  // nutkRoughWallFunction Ks, Cs per boundary face
    Array<scalar> nutZ0_;          // nutkAtmRoughWallFunction z0 per boundary face
    std::vector<UPlusTable> nutUTabulatedPatches_;
    std::vector<KFilm> nutkFilmPatches_;
    const scalar* wallMass_ = nullptr;
    mutable bool kLowReRead_ = false;
    bool wallOldTimeDone_ = false;
    // Made by a solver rebuilt on a changed mesh (a refinement or another
    // topology change): OpenFOAM's fields keep their mapped old levels, so
    // the start-of-run old-level rules do not apply again.
    bool rebuiltOnChangedMesh_ = false;
    mutable std::vector<KLowRe> kLowRePatches_;
    Array<scalar> nutBlendN_;       // nutUBlendedWallFunction exponent per boundary face (also v2412 blender n)
    Array<label> nutBlender_;       // v2412 nutk/nutU blender per boundary face; empty when all stepwise
    Array<label> nutMaxIter_;       // nutUSpaldingWallFunction maxIter per boundary face
    Array<scalar> nutSpaldingTol_;  // nutUSpaldingWallFunction tolerance per boundary face
};

// Wall distance of the cells and boundary faces with the fvSchemes wallDist
// settings (meshWave, or advectionDiffusion from a meshWave prediction;
// correctWalls); refuses other methods.
// previous: after a mesh motion, OpenFOAM's advectionDiffusion method
// (its meshWave predictor runs only once) iterates on from the last
// distance field; meshWave recomputes it.
// moved: the moved points of a moving mesh (OpenFOAM 13's wall-face
// correction measures to the moved wall faces).
WallDistance caseWallDistance(const ModelContext& mc, const std::string& model, bool withNormals = false,
                              const WallDistance* previous = nullptr, const PolyMesh* moved = nullptr);

// OpenFOAM v1912/v2412 keep one wallDist object per mesh, made by its first
// user. The Laplacian motion solvers build their diffusivity with the mesh,
// so an inverseDistance diffusivity makes it, with its own patches and the
// fvSchemes `patchDist` dictionary (patch type name "patch"): the turbulence
// model's wall distance is then the distance to those patches, and
// `wallDist` is not read. The motion registers its patches for its FvMesh
// here (null clears); OpenFOAM 13/14 have no such sharing.
void setMotionWallDistPatches(const FvMesh* mesh, const void* owner, const std::vector<std::string>* patches);
const std::vector<std::string>* motionWallDistPatches(const FvMesh* mesh);
// wallDist's updateInterval (v1912/v2412, in its fvSchemes dictionary,
// default 1): whether the mesh move in time step `timeIndex` recomputes the
// distance (v1912: interval != 0, v2412: interval > 0, and the index a
// multiple of it). Always true for OpenFOAM 13/14 cases.
bool wallDistUpdateDue(const io::Dictionary* dict, long long timeIndex);
// The same for a turbulence model's wall distance in the current mesh move
// (its dictionary: patchDist when the motion diffusivity made the object,
// else wallDist).
bool wallDistMoveDue(const ModelContext& mc);

// epsilonWallFunction (OpenFOAM calculateTurbulenceFields): epsilon and G
// in the wall cells from the cell k, the wall nut and the wall velocity
// gradient, then epsilon on the wall faces (`patches`) from the cell values.
void epsilonWallFunction(const WallData& wall, const WallFunctionCoeffs& wf, scalar nu, const scalar* nuFaces,
                         const fv::volScalarField& k, const fv::volScalarField& nut, const fv::volVectorField& U,
                         fv::volScalarField& epsilon, Array<scalar>& G, const std::vector<label>& patches);
// OpenFOAM 13's epsilonWallFunction (Foundation cases): per wall face the
// log-law G and epsilon above yPlusLam, else G = 0 and epsilon = 2 k nu /
// y^2, averaged over a cell's wall faces weighted by their areas.
void foundationEpsilonWallFunction(const WallData& wall, const WallFunctionCoeffs& wf, scalar nu, const scalar* nuFaces,
                                   const fv::volScalarField& k, const fv::volScalarField& nut,
                                   const fv::volVectorField& U, fv::volScalarField& epsilon, Array<scalar>& G,
                                   const std::vector<label>& patches);

// Checks the epsilon boundary conditions of a model: returns the patches
// with epsilonWallFunction (flagged per patch in `isWall`); refuses other
// epsilon wall functions and wall functions on patches that are not walls.
std::vector<label> epsilonWallFunctionPatches(io::FieldData& epsData, const fv::FvContext& ctx,
                                              const std::string& model, std::vector<bool>& isWall);
// v2412 wallFunctionBlenders of a wall function's dictionary: (blender,
// n), def/nDef when not given; stepwise without reading anything outside
// the v2412 dialect.
std::pair<label, scalar> readWallBlender(const io::Dictionary& d, label def, scalar nDef, const std::string& type,
                                         const std::string& patch);
// Fills wall.blender/blendN from the <type> patches' blenders.
void setWallBlender(WallData& wall, const io::FieldData& data, const fv::FvContext& ctx,
                    const std::vector<label>& patches, const char* type, label def);
// Fills wall.lowRe from the epsilonWallFunction patches' lowReCorrection.
void setLowReCorrection(WallData& wall, const io::FieldData& epsData, const fv::FvContext& ctx,
                        const std::vector<label>& patches);
// Fills wall.z0 from the v2412 atmEpsilonWallFunction/atmOmegaWallFunction
// patches' z0.
void setWallRoughness(WallData& wall, const io::FieldData& data, const fv::FvContext& ctx,
                      const std::vector<label>& patches);

// Standard k-epsilon (Launder & Spalding), OpenFOAM kEpsilon, with
// nutkWallFunction, epsilonWallFunction and kqRWallFunction.
class KEpsilon : public EddyViscosity {
public:
    KEpsilon(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kEpsilon"; }
    bool supportsMeshMotion() const override { return true; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;

    const fv::volScalarField& k() const { return k_; }
    const fv::volScalarField& epsilon() const { return epsilon_; }
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "k") return &k_;
        if (name == "epsilon") return &epsilon_;
        return EddyViscosity::findField(name);
    }

    // Public for nvcc (device lambdas).
    // nut = Cmu k^2/epsilon, then the nut wall functions; updates nuEff.
    virtual void correctNut() { correctNutPlus(nullptr); }
    // nut = Cmu k^2/epsilon + extra (cells and boundary faces, before the
    // wall functions), then as correctNut().
    void correctNutPlus(const fv::volScalarField* extra);
    // OpenFOAM 13 boundEpsilon (public: holds device lambdas).
    void boundEpsilon13();
    void constructionBounds() override {
        if (foundation_) boundEpsilon13();
    }
    // epsilonWallFunction: epsilon and G in the wall cells, epsilon on the
    // wall faces (OpenFOAM calculateTurbulenceFields).
    void epsilonWallFunction(Array<scalar>& G);
    // OpenFOAM 13/14: a field without a read old level makes it at its
    // first ddt, after the wall function has set the wall cells.
    bool lazyOld_ = false;
    // buoyantKEpsilon: per cell, Gcoef (k equation) or
    // C1 tanh(|v|/u) Gcoef (epsilon equation); empty without gravity.
    Array<scalar> buoyancyCoeff(bool epsilonEqn) const;

protected:
    // Fields and wall-function setup only (for derived k-epsilon models).
    struct FieldsOnly {};
    KEpsilon(const ModelContext& mc, FieldsOnly, const std::string& model);
    // Further k and epsilon sources of derived models (OpenFOAM's
    // kSource() and epsilonSource()), added after the standard ones.
    virtual void addKSource(fv::fvScalarMatrix& /*eqn*/) {}
    virtual void addEpsilonSource(fv::fvScalarMatrix& /*eqn*/) {}

    scalar Cmu_ = 0.09, C1_ = 1.44, C2_ = 1.92, C3_ = 0, sigmak_ = 1.0, sigmaEps_ = 1.3;
    scalar kMin_ = rasMinDefault(), epsilonMin_ = rasMinDefault();
    // OpenFOAM 13's mixtureKEpsilon::correctNut does not bound epsilon.
    bool correctNutBounds13_ = true;
    // RNG k-epsilon (Yakhot et al. 1992) epsilon source.
    // OpenFOAM 13 <model>:G after the wall functions, kept for function
    // objects (controlDict cacheTemporaryObjects, writeObjects).
    std::unique_ptr<fv::volScalarField> cachedG_;
    bool rng_ = false;
    // buoyantKEpsilon: the buoyancy sources -SuSp(Gcoef, k) and
    // -SuSp(C1 tanh(|v|/u) Gcoef, epsilon), Gcoef = Cg Cmu k (g & grad(rho))
    // /(epsilon + epsilonMin), v the velocity along g and u across it.
    bool buoyant_ = false;
    scalar Cg_ = 1;
    scalar eta0_ = 4.38, beta_ = 0.012;
    io::FieldData kData_, epsData_;
    fv::volScalarField k_, epsilon_;
    std::vector<label> epsWallPatches_;  // patches with epsilonWallFunction
};

// RNG k-epsilon, OpenFOAM RNGkEpsilon.
class RNGkEpsilon : public KEpsilon {
public:
    RNGkEpsilon(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "RNGkEpsilon"; }
};

// The two-phase k-epsilon variants of OpenFOAM's phase turbulence library
// (Euler-Euler phases only): LaheyKEpsilon (the liquid; bubble-induced
// turbulence and viscosity from the gas) and continuousGasKEpsilon (the
// gas; the effective viscosity nutEff from the liquid's turbulence). The
// coupling to the other phase is the solver's: it sets the hooks.
class PhaseKEpsilon : public KEpsilon {
public:
    PhaseKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs, std::string type);
    std::string type() const override { return type_; }
    bool lahey() const { return type_ == "LaheyKEpsilon"; }
    scalar alphaInversion() const { return alphaInversion_; }
    scalar Cp() const { return Cp_; }
    scalar C3() const { return C3_; }
    scalar Cmub() const { return Cmub_; }
    void correctNut() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "nutEff" && nutEff_) return nutEff_.get();
        return KEpsilon::findField(name);
    }
    // continuousGasKEpsilon's nutEff (null for LaheyKEpsilon).
    fv::volScalarField* nutEff() { return nutEff_.get(); }
    const fv::volScalarField* nutEff() const { return nutEff_.get(); }

    // The explicit sources su and implicit coefficients sp (- Sp(sp) psi)
    // of the k and epsilon equations, per cell.
    std::function<void(Array<scalar>& su, Array<scalar>& sp)> kSource, epsilonSource;
    // LaheyKEpsilon: the added viscosity on cells and boundary faces.
    std::function<void(fv::volScalarField& extra)> nutExtra;
    // continuousGasKEpsilon: updates nutEff after nut.
    std::function<void()> nutEffUpdate;

protected:
    void addKSource(fv::fvScalarMatrix& eqn) override;
    void addEpsilonSource(fv::fvScalarMatrix& eqn) override;

private:
    std::string type_;
    scalar alphaInversion_ = 0, Cp_ = 0.25, Cmub_ = 0.6;
    io::FieldData nutEffData_;
    std::unique_ptr<fv::volScalarField> nutEff_;
};

// k-epsilon with buoyancy production from the density gradient, OpenFOAM
// buoyantKEpsilon (compressible models only).
class BuoyantKEpsilon : public KEpsilon {
public:
    BuoyantKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "buoyantKEpsilon"; }
};

// PDRFoam's k-epsilon (OpenFOAM v1912 PDRkEpsilon): the standard model with
// the volume porosity betav on the time derivatives and the production and
// sink terms, the obstacle turbulence generation GR of the drag model in
// the k equation and 1.5 Cmu^(3/4) GR sqrt(k)/(C4 Lobs) in the epsilon
// equation, whose production is the explicit C1 betav G epsilon/k (G =
// rho nut gradU && dev(twoSymm(gradU)), the wall-function G in the wall
// cells). The solver gives betav, Lobs and GR (setPDRInputs); betav on the
// time derivatives comes from the solver's addRhoDdt.
class PDRkEpsilon : public KEpsilon {
public:
    PDRkEpsilon(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "PDRkEpsilon"; }
    bool supportsMeshMotion() const override { return false; }
    void correct(bool finalIter) override;

    struct PDRInputs {
        const fv::volScalarField* betav = nullptr;
        const fv::volScalarField* Lobs = nullptr;
        // The drag model's turbulence generation Gk per cell.
        std::function<Array<scalar>()> Gk;
    };
    void setPDRInputs(PDRInputs in) { pdr_ = std::move(in); }

private:
    scalar C4_ = 0.1;
    PDRInputs pdr_;
};

// One phase of the two-phase mixture k-epsilon model (Behzadi et al. 2004),
// phasePressure (twoPhaseEulerFoam's particle phase): no stress and nut 0;
// the particle pressure derivative pPrime = g0 min(exp(preAlphaExp (alpha -
// alphaMax)), expMax), zero on the boundary, enters the solver's pressure
// and phase-fraction equations.
class PhasePressure : public EddyViscosity {
public:
    PhasePressure(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "phasePressure"; }
    void correct(bool) override {}
    std::vector<io::FieldData> writeData() const override;
    scalar alphaMax() const { return alphaMax_; }
    // OpenFOAM 13: the phase's alphaMax (phaseProperties).
    void setAlphaMax(scalar a) { alphaMax_ = a; }
    scalar preAlphaExp() const { return preAlphaExp_; }
    scalar expMax() const { return expMax_; }
    scalar g0() const { return g0_; }

private:
    scalar alphaMax_ = 0, preAlphaExp_ = 0, expMax_ = 0, g0_ = 0;
};

// kineticTheory (twoPhaseEulerFoam's particle phase): the granular
// temperature Theta.<phase>, the particle viscosity nut (kinetic plus
// frictional) and bulk viscosity lambda. The equations need the other
// phase and the drag, so the two-phase solver corrects them (correct()
// does nothing here); this holds the fields and coefficients. Submodels:
// viscosity and conductivity Gidaspow or Syamlal, granular pressure Lun or
// SyamlalRogersOBrien, radial distribution SinclairJackson or
// CarnahanStarling, frictional stress JohnsonJackson or Schaeffer. gs0 and
// kappa are kept (and registered) for the Johnson-Jackson wall conditions.
class KineticTheory : public EddyViscosity {
public:
    KineticTheory(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kineticTheory"; }
    void correct(bool) override {}
    void storeOldTimes() override { Theta_.storeOldTime(); }
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "Theta") return &Theta_;
        return EddyViscosity::findField(name);
    }

    fv::volScalarField& Theta() { return Theta_; }
    fv::volScalarField& nutField() { return nut_; }
    fv::volScalarField& lambda() { return lambda_; }
    fv::volScalarField& nuFric() { return nuFric_; }
    fv::volScalarField& gs0() { return gs0_; }
    fv::volScalarField& kappa() { return kappa_; }
    const fv::volScalarField& lambda() const { return lambda_; }

    // Submodel choices (0 = the first named above).
    int viscosityModel = 0, conductivityModel = 0, granularPressureModel = 0, radialModel = 0,
        frictionalStressModel = 0;
    bool equilibrium = false;
    scalar e = 0, alphaMax = 0, alphaMinFriction = 0, residualAlpha = 0, maxNut = 1000;
    // JohnsonJackson: Fr, eta, p, phi (radians), alphaDeltaMin; Schaeffer:
    // phi (radians).
    scalar Fr = 0, eta = 0, pExp = 0, phiFric = 0, alphaDeltaMin = 0;
    // HrenyaSinclair viscosity and conductivity: the length L.
    scalar L = 0;

private:
    io::FieldData thetaData_, nuFricData_;
    fv::volScalarField Theta_, lambda_, nuFric_, gs0_, kappa_;
};

// OpenFOAM mixtureKEpsilon (Euler-Euler phases only). The model holds the
// phase's k, epsilon and nut with their wall functions; the coupled
// mixture equations need both phases and the interfacial models, so the
// two-phase solver solves them (correct() does nothing here).
class MixtureKEpsilon : public KEpsilon {
public:
    MixtureKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "mixtureKEpsilon"; }
    void correct(bool /*finalIter*/) override {}

    fv::volScalarField& kRef() { return k_; }
    fv::volScalarField& epsilonRef() { return epsilon_; }
    fv::volScalarField& nutRef() { return nut_; }
    const io::FieldData& kData() const { return kData_; }
    const io::FieldData& epsilonData() const { return epsData_; }
    scalar Cmu() const { return Cmu_; }
    scalar C1() const { return C1_; }
    scalar C2() const { return C2_; }
    scalar C3() const { return C3_; }
    scalar Cp() const { return Cp_; }
    scalar sigmak() const { return sigmak_; }
    scalar sigmaEps() const { return sigmaEps_; }
    scalar kMin() const { return kMin_; }
    scalar epsilonMin() const { return epsilonMin_; }
    // OpenFOAM 13: bubble production only where alpha_gas <= alphap; the
    // mixture's epsilon bound nutMaxCoeff.
    scalar alphap() const { return alphap_; }
    scalar nutMaxCoeff() const { return nutMaxCoeff13_; }
    // OpenFOAM 13's constructor bounds k only (no epsilon bound).
    void constructionBounds() override {}

private:
    scalar Cp_ = 0.25;
    scalar alphap_ = 1;
};

// k-omega SST (Menter 2003), OpenFOAM kOmegaSST with nutkWallFunction,
// omegaWallFunction and kqRWallFunction, and the meshWave wall distance.
class KOmegaSST : public EddyViscosity {
public:
    KOmegaSST(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kOmegaSST"; }
    bool supportsMeshMotion() const override { return true; }
    // Also the wall distance (OpenFOAM wallDist follows the mesh).
    void meshMoved() override;
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;

    const fv::volScalarField& k() const { return k_; }
    const fv::volScalarField& omega() const { return omega_; }
    scalar betaStar() const { return betaStar_; }
    // epsilon() = betaStar k omega; v2412 and v2606 (RASModel::epsilon) have
    // 0.09 there whatever betaStar is.
    scalar epsilonCoeff() const;
    bool derivesEpsilon() const override { return true; }
    void deriveEpsilon(scalar* k, scalar* epsilon) override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "k") return &k_;
        if (name == "omega") return &omega_;
        return EddyViscosity::findField(name);
    }
    // Wall distance on cells and boundary faces.
    const Array<scalar>& yCells() const { return yCells_; }
    const Array<scalar>& yBoundary() const { return yBoundary_; }
    const std::vector<label>& omegaWallPatches() const { return omegaWallPatches_; }
    bool F3() const { return F3_; }
    // The adjoint model's G computation (OpenFOAM's omega
    // correctBoundaryConditions there) sets the wall cells' omega again.
    fv::volScalarField& omegaRef() { return omega_; }

    // Public for nvcc (device lambdas).
    // S2 = 2 |symm(grad U)|^2 on cells and boundary faces.
    void strainRate(const fv::volTensorField& gradU, fv::volScalarField& S2) const;
    // Blending functions on cells and boundary faces.
    virtual void F1(const fv::volScalarField& CDkOmega, fv::volScalarField& F1) const;
    // F2, times F3 when the F3 switch is on.
    void F23(fv::volScalarField& F23) const;
    // F1*(psi1 - psi2) + psi2 blended diffusivity alpha(F1)*nut + nu.
    fv::volScalarField blendedDiffusivity(const std::string& name, const fv::volScalarField& F1, scalar a1,
                                          scalar a2) const;
    // nut = a1 k/max(a1 omega, b1 F23 sqrt(S2)), then the nut wall functions.
    // F23 given: use it (OpenFOAM 13 passes the one computed before the
    // omega and k solves); otherwise recompute it from the current fields.
    void correctNut(const fv::volScalarField& S2, const fv::volScalarField* F23given = nullptr);
    // Added to nut before the wall functions (kOmegaSSTSato).
    virtual void addNutExtra() {}
    // omegaWallFunction: omega and G in the wall cells, omega on the wall faces.
    void omegaWallFunction(Array<scalar>& G);
    bool lazyOld_ = false;  // as KEpsilon::lazyOld_
    // OpenFOAM 13 forms (Foundation cases; public: device lambdas).
    void foundationOmegaWallFunction(Array<scalar>& G);
    void boundOmega13();
    void constructionBounds() override {
        if (foundation_) boundOmega13();
    }
    // Hooks of the derived models (OpenFOAM kOmegaSSTBase::Pk, epsilonByk),
    // on cells. Production of k from G: min(G, c1 betaStar k omega).
    virtual void Pk(const Array<scalar>& G, Array<scalar>& out) const;
    // Dissipation of k divided by k: betaStar omega. gradU is null unless
    // epsilonBykUsesGradU() (correct() frees grad(U) early otherwise).
    virtual void epsilonByk(const fv::volScalarField& F1, const fv::volTensorField* gradU, Array<scalar>& out) const;
    virtual bool epsilonBykUsesGradU() const { return false; }
    // F23 of this correct() while epsilonByk runs (OpenFOAM 13/14
    // kOmegaSSTDES FDES), else null.
    const fv::volScalarField* epsF23_ = nullptr;
    // OpenFOAM v2412 kOmegaSSTDES/DDES useSigma: S2 (cells and boundary
    // faces) replaced by the sigma strain where the model is in LES mode;
    // true when it did, and GbyNu0 is then S2 itself.
    virtual bool sigmaS2(const fv::volTensorField& /*gradU*/, fv::volScalarField& /*S2*/) const { return false; }
    // Extra explicit omega source on cells (OpenFOAM kOmegaSSTBase::Qsas);
    // returns false when there is none.
    virtual bool omegaExtraSource(const fv::volScalarField& /*S2*/, const fv::volScalarField& /*F1*/,
                                  Array<scalar>& /*out*/) const {
        return false;
    }

protected:
    // For derived models: the model name in messages, and whether the wall
    // distance is needed (yCells/yBoundary stay empty otherwise).
    KOmegaSST(const ModelContext& mc, const io::Dictionary& coeffs, const std::string& model, bool wallDistance);

    bool limitGbyNu_ = true;  // OpenFOAM kOmegaSSTBase::GbyNu limiter (off in DES)
    scalar alphaK1_ = 0.85, alphaK2_ = 1.0, alphaOmega1_ = 0.5, alphaOmega2_ = 0.856;
    scalar gamma1_ = scalar(5.0 / 9.0), gamma2_ = 0.44, beta1_ = 0.075, beta2_ = 0.0828, betaStar_ = 0.09;
    scalar a1_ = 0.31, b1_ = 1.0, c1_ = 10.0;
    bool F3_ = false;
    scalar kInf_ = 0, omegaInf_ = 0;  // decay control (0 when off)
    scalar kMin_ = rasMinDefault(), omegaMin_ = rasMinDefault();
    io::FieldData kData_, omegaData_;
    fv::volScalarField k_, omega_;
    Array<scalar> yCells_, yBoundary_;
    // Decomposed runs: the processor-patch faces (FvMesh numbering) and the
    // wall distance there (v1912 meshWave patchDistance: the face's own
    // distance, which F1's processor-patch value uses).
    Array<label> procFaces_;
    Array<scalar> procY_;

public:  // device lambdas
    void setProcessorWallDistance(const WallDistance& wd);
    // DkEff/DomegaEff processor-patch values: alpha(F1p) nut + nu from the
    // neighbour cell's k, omega, CDkOmega, nut and nu with the face's y.
    // omegaP, cdP: omega's and CDkOmega's processor-patch values.
    void processorDiffusivity(const Array<scalar>& omegaP, const Array<scalar>& cdP, scalar a1, scalar a2,
                              Array<scalar>& out) const;
    // A field's ghost values at procFaces_ (updateGhosts first).
    void ghostValues(const fv::volScalarField& f, Array<scalar>& out) const;

protected:
    std::vector<label> omegaWallPatches_;  // patches with omegaWallFunction
    // omegaWallFunction settings per boundary face: beta1 and blended (1/0).
    Array<scalar> wallBeta1_, wallBlended_, wallBlendN_;

    // C1/C2 of the coefficients (read by v2412 atmospheric fvOptions).
    const io::Entry* atmC1_ = nullptr;
    const io::Entry* atmC2_ = nullptr;
};

// OpenFOAM kOmegaSSTSato (two-phase Euler liquids): kOmegaSST with the
// bubble-induced viscosity of Sato added to nut,
//   nut += (1 - exp(-yPlus/16))^2 Cmub d_gas alpha_gas |U - U_gas|,
//   yPlus = betaStar^(1/4) y sqrt(k)/nu.
// The solver supplies d_gas alpha_gas |U - U_gas| (nutExtra).
class KOmegaSSTSato : public KOmegaSST {
public:
    KOmegaSSTSato(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kOmegaSSTSato"; }
    scalar Cmub() const { return Cmub_; }
    // d_gas alpha_gas |U - U_gas| on cells and boundary faces.
    std::function<void(fv::volScalarField& extra)> nutExtra;
    // Public for nvcc: adds the damped Sato term to nut (cells and faces).
    void addNutExtra() override;

private:
    scalar Cmub_ = 0.6;
};

// k-omega SST scale-adaptive simulation (Menter & Egorov 2010), OpenFOAM
// kOmegaSSTSAS: the Qsas source in the omega equation, limited by the
// LES delta of the coefficient dictionary.
class KOmegaSSTSAS : public KOmegaSST {
public:
    KOmegaSSTSAS(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kOmegaSSTSAS"; }
    // The LES delta follows the mesh (OpenFOAM's LESdelta on a changing mesh).
    void meshMoved() override;
    bool omegaExtraSource(const fv::volScalarField& S2, const fv::volScalarField& F1,
                          Array<scalar>& out) const override;

private:
    scalar Cs_ = 0.11, kappa_ = 0.41, zeta2_ = 3.51, sigmaPhi_ = scalar(2.0 / 3.0), C_ = 2;
    io::Dictionary coeffs_;  // the delta entries
    Array<scalar> delta_;
};

// Wilcox (1998) k-omega, OpenFOAM kOmega: nut = k/omega, with the
// omegaWallFunction and nut wall functions of kOmegaSST.
class KOmega : public KOmegaSST {
public:
    KOmega(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kOmega"; }
    void validate() override;
    void correct(bool finalIter) override;

    // Public for nvcc: nut = k/omega, then the nut wall functions.
    void correctNutKOmega();

private:
    scalar beta_ = 0.072, gamma_ = 0.52, alphaK_ = 0.5, alphaOmega_ = 0.5;
};

// OpenFOAM 13/14 kOmega2006 (Wilcox 2006): k-omega with the cross-diffusion
// term sigmaDo (grad k . grad omega)/omega, the vortex-stretching factor
// fBeta in the omega dissipation and the stress limiter Clim in nut.
// OpenFOAM.com has no such model.
class KOmega2006 : public KOmegaSST {
public:
    KOmega2006(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kOmega2006"; }
    void validate() override;
    void correct(bool finalIter) override;

    // Public for nvcc: nut = k/max(omega, Clim sqrt(2/betaStar) |dev(symm(gradU))|).
    void correctNut2006(const fv::volTensorField& gradU);

private:
    scalar beta0_ = scalar(0.0708), gamma_ = 0.52, Clim_ = 0.875, sigmaDo_ = 0.125, alphaK_ = 0.6, alphaOmega_ = 0.5;
};

// k-omega SST with the Langtry-Menter gamma-ReThetat transition model
// (Langtry & Menter 2009), OpenFOAM kOmegaSSTLM: transport of the
// intermittency gammaInt and the transition-onset momentum-thickness Reynolds
// number ReThetat, which scale the k production and dissipation.
class KOmegaSSTLM : public KOmegaSST {
public:
    KOmegaSSTLM(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kOmegaSSTLM"; }
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "ReThetat") return &ReThetat_;
        if (name == "gammaInt") return &gammaInt_;
        return KOmegaSST::findField(name);
    }

    // Public for nvcc (device lambdas).
    void F1(const fv::volScalarField& CDkOmega, fv::volScalarField& F1) const override;
    void Pk(const Array<scalar>& G, Array<scalar>& out) const override;
    void epsilonByk(const fv::volScalarField& F1, const fv::volTensorField* gradU, Array<scalar>& out) const override;
    // The ReThetat and gammaInt equations, then gammaIntEff.
    void correctReThetatGammaInt(bool finalIter);

    struct LMCoeffs {
        scalar ca1, ca2, ce1, ce2, cThetat, sigmaThetat, lambdaErr;
        label maxLambdaIter;
    };

private:
    LMCoeffs lm_{2, scalar(0.06), 1, 50, scalar(0.03), 2, scalar(1e-6), 10};
    io::FieldData ReThetatData_, gammaIntData_;
    fv::volScalarField ReThetat_, gammaInt_;
    Array<scalar> gammaIntEff_;  // [nCells], 0 until the first correct()
};

// Realizable k-epsilon (Shih et al. 1995), OpenFOAM realizableKE: variable
// Cmu from the strain and rotation invariants, with the k-epsilon wall
// functions.
class RealizableKE : public KEpsilon {
public:
    RealizableKE(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "realizableKE"; }
    void validate() override;
    void correct(bool finalIter) override;

    // Public for nvcc (device lambdas).
    // nut = rCmu k^2/epsilon on cells and boundary faces, then the nut wall
    // functions; S2 = 2|dev(symm(grad U))|^2.
    using KEpsilon::correctNut;
    void correctNut(const fv::volTensorField& gradU);
    void oversetNut(const fv::Overset& ov, const Tensor* gradU);

private:
    scalar A0_ = 4.0;
};

// v2-f (Lien & Kalitzin 2001), OpenFOAM v2f: k, epsilon, v2 and the
// elliptic relaxation function f.
class V2f : public KEpsilon {
public:
    V2f(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "v2f"; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "v2") return &v2_;
        if (name == "f") return &f_;
        return KEpsilon::findField(name);
    }

    // Public for nvcc (device lambdas).
    // nut = min(CmuKEps k^2/epsilon, Cmu v2 Ts), then the nut wall functions.
    void correctNutV2f();
    // OpenFOAM 13/14 v2f boundEpsilon: epsilon >= CmuKEps k^2/(nutMaxCoeff nu).
    void boundEpsilonV2f13();
    // v2WallFunction and fWallFunction wall-face values.
    void v2WallFunction();
    void fWallFunction();

private:
    struct V2Wall {
        label patch;
        scalar Cv2, Bv2;
    };
    scalar CmuKEps_ = 0.09, CL_ = 0.23, Ceta_ = 70.0, Ceps2_ = 1.9, Ceps3_ = -0.33;
    scalar v2Min_ = std::is_same<scalar, float>::value ? scalar(1e-6) : scalar(1e-15);  // SMALL
    io::FieldData v2Data_, fData_;
    fv::volScalarField v2_, f_;
    std::vector<V2Wall> v2Walls_;
    std::vector<label> fWalls_;
};

// k-epsilon-phit-f (Laurence, Uribe & Utyuzhnikov 2004), OpenFOAM
// kEpsilonPhitF: k, epsilon, phit = v2/k and the elliptic relaxation f.
class KEpsilonPhitF : public KEpsilon {
public:
    KEpsilonPhitF(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kEpsilonPhitF"; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "phit") return &phit_;
        if (name == "f") return &f_;
        return KEpsilon::findField(name);
    }

    // Public for nvcc (device lambdas).
    // nut = Cmu phit k T, then the nut wall functions.
    void correctNutPhitF();
    // T = max(k/epsilon, CT sqrt(nu/epsilon)) on cells and boundary faces.
    void updateT();
    // fWallFunction: f = 0 on its walls.
    void fWallFunction();
    // nut/sigmaPhit (DphitEff with includeNu false).
    fv::volScalarField scaledDiffusivityNoNu() const;

private:
    bool includeNu_ = true;
    scalar Ceps1a_ = 1.4, Ceps1b_ = 1.0, Ceps1c_ = 0.05, Ceps2_ = 1.9, Cf1_ = 1.4, Cf2_ = 0.3;
    scalar CL_ = 0.25, Ceta_ = 110.0, CT_ = 6.0, sigmaPhit_ = 1.0;
    io::FieldData phitData_, fData_;
    fv::volScalarField phit_, f_, T_;
    std::vector<label> fWalls_;
};

// Launder-Sharma low-Reynolds k-epsilon, OpenFOAM LaunderSharmaKE.
class LaunderSharmaKE : public KEpsilon {
public:
    LaunderSharmaKE(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "LaunderSharmaKE"; }
    void validate() override;
    void correct(bool finalIter) override;

    // Public for nvcc (device lambdas).
    // nut = Cmu fMu k^2/epsilon on cells and boundary faces, then the nut
    // wall functions.
    void correctNutLS();
    // OpenFOAM 13's LaunderSharmaKE::boundEpsilon: epsilon >=
    // Cmu k^2/(nutMaxCoeff nu) on cells and boundary faces.
    void boundEpsilonLS();
};

// Sum over the components of |grad(grad(U_i))|^2 (OpenFOAM
// fvc::magSqrGradGrad), on cells.
void magSqrGradGrad(const fv::volVectorField& U, const fv::FvSchemes& schemes, Array<scalar>& out);

// Low-Reynolds k-epsilon models of OpenFOAM v1912's incompressible library
// with wall-distance damping: LamBremhorstKE (Lam & Bremhorst 1981) and
// LienLeschziner (Lien & Leschziner 1993). Production is
// nut (twoSymm(grad U) && grad U) (no dev, no div(U) terms), as in
// OpenFOAM's incompressible-only models.
class LowReKEpsilon : public KEpsilon {
public:
    enum class Kind { LamBremhorst, LienLeschziner };
    LowReKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs, Kind kind);
    std::string type() const override { return kind_ == Kind::LamBremhorst ? "LamBremhorstKE" : "LienLeschziner"; }
    void validate() override;
    void correct(bool finalIter) override;

    // Public for nvcc (device lambdas).
    // nut = Cmu fMu k^2/epsilon on cells and boundary faces, then the nut
    // wall functions.
    void correctNutLowRe(const Array<scalar>* fMuCells = nullptr, const Array<scalar>* fMuFaces = nullptr);
    void fMuField(Array<scalar>& cells, Array<scalar>& faces) const;
    // Epsilon sources on cells from G: explicit su, implicit sp, and the
    // LienLeschziner extra source E (added separately, as OpenFOAM does).
    void epsilonSources(const Array<scalar>& G, Array<scalar>& su, Array<scalar>& sp, Array<scalar>& e) const;

private:
    Kind kind_;
    scalar kappa_ = 0.41, Anu_ = 0.016, Aeps_ = 0.263, AE_ = 0.00222;
    Array<scalar> yCells_, yBoundary_;
};

// Nonlinear (quadratic and cubic) eddy-viscosity k-epsilon models of
// OpenFOAM v1912's incompressible library: ShihQuadraticKE (Shih, Zhu &
// Lumley 1993) and LienCubicKE (Lien, Chen & Leschziner 1996, with wall
// damping). The anisotropic nonlinearStress adds fvc::div(nonlinearStress)
// to the momentum equation and enters the production G.
class NonlinearKEpsilon : public KEpsilon {
public:
    enum class Kind { ShihQuadratic, LienCubic };
    NonlinearKEpsilon(const ModelContext& mc, const io::Dictionary& coeffs, Kind kind);
    std::string type() const override { return kind_ == Kind::ShihQuadratic ? "ShihQuadraticKE" : "LienCubicKE"; }
    void validate() override;
    void correct(bool finalIter) override;
    fv::fvVectorMatrix divDevReff(fv::volVectorField& U) const override;

    // Public for nvcc (device lambdas).
    // nut and nonlinearStress from grad(U) on cells and boundary faces,
    // then the nut wall functions.
    void correctNonlinearStress(const fv::volTensorField& gradU);
    // G = (nut twoSymm(grad U) - nonlinearStress) && grad U on cells.
    void production(const fv::volTensorField& gradU, Array<scalar>& G) const;
    // Epsilon sources on cells (as LowReKEpsilon::epsilonSources).
    void epsilonSources(const Array<scalar>& G, Array<scalar>& su, Array<scalar>& sp, Array<scalar>& e) const;

private:
    // yStar + small in fMu and E: SMALL in v1912, DBL_EPSILON in OpenFOAM 13/14.
    scalar yStarSmall() const {
        if (foundation_ && sizeof(scalar) == 8) return std::numeric_limits<scalar>::epsilon();
        return sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    }

    Kind kind_;
    scalar Cmu1_ = 1.25, Cmu2_ = 0.9, Cbeta_ = 1000.0, Cbeta1_ = 3.0, Cbeta2_ = 15.0, Cbeta3_ = -19.0;
    scalar Cgamma1_ = 16.0, Cgamma2_ = 16.0, Cgamma4_ = -80.0, kappa_ = 0.41, Anu_ = 0.0198, AE_ = 0.00375;
    fv::VolField<SymmTensor> nonlinearStress_;
    Array<scalar> yCells_, yBoundary_;
};

// q-zeta low-Reynolds model (Gibson & Dafa'Alla 1995), OpenFOAM v1912
// incompressible qZeta: transports q = sqrt(k) and zeta = epsilon/(2q),
// whose boundary conditions take the types of k and epsilon. k, epsilon
// and nut follow from q and zeta.
class QZeta : public KEpsilon {
public:
    QZeta(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "qZeta"; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "q") return &q_;
        if (name == "zeta") return &zeta_;
        return KEpsilon::findField(name);
    }

    // Public for nvcc (device lambdas).
    // nut = Cmu fMu k^2/epsilon on cells and boundary faces, then the nut
    // wall functions.
    void correctNutQZeta();
    // q = sqrt(k) and zeta = epsilon/(2q) data with k's and epsilon's patch
    // types (inletOutlet with inletValue 0, as OpenFOAM's by-type patches).
    io::FieldData derivedData(const io::FieldData& from, const std::string& name, bool isQ) const;
    // OpenFOAM 13/14 read q and zeta when present (READ_IF_PRESENT; ESI
    // versions never read them); otherwise derivedData.
    io::FieldData startData(const ModelContext& mc, const io::FieldData& from, const std::string& name, bool isQ) const;
    // k = q^2 and epsilon = 2 q zeta (cells and boundary faces).
    void updateKEpsilon();
    // OpenFOAM 13/14 boundZeta: zeta = max(zeta, Cmu q^3/(2 nutMaxCoeff nu))
    // in place of bound(zeta, zetaMin), on the cells and assignable patches.
    void boundZeta13();

private:
    scalar sigmaZeta_ = 1.3;
    bool anisotropic_ = false;
    scalar qMin_, zetaMin_;
    io::FieldData qData_, zetaData_;
    fv::volScalarField q_, zeta_;
};

// k-kl-omega transitional model (Walters & Cokljat 2008), OpenFOAM v1912
// incompressible kkLOmega: turbulent (kt) and laminar (kl) kinetic energy
// and omega, with bypass and natural transition sources. nut starts from
// the nut file (OpenFOAM does not evaluate it on start).
class KkLOmega : public EddyViscosity {
public:
    KkLOmega(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kkLOmega"; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "kt") return &kt_;
        if (name == "kl") return &kl_;
        if (name == "omega") return &omega_;
        return EddyViscosity::findField(name);
    }

    struct Coeffs {
        scalar A0 = 4.04, As = 2.12, Av = 6.75, Abp = 0.6, Anat = 200, Ats = 200, CbpCrit = 1.2, Cnc = 0.1,
               CnatCrit = 1250, Cint = 0.75, CtsCrit = 1000, CrNat = 0.02, C11 = 3.4e-6, C12 = 1.0e-10, CR = 0.12,
               CalphaTheta = 0.035, Css = 1.5, CtauL = 4360, Cw1 = 0.44, Cw2 = 0.92, Cw3 = 0.3, CwR = 1.5,
               Clambda = 2.495, CmuStd = 0.09, Prtheta = 0.85, Sigmak = 1, Sigmaw = 1.17;
        scalar kMin = rasMinDefault(), omegaMin = rasMinDefault();
        // ROOTVSMALL: v1912 1e-150, OpenFOAM 13 sqrt(DBL_MIN).
        scalar rootVSmall = io::foundationDialect() && sizeof(scalar) == 8
                                ? scalar(1.4916681462400413e-154)
                                : (sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150));
    };

    // Public for nvcc (device lambdas).
    // Model terms from the current kt, kl, omega and grad(U): on cells and
    // boundary faces nutNew = nuts + nutl and alphaTEff; on cells the
    // production and transition terms (Pkt, Pkl, Rbp, Rnat), the omega
    // sources (su, sp, susp) and the omega wall term.
    void modelTerms(const fv::volTensorField& gradU, fv::volScalarField& alphaT, fv::volScalarField& nutNew,
                    Array<scalar>& Pkt, Array<scalar>& Pkl, Array<scalar>& R, Array<scalar>& omegaSu,
                    Array<scalar>& omegaSp, Array<scalar>& omegaSuSp, Array<scalar>& omegaWall) const;
    // alphaT/sigma + nu on cells and boundary faces.
    fv::volScalarField alphaDiffusivity(const std::string& name, const fv::volScalarField& alphaT, scalar sigma) const;
    // nu |grad(sqrt(k))|^2 on cells.
    void dissipationD(const fv::volScalarField& k, Array<scalar>& D) const;
    // kSum_ = kt + kl (public for nvcc: it holds a device lambda).
    void updateKSum();

private:
    Coeffs c_;
    io::FieldData ktData_, klData_, omegaData_;
    fv::volScalarField kt_, kl_, omega_;
    fv::volScalarField kSum_;  // kt + kl: OpenFOAM's k() for nutkWallFunction walls
    Array<scalar> yCells_, yBoundary_;
};

// Spalart-Allmaras one-equation model (without the ft2 term), OpenFOAM
// SpalartAllmaras: transport of nuTilda, nut = nuTilda fv1.
class SpalartAllmaras : public EddyViscosity {
public:
    SpalartAllmaras(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "SpalartAllmaras"; }
    bool supportsMeshMotion() const override { return true; }
    // The wall distance follows the mesh.
    void meshMoved() override;
    void recomputeWallDistance() override;
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;

    const fv::volScalarField& nuTilda() const { return nuTilda_; }
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "nuTilda") return &nuTilda_;
        return EddyViscosity::findField(name);
    }

    // Public for nvcc (device lambdas).
    // nut = nuTilda fv1(chi) on cells and boundary faces, then the nut wall
    // functions. With lagged (OpenFOAM 13/14 correct()), fv1 is the one
    // stored before the nuTilda solve (fv1Cells_/fv1Faces_).
    void correctNut(bool lagged = false);
    // fv1(chi) of the current nuTilda into fv1Cells_/fv1Faces_.
    void storeFv1();
    // Wall distance of the cells.
    const Array<scalar>& yCells() const { return y_; }
    // Wall distance of the boundary faces (OpenFOAM's wallDist y boundary
    // values; SMALL on the walls with advectionDiffusion).
    const std::vector<scalar>& yBoundary() const { return yBoundary_; }

    struct Coeffs {
        scalar sigmaNut, kappa, Cb1, Cb2, Cw1, Cw2, Cw3, Cv1, Cs;
        // v2412's trip term ft2 = Ct3 exp(-Ct4 chi^2) (switch ft2, off by
        // default; v1912 and OpenFOAM 13/14 have none).
        scalar Ct3 = scalar(1.2), Ct4 = scalar(0.5);
        bool ft2 = false;
    };
    const Coeffs& coeffs() const { return c_; }

protected:
    Coeffs c_{scalar(0.66666), scalar(0.41), scalar(0.1355), scalar(0.622), 0,
              scalar(0.3),     scalar(2.0),  scalar(7.1),    scalar(0.3)};
    io::FieldData nuTildaData_;
    fv::volScalarField nuTilda_;
    fv::volScalarField kZero_;  // k for nutkWallFunction patches (SA defines no k)
    Array<scalar> y_;
    std::vector<scalar> yBoundary_;
    Array<scalar> fv1Cells_, fv1Faces_;
};

// kL (OpenFOAM v2412 atmosphericModels): one-equation k model with the
// length scale L from the wall distance and the stratification, for
// buoyant atmospheric boundary layers (needs T and constant/g).
class KL : public EddyViscosity {
public:
    KL(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kL"; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "k") return &k_;
        if (name == "L") return &L_;
        if (name == "Rt") return &Rt_;
        return EddyViscosity::findField(name);
    }

    // Public for nvcc (device lambdas).
    // nut = Cmu(Rt) sqrt(k) L on cells and boundary faces, then the nut wall
    // functions.
    void correctNut();
    // L from the stratification (cells), then L = min(L, Lmax) everywhere.
    void stratify(const fv::volScalarField& fBV);
    void canopyFields(const scalar*& Cdi, const scalar*& Cdb, const scalar*& LADi, const scalar*& LADb) const;

    struct Coeffs {
        scalar kappa = 0.41, sigmak = 1.0, beta = 3.3e-3, Cmu0 = 0.556, Lmax = 1e15, CbStable = 0.25, CbUnstable = 0.35;
    };

protected:
    Coeffs c_;
    io::FieldData kData_, LData_, RtData_;
    bool LRead_ = false, RtRead_ = false;
    fv::volScalarField k_, L_, Rt_;
    Array<scalar> y_;
    Vec3 g_{0, 0, 0};
    scalar kMin_ = 1e-15, epsilonMin_ = 1e-15;
};

// Base of the Reynolds-stress RAS models (OpenFOAM ReynoldsStress): the
// symmetric stress tensor R (read from <time>/R) is solved for, nut (read
// from <time>/nut) is kept for the wall functions and the implicit part of
// the momentum diffusion, and the momentum stress term is
//   laplacian(nut, U) + div(R) - div(nu dev2(T(grad(U)))) - laplacian(nuEff, U)
// with the first three terms explicit; a couplingFactor cf (0 to 1) moves
// cf nut grad(U) from the laplacian into the divergence term.
class ReynoldsStress : public EddyViscosity {
public:
    ReynoldsStress(const ModelContext& mc, const io::Dictionary& coeffs, const std::string& model);
    // Compressible: OpenFOAM's DivDevRhoReff (every term weighted by rho).
    fv::fvVectorMatrix divDevReff(fv::volVectorField& U) const override;
    // OpenFOAM 13 form (Foundation cases): the stress as a face flux.
    fv::fvVectorMatrix divDevTau13(fv::volVectorField& U, const fv::volTensorField& gradU,
                                   const fv::GradScheme& gs) const;
    bool modelStress() const override { return true; }
    const fv::VolField<SymmTensor>& R() const { return R_; }
    const fv::volScalarField& k() const { return k_; }
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "k") return &k_;
        return EddyViscosity::findField(name);
    }

    // Public for nvcc (device lambdas).
    // R = max(R, (kMin, -GREAT, -GREAT, kMin, -GREAT, kMin)) on cells and
    // boundary faces (OpenFOAM boundNormalStress).
    void boundNormalStress();
    // Appends R_0 (backward/Crank-Nicolson ddt) after out[rIndex], R's data.
    void appendROldTime(std::vector<io::FieldData>& out, std::size_t rIndex) const;
    // R on the wall faces = -2 nut_w dev(symm(n snGrad(U))) (OpenFOAM
    // correctWallShearStress); kept until R's next boundary update.
    void correctWallShearStress();
    // k = tr(R)/2 on cells and boundary faces.
    void updateK();
    // Relaxation and solution of the R equation with the "R[Final]" settings.
    void relaxR(fv::FvMatrix<SymmTensor>& eqn, bool finalIter) const;
    void solveR(fv::FvMatrix<SymmTensor>& eqn, bool finalIter);
    // ddt(R) + div(phi, R) - laplacian(D, R) with the case schemes.
    fv::FvMatrix<SymmTensor> transportMatrixR(const fv::VolField<SymmTensor>& D);
    // (C (k/epsilon)) R + nu I on cells and boundary faces (OpenFOAM's DREff,
    // DepsilonEff and the DeardorffDiffStress diffusivity).
    // rhoWeighted: alpha*rho times that when compressible, named (rho*<name>).
    fv::VolField<SymmTensor> stressDiffusivity(const std::string& name, scalar C, const fv::volScalarField& epsilon,
                                               bool rhoWeighted = false) const;

protected:
    io::FieldData RData_;
    fv::VolField<SymmTensor> R_;
    fv::volScalarField k_;
    scalar kMin_ = rasMinDefault(), epsilonMin_ = rasMinDefault();
    scalar couplingFactor_ = 0;
    std::vector<label> wallPatches_;  // patches of type wall
};

// Launder-Reece-Rodi (OpenFOAM LRR) and Speziale-Sarkar-Gatski (OpenFOAM
// SSG) Reynolds-stress models with the epsilon equation, epsilonWallFunction
// and nutkWallFunction; LRR with the Gibson-Launder wall reflection.
class LRR : public ReynoldsStress {
public:
    LRR(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return ssg_ ? "SSG" : "LRR"; }
    bool supportsMeshMotion() const override { return true; }
    // The wall distance and normals of the wall reflection follow the mesh.
    void meshMoved() override;
    void validate() override { correctNut(); }
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField& epsilon() const { return epsilon_; }
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "epsilon") return &epsilon_;
        return ReynoldsStress::findField(name);
    }

    // Public for nvcc (device lambdas).
    // nut = Cmu k^2/epsilon, then the nut wall functions; updates nuEff.
    void correctNut();
    void boundEpsilon13();
    // The production tensor P = -twoSymm(R & grad(U)) and G = |tr(P)|/2.
    void production(const Array<Tensor>& gradU, Array<SymmTensor>& P, Array<scalar>& G) const;
    // ddt(epsilon) + div(phi, epsilon) - laplacian(D, epsilon).
    fv::fvScalarMatrix epsilonMatrix(const fv::VolField<SymmTensor>& D);
    // Epsilon sources Ceps1 G eps/k (explicit) and Ceps2 eps/k (implicit).
    void epsilonSources(const Array<scalar>& G, Array<scalar>& sp, Array<scalar>& su) const;
    // P *= min(G/(|tr(P)|/2 + SMALL), 1) once per wall face of each cell.
    void limitWallProduction(Array<SymmTensor>& P, const Array<scalar>& G) const;
    // Sources of the R equation: implicit coefficient and explicit source.
    void stressSources(const Array<Tensor>& gradU, const Array<SymmTensor>& P, const Array<scalar>& G,
                       Array<scalar>& sp, Array<SymmTensor>& su) const;

protected:
    struct SSGTag {};
    LRR(const ModelContext& mc, const io::Dictionary& coeffs, SSGTag);

    bool ssg_ = false;
    scalar Cmu_ = 0.09, C1_ = 1.8, C2_ = 0.6, Ceps1_ = 1.44, Ceps2_ = 1.92, Cs_ = 0.25, Ceps_ = 0.15;
    bool wallReflection_ = true;
    scalar kappa_ = 0.41, Cref1_ = 0.5, Cref2_ = 0.3;
    scalar C1s_ = 1.8, C3_ = 0.8, C3s_ = 1.3, C4_ = 1.25, C5_ = 0.4;  // SSG
    io::FieldData epsData_;
    fv::volScalarField epsilon_;
    std::vector<label> epsWallPatches_;
    Array<scalar> yWall_;      // wall distance of the cells (wall reflection)
    Array<Vec3> nWall_;        // nearest-wall normal of the cells (wall reflection)
    Array<label> nWallFaces_;  // wall faces of each cell

private:
    void setup(const ModelContext& mc, const io::Dictionary& coeffs);
};

// Speziale-Sarkar-Gatski, OpenFOAM SSG.
class SSG : public LRR {
public:
    SSG(const ModelContext& mc, const io::Dictionary& coeffs) : LRR(mc, coeffs, SSGTag{}) {}
};

}  // namespace vela::models
