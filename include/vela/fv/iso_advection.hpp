// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Geometric VOF advection with isosurfaces (the isoAdvector method of
// Roenby, Bredmose and Jasak 2016, as in OpenFOAM v1912's isoAdvection):
//
//  * the phase fraction is interpolated to the mesh points (inverse
//    distance); in each interface cell (surfCellTol < alpha < 1 -
//    surfCellTol) the isovalue of that point field whose isosurface cuts
//    the cell into the right fluid volume is found (bracketing over the
//    cell's point values, a cubic fit through four cuts, Newton, then
//    secant iterations);
//  * the isoface (centre, unit normal) moves with the velocity interpolated
//    to its centre; across each downwind face the fluid volume of the time
//    step is the time integral of the submerged face area swept by the
//    moving face-interface line;
//  * other faces take the upwind volume phi alpha_upwind dt; cells that
//    over- or undershoot pass the surplus on through their downwind faces
//    (nAlphaBounds passes), then alpha is optionally snapped and clipped.
//
// Everything here is host code on PolyMesh numbering: the interface cells
// are few and irregular. Floating-point operations follow OpenFOAM's order
// where it matters for agreement to round-off.

#include <memory>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"
#include "vela/core/vector.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/remote_cells.hpp"
#include "vela/parallel/shared_points.hpp"

namespace vela::functionObjects {
class CellPointInterpolation;
}

namespace vela::fv {

class FvContext;

class IsoAdvection {
public:
    struct Controls {
        label nAlphaBounds = 3;
        scalar isoFaceTol = scalar(1e-8);
        scalar surfCellTol = scalar(1e-8);
        scalar snapTol = 0;
        bool clip = true;
        // Interface normals from grad(alpha) (normalised and smoothed
        // through the points) instead of point-interpolated alpha.
        bool gradAlphaNormal = false;
        // OpenFOAM v2412's isoAdvection (geometricVoF library), used by
        // advectV2412(): surface cells whose cut fails are left out, faces
        // with a zero flux count as downwind, the stationary-isoface and
        // arrival-time tolerances of its cutFaceAdvect.
        bool v2412 = false;
        // v2412 reconstructionScheme gradAlpha (PLIC): in each surface cell
        // a plane normal to the least-squares gradient of alpha over the
        // cells (and boundary faces) sharing a point with it, placed to cut
        // the cell's fluid volume. Needs v2412.
        bool plicGradAlpha = false;
        // v2412 reconstructionScheme plicRDF: PLIC normals iterated from
        // the gradient of the reconstructed distance function (signed
        // distances of the cells near the interface to the neighbouring
        // PLIC planes); the first guess comes from the last step's planes
        // seen from C - U dt (interpolateNormal) or from grad(alpha). The
        // planes persist between steps. Needs v2412.
        bool plicRDF = false;
        scalar rdfTol = scalar(1e-6);
        scalar rdfRelTol = scalar(0.1);
        label rdfIterations = 5;
        bool rdfInterpolateNormal = true;
    };

    IsoAdvection(const PolyMesh& mesh, const Controls& controls);
    ~IsoAdvection();

    // One advection step of length dt. alpha: cell values (updated in
    // place, before any boundary evaluation); alphaB, UB: boundary-face
    // values (index f - nInternalFaces; on coupled patches alphaB holds the
    // neighbour cell values); phi: volumetric flux of every face
    // (empty faces ignored). dVf receives the fluid volume through each face
    // (zero on empty faces).
    struct Stats {
        label nSurfaceCells = 0;
        scalar minBefore = 0, maxBefore = 0;  // alpha before / after the
        scalar minAfter = 0, maxAfter = 0;    // conservative bounding
    };
    Stats advect(std::vector<scalar>& alpha, const std::vector<scalar>& alphaB, const std::vector<Vec3>& U,
                 const std::vector<Vec3>& UB, const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                 const std::vector<scalar>* Vsc0 = nullptr, const std::vector<scalar>* Vsc = nullptr);

    // OpenFOAM v2412's isoAdvection::advect(Sp, Su) on a static mesh:
    // alpha holds the phase fraction the fluxes are reconstructed from (in
    // and out), alphaOld the old-time value of the step (or sub-cycle) of
    // length dt; per cell, alpha = (alphaOld/dt + Su - div(dVf)/dt)/(1/dt -
    // Sp), then the v2412 conservative bounding (surface cells and their
    // face neighbours, overshoots and undershoots in one pass) and the
    // snapping and clipping. Serial, no coupled patches.
    Stats advectV2412(std::vector<scalar>& alpha, const std::vector<scalar>& alphaOld,
                      const std::vector<scalar>& alphaB, const std::vector<Vec3>& U, const std::vector<Vec3>& UB,
                      const std::vector<scalar>& phi, scalar dt, const std::vector<scalar>& Sp,
                      const std::vector<scalar>& Su, std::vector<scalar>& dVf,
                      const std::vector<scalar>* Vsc = nullptr);

    // The mesh points moved (same topology): the geometry, the point
    // interpolation and the cutter follow. On a moving mesh advect() takes
    // the cell volumes Vsc0 and Vsc of fvMesh (V0 and V, or within
    // sub-cycles interpolated to the sub-cycle's start and end): alpha is
    // scaled by Vsc0/Vsc after the isosurface fluxes, before the flux
    // limiting, and surfaceIntegrate divides by Vsc.
    void meshMoved();

    // OpenFOAM v2412's cutCellIso (Controls::v2412) on the point values of
    // alpha (interpolated as advect() does, alphaB as advect() takes it):
    // per cell |isoface area|/V where the isosurface at iso cuts the cell
    // (calcSubCell status 0), else 0 (kineticGasEvaporation's
    // interfaceArea). cut, when given, marks the cut cells.
    std::vector<scalar> isoFaceAreaDensity(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                           scalar iso, std::vector<char>* cut = nullptr);

    // gradAlphaNormal: grad(alpha) of the cells and of the boundary faces
    // (index f - nInternalFaces; non-coupled patches), set before each
    // advect(). As OpenFOAM's normaliseAndSmooth: the cell gradients are
    // normalised (the boundary values are not), interpolated to the points,
    // normalised there and averaged back to the cells with weights
    // 1/|x_point - C|; a surface cell's point values are then the distances
    // (x_point - C) . n of its points from its centre plane. Collective in
    // decomposed runs.
    void setGradAlpha(const std::vector<Vec3>& cellGrad, const std::vector<Vec3>& boundaryGrad);
    const std::vector<scalar>& cellVolumes() const { return geo_.cellVolumes; }
    // v2412 porosity (constant/porosityProperties): the cells' pore fraction.
    // The isoface speed is divided by it, and the advection and the bounding
    // use the pore volume porosity*V. Empty: no porosity.
    void setPorosity(std::vector<scalar> porosity) { porosity_ = std::move(porosity); }
    // v2412: the interface of the last reconstruction (the start of the
    // last advect), per cell: the isoface (or PLIC face) area vector and
    // centre of each cut surface cell, zero elsewhere (OpenFOAM's
    // interfaceNormal/interfaceCentre fields, written with writeFields).
    const std::vector<Vec3>& interfaceNormal() const { return interfaceNormal_; }
    const std::vector<Vec3>& interfaceCentre() const { return interfaceCentre_; }
    // v2412 reconstructionSchemes::surface() (the `interface` sampled
    // surface): in each cell of the last reconstruction with an interface
    // (ascending), the cell cut by the plane through interfaceCentre with
    // normal -interfaceNormal (cutCellPLIC); the face's points in the order
    // of their angle about its centre (cutCell::calcIsoFacePointsFromEdges).
    void interfaceSurface(std::vector<label>& cells, std::vector<std::vector<Vec3>>& faces) const;
    // v2412 reconstructionSchemes::reconstruct outside the advection (the
    // `interface` surface reconstructs once more, from the alpha at the
    // end of the step): interfaceNormal/interfaceCentre and plicRDF's
    // planes, which the next step's reconstruction starts from.
    void reconstructV2412(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                          const std::vector<Vec3>& U, scalar dt);
    // plicRDF: the reconstructed distance function of the last
    // reconstruction (cells; boundary faces, index f - nInternalFaces),
    // OpenFOAM's RDF field (written at every write time). Empty before.
    const std::vector<scalar>& rdf() const { return rdf_; }
    const std::vector<scalar>& rdfBoundary() const { return rdfB_; }
    const Controls& controls() const { return controls_; }
    // v2412 dynamicRefineFvMesh: interIsoFoam reconstructs the interface
    // before the mesh update (plicRDF: the planes and RDF of this step,
    // which the advection's own reconstruction then starts from).
    void reconstructBeforeMeshUpdate(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                                     const std::vector<Vec3>& U, scalar dt);
    // plicRDF's planes (area vector, centre per cell; zero off the
    // interface), mapped through a refinement and restored on the new mesh.
    const std::vector<Vec3>& plicNormals() const { return rdfNormal_; }
    const std::vector<Vec3>& plicCentres() const { return rdfCentre_; }
    void restorePlicState(std::vector<Vec3> normal, std::vector<Vec3> centre, std::vector<scalar> rdf,
                          std::vector<scalar> rdfB);
    // plicRDF::mapAlphaField: alpha of each cell with a plane = the plane's
    // submerged volume fraction (others keep theirs).
    void mapAlphaField(std::vector<scalar>& alpha);
    // plicRDF's first planes (its constructor), on the current mesh.
    void initPlicRdf(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB);

    // Decomposed runs: the processor patches. As OpenFOAM's
    // syncProcPatches, the volume through a processor face computed by one
    // side (isoface flux of its surface cell, or a bounding correction)
    // replaces the other side's (with the opposite sign); the bounds and
    // counts are global. Every processor must call advect().
    void setProcessorPatches(std::vector<parallel::ProcessorPatch> patches);

    // fvc::surfaceIntegrate in OpenFOAM's summation order (internal faces,
    // then the non-empty boundary faces), divided by the cell volumes
    // (Vsc during a moving-mesh advect()).
    std::vector<scalar> surfaceIntegrate(const std::vector<scalar>& faceValues) const;

    // advect / advectV2412 (Sp = Su = 0) with the fields on the device in
    // the FvContext's numbering: the point values, upwind volumes, surface
    // cell search, divergence, update and bounds run on the device; only
    // the surface cells are cut on the host, and the conservative bounding
    // runs there on the cells around them. The same results as the host
    // version. deviceCapable(): static meshes whose coupled patches are
    // processor and plain cyclic ones, without porosity and the
    // gradAlphaNormal / PLIC normals (the rest stays on the host).
    // VELA_ISO_HOST=1 turns it off.
    bool deviceCapable(const FvContext& ctx) const;
    Stats advectDevice(const FvContext& ctx, Array<scalar>& alpha, const Array<scalar>& alphaB, const Array<Vec3>& U,
                       const Array<Vec3>& UB, const Array<scalar>& phi, scalar dt, Array<scalar>& dVf);

private:
    std::vector<scalar> porosity_;
    scalar poreVolume(label c) const {
        const scalar V = geo_.cellVolumes[static_cast<std::size_t>(c)];
        return porosity_.empty() ? V : V * porosity_[static_cast<std::size_t>(c)];
    }
    struct Cutter;
    std::vector<Vec3> interfaceNormal_, interfaceCentre_;
    struct BoundaryFace {
        label f;
        Vec3 x0, n0;
        scalar Un0, f0;
    };
    // The fluxes through the downwind faces of the cell just cut (boundary
    // faces queued in bsFaces); cutFaces collects the faces written.
    void cutCellFaceFluxes(Cutter& cut, label c, const std::vector<Vec3>& U, const std::vector<Vec3>& Up,
                           const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf,
                           std::vector<char>* checkBounding, std::vector<BoundaryFace>& bsFaces,
                           std::vector<label>* cutFaces) const;
    void boundaryFaceFluxes(const std::vector<BoundaryFace>& bsFaces, const std::vector<scalar>& phi, scalar dt,
                            std::vector<scalar>& dVf, std::vector<label>* cutFaces) const;
    // Cuts the listed cells (ascending) at their volume fraction: the
    // default (point-value) normals. Returns the cells cut (v2412).
    std::vector<label> cutCells(const std::vector<label>& cells, const std::vector<scalar>& alpha,
                                const std::vector<Vec3>& U, const std::vector<Vec3>& Up, const std::vector<scalar>& phi,
                                scalar dt, std::vector<scalar>& dVf, std::vector<label>& cutFaces);
    // The cells limitFluxes (v1912) / limitFluxesV2412 bound around the
    // surface cells, ascending; facesOf: all faces of a cell list.
    std::vector<label> boundingCellsV1912(const std::vector<label>& surfCells) const;
    std::vector<label> boundingCellsV2412(const std::vector<label>& surfCells) const;
    std::vector<label> facesOf(const std::vector<label>& cells) const;
    // The cutter's point values at the listed points (the others keep theirs).
    void setCutPointValues(const std::vector<label>& points, const std::vector<scalar>& values);
    std::vector<label> faceCellsOf(const std::vector<label>& faces) const;
    void boundFromAboveCells(const std::vector<scalar>& a, const std::vector<scalar>& phi, scalar dt,
                             std::vector<scalar>& dVf, const std::vector<label>& cells,
                             std::vector<label>& correctedFaces) const;
    void boundPassV2412(std::vector<scalar>& alpha, const std::vector<scalar>& alphaOld, const std::vector<scalar>& Sp,
                        const std::vector<scalar>& Su, const std::vector<scalar>& phi, scalar dt,
                        std::vector<scalar>& dVf, std::vector<scalar>& corr, const std::vector<label>& cells,
                        std::vector<char>& updated, std::vector<label>* changedCells,
                        std::vector<label>* changedFaces) const;
    struct DeviceState;
    struct DeviceStateDelete {
        void operator()(DeviceState* d) const;
    };
    std::unique_ptr<DeviceState, DeviceStateDelete> dev_;
    DeviceState& deviceState(const FvContext& ctx);

    label timeIntegratedFlux(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                             const std::vector<Vec3>& U, const std::vector<Vec3>& UB, const std::vector<scalar>& phi,
                             scalar dt, std::vector<scalar>& dVf, std::vector<char>& checkBounding,
                             std::vector<label>* surfCells = nullptr);
    void upwindVolumes(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                       const std::vector<scalar>& phi, scalar dt, std::vector<scalar>& dVf) const;
    // v2412 limitFluxes/boundFlux with the alpha sources.
    void limitFluxesV2412(std::vector<scalar>& alpha, const std::vector<scalar>& alphaOld,
                          const std::vector<scalar>& Sp, const std::vector<scalar>& Su, const std::vector<scalar>& phi,
                          scalar dt, std::vector<scalar>& dVf, const std::vector<label>& surfCells) const;
    // plicGradAlpha: the least-squares gradient of alpha at cell c (zoneCPC
    // stencil, polyDegree1 fit in the geometric directions).
    Vec3 lsGradient(label c, const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB);
    void buildStencil();
    bool cutSurfaceCell(label c, const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB);
    // A PLIC plane with normal n (any length) cutting cell c into the
    // volume fraction a1: its area vector (pointing into the fluid, as
    // OpenFOAM's normal_) and centre, zero when the cell is not cut.
    void plicPlane(label c, scalar a1, Vec3 n, Vec3& area, Vec3& centre);
    // plicRDF: rebuild rdfNormal_/rdfCentre_ from alpha (start of advect).
    void reconstructPlicRdf(const std::vector<scalar>& alpha, const std::vector<scalar>& alphaB,
                            const std::vector<Vec3>& U, scalar dt);
    void constructRdf(const std::vector<char>& nextToInterface);
    void limitFluxes(const std::vector<scalar>& alpha, const std::vector<scalar>& phi, scalar dt,
                     std::vector<scalar>& dVf, const std::vector<char>& checkBounding, Stats& stats) const;
    void boundFromAbove(const std::vector<scalar>& a, const std::vector<scalar>& phi, scalar dt,
                        std::vector<scalar>& dVf, const std::vector<char>& checkBounding,
                        std::vector<label>& correctedFaces) const;
    scalar netFlux(const std::vector<scalar>& dVf, label cell) const;
    bool emptyFace(label f) const { return f >= nInternal_ && faceEmpty_[static_cast<std::size_t>(f - nInternal_)]; }

    const PolyMesh& mesh_;
    Controls controls_;
    MeshGeometry geo_;
    std::vector<scalar> magSf_;
    label nInternal_ = 0;
    std::vector<char> faceEmpty_;                     // per boundary face
    std::vector<char> faceCoupled_;                   // per boundary face
    // v2412: per boundary face of a cyclic patch, its neighbour patch's
    // face (global numbering); -1 elsewhere.
    std::vector<label> cyclicNbr_;
    std::vector<label> cellFaceOffsets_, cellFaces_;  // OpenFOAM cells() order
    std::vector<label> cellPointOffsets_, cellPoints_;
    std::vector<label> cellCellOffsets_, cellCells_;
    std::unique_ptr<functionObjects::CellPointInterpolation> interp_;
    std::unique_ptr<Cutter> cutter_;
    const std::vector<scalar>* vsc_ = nullptr;
    std::vector<Vec3> cellN_;  // gradAlphaNormal: smoothed cell normals
    // plicGradAlpha: per cell the stencil (cells, then nCells + boundary
    // face index), the geometric directions.
    std::vector<label> stencilOffsets_, stencil_;
    // v2412 zoneDistribute across cyclics: per cell its cyclic patches (as
    // face cells), each patch's separation (neighbour minus own), per patch
    // a flag per cell of being one of its face cells, and the cells
    // sharing a point with each cell (local, not across a cyclic).
    std::vector<std::vector<label>> cellCyclicPatches_;
    std::vector<Vec3> cyclicSeparation_;
    std::vector<label> cyclicNbrPatch_;
    std::vector<std::vector<char>> cyclicFaceCell_;
    std::vector<label> localNbrOffsets_, localNbrs_;
    // The position x of stencil entry e (a cell) as seen from cell c.
    Vec3 stencilPosition(label c, label e, const Vec3& x) const;
    bool geomD_[3] = {true, true, true};
    // plicRDF state: per cell the plane (area into the fluid, centre), the
    // distance function and its boundary values (calculated patches; the
    // mirror patches take the cell value), kept between reconstructions.
    std::vector<Vec3> rdfNormal_, rdfCentre_;
    std::vector<scalar> rdf_, rdfB_;
    std::vector<char> rdfMirror_;  // per boundary face: symmetry/wedge
    bool rdfReady_ = false;
    std::vector<parallel::ProcessorPatch> procPatches_;
    // v2412 zoneCPCStencil on a decomposed mesh: the stencil also holds the
    // cells and boundary faces of other processors that share a point with
    // the cell. Stencil entries from remoteCellBase_ are remote cells (slot
    // e - remoteCellBase_), from remoteBFaceBase_ remote boundary faces.
    // Their positions are fetched once, their values before each use
    // (fetchRemote*, collective).
    label remoteCellBase_ = 0, remoteBFaceBase_ = 0;
    std::unique_ptr<parallel::SharedPoints> sharedPoints_;
    std::unique_ptr<parallel::RemoteCells> remoteCells_, remoteBFaces_;
    std::vector<Vec3> remoteCC_, remoteFC_;
    std::vector<scalar> remoteCellVals_, remoteBFVals_;
    std::vector<Vec3> remoteNormal_, remoteCentre_;
    bool remoteStencil() const { return remoteCells_ != nullptr; }
    void buildRemoteStencil(const std::vector<std::vector<label>>& pointCells,
                            const std::vector<std::vector<label>>& pointBFaces);
    void fetchRemoteValues(const std::vector<scalar>& cells, const std::vector<scalar>& bfaces);
    void fetchRemotePlanes();
    // Stencil entry e (not a local boundary face): its cell centre.
    bool stencilIsCell(label e) const {
        return e < mesh_.nCells || (e >= remoteCellBase_ && e < remoteBFaceBase_ && remoteStencil());
    }
    // OpenFOAM's syncFaceList with orEqOp on the processor faces (flags per
    // boundary face). Collective.
    void orProcFaces(std::vector<char>& faceFlags) const;
    // syncProcPatches returning the faces whose values came from the
    // neighbour (v2412 limitFluxes' synced faces).
    std::vector<label> syncProcPatchesFaces(std::vector<scalar>& dVf) const;
    std::vector<char> procFace_;          // per boundary face
    mutable std::vector<char> procMark_;  // per boundary face: send at the next sync
    void markProc(label f) const {
        if (f >= nInternal_ && !procFace_.empty() && procFace_[static_cast<std::size_t>(f - nInternal_)])
            procMark_[static_cast<std::size_t>(f - nInternal_)] = 1;
    }
    // received: the faces whose values came from the other side.
    void syncProcPatches(std::vector<scalar>& dVf, std::vector<label>* received = nullptr) const;
};

}  // namespace vela::fv
