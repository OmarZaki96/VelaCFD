// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// overPimpleDyMFoam (OpenFOAM v1912): pimpleFoam on overset meshes.
//
// Each time step:
//  - the mesh moves (dynamicOversetFvMesh with a solid-body motion), the
//    inverseDistance stencil is recomputed and U and p are interpolated
//    in their interpolated cells;
//  - cellMask is 0 in hole cells, 1 elsewhere, faceMask its face minimum
//    (localMin); Uf keeps its value on faces of the old mask and takes
//    interpolate(U) on the others, phi = (Sf & Uf) faceMask, relative to
//    the mesh motion;
//  - PISO/PIMPLE as pimpleFoam with: rAU interpolated in the interpolated
//    cells, the ddtCorr flux correction masked by the old face mask, the
//    pressure equation solved with the overset rows (vela/fv/overset.hpp),
//    U = cellMask (HbyA - rAU grad p) (v2412: reconstruct(pEqn.flux()/rAUf)) followed by its interpolation, and
//    phi masked after each corrector.
#include <iostream>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "overset_common.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/values.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmallOverset = scalar(1e-15);

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

void cellMaskKernel(label n, const label* types, scalar* mask, scalar* interp) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            mask[c] = types[c] == overset::hole ? scalar(0) : scalar(1);
            interp[c] = types[c] == overset::interpolated ? scalar(0) : scalar(1);
        });
}

void faceMaskKernel(const fv::FvView v, const scalar* cm, scalar* fm) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            const scalar o = cm[v.m.owner[f]];
            fm[f] = f < v.m.nInternalFaces ? minS(o, cm[v.m.neighbour[f]]) : o;
        });
}

// Uf = faceMaskOld Uf + (1 - faceMaskOld) interpolate(U); phi = (Sf & Uf)
// faceMask (zero on empty faces).
void blendUfKernel(const fv::FvView v, const scalar* fmo, const scalar* fm, const Vec3* ui, Vec3* uf, scalar* phi) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                phi[f] = 0;
                return;
            }
            const Vec3 u = fmo[f] * uf[f] + (scalar(1) - fmo[f]) * ui[f];
            uf[f] = u;
            phi[f] = dot(v.m.Sf[f], u) * fm[f];
        });
}

void scaleKernel(label n, const scalar* m, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] *= m[i]; });
}

void courantSumKernel(const fv::FvView v, const scalar* phi, const scalar* fm, scalar* out) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(fm ? fm[f] * phi[f] : phi[f]);
            }
            out[c] = s;
        });
}

// out = s h (n cells).
void scaleKernel(label n, const scalar* s, const Vec3* h, Vec3* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = s[i] * h[i]; });
}

void reciprocalKernel(label n, const scalar* a, scalar* r) {
    parallel_for(n, VELA_LAMBDA(label c) { r[c] = scalar(1) / a[c]; });
}

// HbyA = rAU H; boundary rAU_b H_owner (OpenFOAM: H extrapolated, rAU's
// boundary from before the interpolation).
void hbyaKernel(const fv::FvView v, const scalar* ri, const scalar* rb, const Vec3* h, Vec3* hb, Vec3* hbb) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { hb[c] = ri[c] * h[c]; });
    parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { hbb[b] = rb[b] * h[v.m.owner[v.m.nInternalFaces + b]]; });
}

void patchInternalKernel(const fv::FvView v, label start, label n, const Vec3* vi, Vec3* vb) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            vb[f - v.m.nInternalFaces] = vi[v.m.owner[f]];
        });
}

void copyBoundaryKernel(label n, label b0, const Vec3* src, Vec3* dst) {
    parallel_for(n, VELA_LAMBDA(label k) { dst[b0 + k] = src[b0 + k]; });
}

// ddtCorr of a moving mesh (Euler, fvcDdtUfCorr) times rAUf and the old face
// mask: rAUf fmo coeff (phiUf0 - Sf & U0_f)/dt with phiUf0 = Sf & Uf.oldTime.
void ddtCorrKernel(const fv::FvView v, const Vec3* uf0, const Vec3* uo, const Vec3* uob, const scalar* ri,
                   const scalar* rb, const scalar* fmo, const scalar* fixMask, scalar rDt, scalar* ph) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            const scalar a = v.active(f);
            if (a == 0) return;
            const Vec3 Sf = v.m.Sf[f];
            const scalar phiUf0 = dot(Sf, uf0[f]);
            Vec3 u0;
            scalar r;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                const label P = v.m.owner[f], N = v.m.neighbour[f];
                u0 = w * uo[P] + (scalar(1) - w) * uo[N];
                r = w * ri[P] + (scalar(1) - w) * ri[N];
            } else {
                const label b = f - v.m.nInternalFaces;
                u0 = uob[b];
                r = rb[b];
            }
            const scalar corr = phiUf0 - dot(Sf, u0);
            scalar coeff = scalar(1) - minS(absS(corr) / (absS(phiUf0) + kSmallOverset), scalar(1));
            if (f >= v.m.nInternalFaces) coeff *= fixMask[f - v.m.nInternalFaces];
            ph[f] += r * fmo[f] * coeff * rDt * corr;
        });
}

// U = cellMask (HbyA - rAU grad p): internal, and the right-hand side on
// the boundary faces (cellMask's boundary is its owner value).
void correctUKernel(const fv::FvView v, const scalar* cm, const Vec3* hb, const scalar* ri, const Vec3* g, Vec3* u,
                    const Vec3* hbb, const scalar* rb, const Vec3* gb, Vec3* rhs) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { u[c] = cm[c] * (hb[c] - ri[c] * g[c]); });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { rhs[b] = cm[v.m.owner[v.m.nInternalFaces + b]] * (hbb[b] - rb[b] * gb[b]); });
}

// v2412 decomposed overset: field operations (1/A, rAU*H, ...) compute
// their processor patch values patch by patch from the operands'; only the
// overset patch is evaluated after them (correctLocalBoundaryConditions).
// So those values miss the later passes over the interpolated cells.
// Control: VELA_OVERSET_PROCESSOR_FRESH=1 gives the neighbours' final
// values instead.
bool freshProcessorValues() {
    static const bool fresh = [] {
        const char* e = std::getenv("VELA_OVERSET_PROCESSOR_FRESH");
        return e && std::string(e) == "1";
    }();
    return fresh;
}

struct GhostPinGuard {
    const fv::FvContext& ctx;
    const void* x;
    GhostPinGuard(const GhostPinGuard&) = delete;
    GhostPinGuard& operator=(const GhostPinGuard&) = delete;
    ~GhostPinGuard() {
        if (x) ctx.unpinGhosts(x);
    }
};

// Pins the processor ghosts of the cell array `target` (until
// FvContext::unpinGhosts) to the neighbours' values of `source` (nCells +
// nGhosts entries; its ghosts are filled here). Collective.
template <class T>
void pinProcessorGhosts(const fv::FvContext& ctx, T* source, const T* target) {
    ctx.fillGhosts(source);
    const label np = ctx.nProcessorGhosts();
    std::vector<T> vals(static_cast<std::size_t>(np));
    if (np > 0)
        mem::copyBackendToHost(vals.data(), source + ctx.nCells() + ctx.processorGhostStart(), vals.size() * sizeof(T));
    ctx.pinGhosts(target, ctx.processorGhostStart(), vals);
}

// v2412 overPimpleDyMFoam pEqn: reconstruct(pEqn.flux()/rAUf), rAUf =
// interpolate(rAU) (its boundary values on the boundary faces).
fv::volVectorField reconstructPressureFlux(const fv::volScalarField& rAU, const Array<scalar>& pFlux) {
    const fv::FvContext& ctx = rAU.context();
    const fv::FvView v = ctx.view();
    const auto rAUf = fv::fvc::interpolate(rAU);
    fv::surfaceScalarField q(ctx, "pFlux/rAUf");
    scalar* qo = q.values().data();
    const scalar* fl = pFlux.data();
    const scalar* ra = rAUf.values().data();
    parallel_for(v.nActiveFaces, VELA_LAMBDA(label f) { qo[f] = fl[f] / ra[f]; });
    return fv::fvc::reconstruct(q);
}

void negScaleKernel(label n, const scalar* m, Vec3* g) {
    parallel_for(n, VELA_LAMBDA(label c) { g[c] = -m[c] * g[c]; });
}

void phiMinusKernel(label n, const scalar* a, const scalar* b, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label f) { out[f] = a[f] - b[f]; });
}

overset::InverseDistanceSettings readOversetSettings(const io::Dictionary& schemes) {
    const io::Dictionary* d = schemes.findDict("oversetInterpolation");
    if (!d) throw std::runtime_error("system/fvSchemes: no oversetInterpolation dictionary");
    std::string method = d->get<std::string>("method");
    // v2412 trackingInverseDistance: inverseDistance's stencil with a
    // per-level voxel search (the same cell types and stencils on the
    // v2412 twoSimpleRotors tutorial); the first level's divisions are used.
    const bool tracking = method == "trackingInverseDistance";
    if (tracking) method = "inverseDistance";
    if (method != "inverseDistance" && method != "cellVolumeWeight" && method != "leastSquares") {
        io::refuse("overset", d->path() + "/method: " + method +
                                  " is not supported yet (inverseDistance, leastSquares and cellVolumeWeight are)");
    }
    overset::InverseDistanceSettings s;
    s.method = method;
    s.tracking = tracking;
    s.layerRelax = d->getOrDefault<scalar>("layerRelax", 1);
    if (method == "cellVolumeWeight") return s;
    s.tolerance = d->getOrDefault<scalar>("tolerance", 1e-10);
    if (d->found("searchBox")) {
        io::TokenStream ts(d->lookupStream("searchBox"), d->path() + "/searchBox");
        io::readValue(ts, s.searchBoxMin);
        io::readValue(ts, s.searchBoxMax);
        ts.expectEnd();
        s.hasSearchBox = true;
    }
    if (d->found("searchBoxDivisions")) {
        const Vec3 n =
            tracking ? d->get<std::vector<Vec3>>("searchBoxDivisions").at(0) : d->get<Vec3>("searchBoxDivisions");
        s.hasSearchBoxDivisions = true;
        s.searchBoxDivisions = {static_cast<label>(n.x), static_cast<label>(n.y), static_cast<label>(n.z)};
    }
    s.holeLayers = d->getOrDefault<label>("holeLayers", 0);
    s.useLayer = d->getOrDefault<label>("useLayer", 1);
    s.allowInterpolatedDonors = d->getOrDefault<bool>("allowInterpolatedDonors", true);
    if (d->getOrDefault<bool>("allowHoleDonors", false)) {
        io::refuse("overset", d->path() + "/allowHoleDonors: hole extrapolation stencils are not supported yet");
    }
    return s;
}

// The scalar fields of the momentum transport models (findField names).
constexpr const char* kModelFields[] = {"nut", "k", "epsilon", "omega", "nuTilda", "v2", "f", "kl", "kt", "phit"};

// The overset object of a case: zoneID, the oversetInterpolation settings
// and the names never interpolated (the solvers' createFields.H lists, Vela's
// div(phi) names and oversetInterpolationSuppressed).
std::shared_ptr<fv::Overset> createCaseOverset(const io::Case& c, fv::FvContext& ctx, const std::string& startTime) {
    const io::Dictionary& schemes = c.fvSchemes();
    if (schemes.found("oversetInterpolationRequired")) {
        io::refuse("overset", "system/fvSchemes/oversetInterpolationRequired is not supported yet");
    }
    overset::InverseDistanceSettings settings = readOversetSettings(schemes);
    // OpenFOAM v2412's overset (holeLayers/useLayer exist only there; else
    // the controlDict banner): HbyA interpolated, no ddtCorr, its Courant mask.
    if (schemes.findDict("oversetInterpolation")->found("holeLayers") ||
        schemes.findDict("oversetInterpolation")->found("useLayer") ||
        io::bannerVersion(c.dir() + "/system/controlDict") >= 2412) {
        io::setV2412Dialect(true);
    }
    settings.porousDonors = io::v2412Dialect();
    const io::FieldData z = c.readField("zoneID", startTime);
    const std::vector<double> zv = z.internalValues(static_cast<std::size_t>(ctx.nCells()));
    std::vector<label> zoneID(zv.size());
    for (std::size_t i = 0; i < zv.size(); ++i) zoneID[i] = static_cast<label>(std::lround(zv[i]));
    // A decomposed run: each processor searches its own cells through
    // decomposePar's addressing (the whole-mesh search reads the
    // undecomposed mesh, constant/polyMesh next to the processor
    // directories, and follows its part).
    std::unique_ptr<fv::Overset::Decomposition> dec;
    if (parallel::active()) {
        const std::string gdir = c.dir() + "/constant/polyMesh";
        const std::string ldir = c.dataDir() + "/constant/polyMesh";
        for (const char* f : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing"}) {
            if (!io::fileExists(ldir + "/" + f))
                io::refuse("overset", std::string("overset in a decomposed run needs ") + ldir + "/" + f +
                                          " (written by decomposePar)");
        }
        const bool whole = fv::Overset::wholeMeshSearch(settings);
        if (whole && !io::fileExists(gdir + "/faces"))
            io::refuse("overset", "overset in a decomposed run needs the undecomposed " + gdir);
        dec = std::make_unique<fv::Overset::Decomposition>();
        if (whole) dec->global = io::readPolyMesh(gdir);
        dec->cellAddr = io::readSetLabels(ldir + "/cellProcAddressing");
        dec->pointAddr = io::readSetLabels(ldir + "/pointProcAddressing");
        for (label v : io::readSetLabels(ldir + "/faceProcAddressing")) {
            dec->faceAddr.push_back((v < 0 ? -v : v) - 1);
            dec->addr.faceFlip.push_back(v < 0 ? 1 : 0);
        }
        dec->addr.cellAddr = dec->cellAddr;
        dec->addr.faceAddr = dec->faceAddr;
        dec->addr.pointAddr = dec->pointAddr;
        for (const parallel::ProcessorPatch& pp : parallel::processorPatches(c.polyMesh(), c.meshExtras())) {
            if (pp.referPatch >= 0)
                io::refuse("overset", "overset in a decomposed run: processorCyclic patches are not supported yet");
            dec->addr.procPatches.emplace_back(pp.patchi, pp.neighbProcNo);
        }
        const label nG = whole ? dec->global.nCells : std::numeric_limits<label>::max();
        const label nGP = whole ? static_cast<label>(dec->global.points.size()) : std::numeric_limits<label>::max();
        const label nGF = whole ? dec->global.nFaces() : std::numeric_limits<label>::max();
        bool ok = static_cast<label>(dec->cellAddr.size()) == ctx.nCells() &&
                  static_cast<label>(dec->faceAddr.size()) == c.polyMesh().nFaces() &&
                  static_cast<label>(dec->pointAddr.size()) == c.polyMesh().nPoints();
        for (label x : dec->cellAddr) ok = ok && x >= 0 && x < nG;
        for (label x : dec->pointAddr) ok = ok && x >= 0 && x < nGP;
        for (label x : dec->faceAddr) ok = ok && x >= 0 && x < nGF;
        if (parallel::any(!ok))
            io::refuse("overset",
                       "overset in a decomposed run: the processor addressing does not match the "
                       "processor and undecomposed meshes");
        if (whole) {
            std::vector<int> counts;
            const std::vector<label> all = parallel::allGathervOf(dec->cellAddr, &counts);
            const std::vector<label> allZone = parallel::allGathervOf(zoneID);
            const auto ng = static_cast<std::size_t>(dec->global.nCells);
            dec->cellProc.assign(ng, -1);
            dec->cellLocal.assign(ng, -1);
            dec->zoneID.assign(ng, -1);
            std::size_t k = 0;
            for (std::size_t rank = 0; rank < counts.size(); ++rank)
                for (int i = 0; i < counts[rank]; ++i, ++k) {
                    const auto g = static_cast<std::size_t>(all[k]);
                    dec->cellProc[g] = static_cast<int>(rank);
                    dec->cellLocal[g] = static_cast<label>(i);
                    dec->zoneID[g] = allZone[k];
                }
            if (std::find(dec->cellProc.begin(), dec->cellProc.end(), -1) != dec->cellProc.end())
                io::refuse("overset", "overset in a decomposed run: the processors do not cover the undecomposed mesh");
        }
    }
    auto ov = std::make_shared<fv::Overset>(ctx, std::move(zoneID), settings, std::move(dec));
    // The start time's cellTypes are the stencil's old-time cell types.
    if (c.hasField("cellTypes", startTime)) {
        const io::FieldData t = c.readField("cellTypes", startTime);
        const std::vector<double> tv = t.internalValues(static_cast<std::size_t>(ctx.nCells()));
        std::vector<label> types(tv.size());
        for (std::size_t i = 0; i < tv.size(); ++i) types[i] = static_cast<label>(tv[i]);
        ov->setStartCellTypes(types);
    }
    // createFields.H / createOversetFields.H.
    for (const char* n : {"HbyA", "grad(p)", "surfaceIntegrate(phi)", "surfaceIntegrate(phiHbyA)", "cellMask",
                          "cellDisplacement", "interpolatedCells", "cellInterpolationWeight"}) {
        ov->suppress(n);
    }
    // Vela's names of fvc::div(phi) and fvc::div(phiHbyA) (OpenFOAM's
    // surfaceIntegrate(...) fields above).
    ov->suppress("div(phi)");
    ov->suppress("div(phiHbyA)");
    if (const io::Dictionary* sup = schemes.findDict("oversetInterpolationSuppressed")) {
        for (const std::string& k : sup->keys()) {
            sup->findEntry(k);  // marks the name read
            ov->suppress(k);
        }
    }
    return ov;
}

// dynamicOversetFvMesh::interpolateFields for the momentum transport model's
// fields and their old-time values (OpenFOAM interpolates every registered
// volField; nut has no old time but interpolating it is harmless).
void interpolateModelFields(const fv::Overset& ov, const models::IncompressibleMomentumTransport& turb, label n) {
    for (const char* name : kModelFields) {
        const fv::volScalarField* f = turb.findField(name);
        if (!f) continue;
        auto& m = const_cast<fv::volScalarField&>(*f);
        ov.interpolate(m.internal().data());
        if (m.oldTimeRef().size() >= n) ov.interpolate(m.oldTimeRef().data());
    }
    // OpenFOAM's nuEff() is nut + nu on demand, so it sees the interpolated
    // nut; Vela keeps nuEff as a field.
    if (const auto* ev = dynamic_cast<const models::EddyViscosity*>(&turb)) {
        const_cast<models::EddyViscosity*>(ev)->updateNuEff();
    }
}

void refuseOversetTurbulence(const std::string& solver, const std::string& t) {
    if (t != "Stokes" && t != "kEpsilon") {
        io::refuse("overset", solver + ": turbulence model " + t +
                                  " is not validated on overset meshes yet (laminar and kEpsilon are)");
    }
}

// cellTypes and zoneID, written as dynamicOversetFvMesh::writeObject does.
void writeOversetFields(const fv::FvContext& ctx, const fv::Overset& ov, std::vector<io::FieldData>& data) {
    const overset::CellCellStencil& st = ov.stencil();
    const label nc = ctx.nCells();
    std::vector<scalar> types(static_cast<std::size_t>(nc), scalar(0)), zones(static_cast<std::size_t>(nc));
    if (!st.cellTypes.empty()) {
        for (label c = 0; c < nc; ++c) types[c] = static_cast<scalar>(st.cellTypes[c]);
    }
    for (label c = 0; c < nc; ++c) zones[c] = static_cast<scalar>(ov.zoneID()[c]);
    const std::vector<fv::PatchFieldSpec<scalar>> none;
    const fv::volScalarField ct(ctx, "cellTypes", types, none);
    const fv::volScalarField zi(ctx, "zoneID", zones, none);
    data.push_back(toFieldData(ct, dimensions(0, 0, 0), "zeroGradient"));
    data.push_back(toFieldData(zi, dimensions(0, 0, 0), "zeroGradient"));
}

}  // namespace

namespace detail {
void oversetCellMask(label n, const label* types, scalar* mask, scalar* interp) {
    cellMaskKernel(n, types, mask, interp);
}
void assignHbyAThroughU(const fv::volVectorField& U, fv::volVectorField& HbyA) {
    Vec3* hbb = HbyA.boundary().data();
    for (label i = 0; i < U.nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        const std::string t = pf.type();
        if (t == "symmetry" || t == "symmetryPlane" || t == "wedge" || t == "partialSlip" || t == "fixedNormalSlip" ||
            t == "directionMixed") {
            pf.evaluate(HbyA.internal().data(), hbb);
            continue;
        }
        pf.assign(hbb, hbb);
    }
}

void oversetFaceMask(const fv::FvView v, const scalar* cellMask, scalar* faceMask) {
    faceMaskKernel(v, cellMask, faceMask);
}
std::shared_ptr<fv::Overset> createCaseOverset(const io::Case& c, fv::FvContext& ctx, const std::string& startTime) {
    return solvers::createCaseOverset(c, ctx, startTime);
}
void interpolateModelFields(const fv::Overset& ov, const models::IncompressibleMomentumTransport& turb, label n) {
    solvers::interpolateModelFields(ov, turb, n);
}
void refuseOversetTurbulence(const std::string& solver, const std::string& turbulenceType) {
    solvers::refuseOversetTurbulence(solver, turbulenceType);
}
void writeOversetFields(const fv::FvContext& ctx, const fv::Overset& ov, std::vector<io::FieldData>& data) {
    solvers::writeOversetFields(ctx, ov, data);
}
}  // namespace detail

OversetPimpleSolver::OversetPimpleSolver(const std::string& caseDir, std::ostream& log)
    : PimpleSolver(caseDir, log, [] {
          allowOversetPatches(true);
          Setup s;
          s.movingMesh = true;
          s.overset = true;
          return s;
      }()) {
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overPimpleDyMFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    overset_ = createCaseOverset(case_, *ctx_, startTimeName_);
    ctx_->setOverset(overset_);
    // Before the first move every cell is calculated (no stencil yet).
    const label n = ctx_->nCells();
    cellMask_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
    interpolatedCells_ = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(n + ctx_->nGhosts()), scalar(1)));
    refuseOversetTurbulence("overPimpleDyMFoam", turbulence_->type());
    if (turbulence_->type() != "Stokes") {
        // OpenFOAM builds the stencil of the initial mesh on first use:
        // turbulence->validate()'s nut.correctBoundaryConditions() already
        // interpolates nut in the interpolated cells.
        overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
        turbulence_->validate();
    }
    if (io::v2412Dialect()) {
        // v2412 creates cellMask and interpolatedCells from the initial
        // stencil, so the Courant number before the first step already has
        // its mask (see updateOverset). The maximum matches v2412; the
        // printed mean of this first report is 0.2% off on the cylinder case.
        if (turbulence_->type() == "Stokes") overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
        Array<scalar> m0(n + ctx_->nGhosts()), i0(n + ctx_->nGhosts());
        cellMaskKernel(n + ctx_->nGhosts(), overset_->cellTypesWithGhosts().data(), m0.data(), i0.data());
        cellMask_ = m0.clone();
        interpolatedCells_ = i0.clone();
        masksSet_ = true;
        // cellMask has no old time until correctPhiFaceMask asks for it,
        // after the first step's setCellMask: that step's faceMaskOld is
        // the new mask's (Uf kept on the faces of former holes).
        oldMaskIsNew_ = true;
        // The Courant number before the first step sees cellMask and
        // interpolatedCells built from a stencil that is not computed yet
        // (every cell calculated, both masks 1): phiMask is 2 everywhere and
        // sumPhi is not interpolated.
        courantMask_ = faceMask(Array<scalar>(std::vector<scalar>(n + ctx_->nGhosts(), scalar(2))));
        courantStencilLive_ = false;
    }
}

OversetPimpleSolver::~OversetPimpleSolver() { ctx_->setOverset(nullptr); }

// v2412 CourantNo.H: localMin(cellMask + interpolatedCells), the sum being a
// field operation whose result is interpolated at the acceptors (2 at
// calculated cells and their acceptors, 1 at holes, between next to them).
Array<scalar> OversetPimpleSolver::courantMaskV2412(const Array<scalar>& mask, const Array<scalar>& interp) const {
    const label n = ctx_->nCells() + ctx_->nGhosts();
    Array<scalar> w(n);
    const scalar* cm = mask.data();
    const scalar* ic = interp.data();
    scalar* wp = w.data();
    parallel_for(n, VELA_LAMBDA(label c) { wp[c] = cm[c] + ic[c]; });
    overset_->interpolate(wp);
    ctx_->fillGhosts(wp);
    return faceMask(w);
}

Array<scalar> OversetPimpleSolver::faceMask(const Array<scalar>& cellMask) const {
    const fv::FvView v = ctx_->view();
    Array<scalar> fm(v.m.nFaces);
    faceMaskKernel(v, cellMask.data(), fm.data());
    // v2412: localMin across the overset patches gives 0 there (the
    // absolute flux through them is zero).
    if (io::v2412Dialect()) {
        // On the device (InterSolver::faceMask's form).
        scalar* f = fm.data();
        const label ni = v.m.nInternalFaces;
        for (label i = 0; i < U_->nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U_->patchField(i);
            if (pf.type() != "overset" || pf.size() == 0) continue;
            const label f0 = ni + pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { f[f0 + k] = 0; });
        }
    }
    return fm;
}

void OversetPimpleSolver::updateOverset() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const MeshGeometry g = computeGeometry(*movedMesh_);
    overset_->update(*movedMesh_, g);
    const overset::CellCellStencil& st = overset_->stencil();
    log_ << overset_->method() << " : detected " << st.nZones << " mesh regions\n";
    overset_->printAnalysis(log_);

    // dynamicMotionSolverListFvMesh::update ends with
    // U.correctBoundaryConditions(): with the stencil already moved (a mesh
    // object updated by movePoints), it interpolates U and evaluates its
    // boundary. The old-time U was stored before that.
    U_->correctBoundaryConditions();
    // dynamicOversetFvMesh::interpolateFields: all registered fields' values
    // (not their boundaries), U a second time, U_0 and p once.
    // Decomposed (v2412): U's and p's processor values stay as they are
    // now until their next evaluation.
    if (io::v2412Dialect() && parallel::active() && !freshProcessorValues()) {
        U_->holdProcessorGhostsUntilEvaluated();
        p_->holdProcessorGhostsUntilEvaluated();
    }
    overset_->interpolate(U_->internal().data());
    overset_->interpolate(U_->oldTimeRef().data());
    // v2412: the other registered vector fields too: U's old-old level and
    // Crank-Nicolson's ddt0(U). ddt0(U) appears at the first momentum
    // equation (a restart reads it only then), so not in the first step.
    if (io::v2412Dialect()) {
        if (U_->oldOldTimeRef().size() >= nc) overset_->interpolate(U_->oldOldTimeRef().data());
        auto& cn = U_->crankNicolsonState();
        if (!oldMaskIsNew_ && cn.steps > 0 && cn.ddt0.size() >= nc) overset_->interpolate(cn.ddt0.data());
    }
    // v2412, first step of a run without a stored U_0: U has no old time
    // until the momentum equation asks for it, after this update, so U_0 is
    // the updated U (former holes keep their hole value).
    if (io::v2412Dialect() && oldMaskIsNew_ && !case_.hasField(U_->name() + "_0", startTimeName_)) {
        U_->oldTimeRef() = U_->internal().clone();
    }
    overset_->interpolate(p_->internal().data());
    interpolateModelFields(*overset_, *turbulence_, nc);

    // setCellMask.H / setInterpolatedCells.H; the old mask is the previous
    // step's (the current one at the first step).
    Array<scalar> newMask(nc + ctx_->nGhosts());
    cellMaskKernel(nc + ctx_->nGhosts(), overset_->cellTypesWithGhosts().data(), newMask.data(),
                   interpolatedCells_.data());
    cellMaskOld_ = masksSet_ && !oldMaskIsNew_ ? std::move(cellMask_) : newMask.clone();
    cellMask_ = std::move(newMask);
    masksSet_ = true;
    oldMaskIsNew_ = false;

    const Array<scalar> fmo = faceMask(cellMaskOld_);
    const Array<scalar> fm = faceMask(cellMask_);
    courantMask_ = fm.clone();
    if (io::v2412Dialect()) courantMask_ = courantMaskV2412(cellMask_, interpolatedCells_);
    courantStencilLive_ = true;
    const auto Ui = fv::fvc::interpolate(*U_);
    blendUfKernel(v, fmo.data(), fm.data(), Ui.values().data(), Uf_.data(), phi_->values().data());
    makeRelative(*phi_);
}

void OversetPimpleSolver::solveMomentumOverset(fv::fvVectorMatrix& UEqn, bool finalIter) {
    auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
    negScaleKernel(ctx_->nCells(), cellMask_.data(), gradp.internal().data());
    const std::string name = finalIter ? U_->name() + "Final" : U_->name();
    logSolve(UEqn.solve(linearSolver(name), gradp.internal()));
    fvOptions_->correct(*U_);
}


namespace {
// DEBUG (rotatingSquare GPU bisect): VELA_DEBUG_OVERSET=1 prints the
// corrector's intermediate fields (sum of magnitudes and a few entries).
int dbgCall = 0;
template <class A>
void dbgDump(const char* name, const A& a) {
    static const bool on = std::getenv("VELA_DEBUG_OVERSET") != nullptr;
    if (!on) return;
    const auto h = a.toHost();
    double sum = 0;
    auto mg = [](const auto& x) -> double {
        if constexpr (std::is_same_v<std::decay_t<decltype(x)>, Vec3>)
            return std::abs(x.x) + std::abs(x.y) + std::abs(x.z);
        else
            return std::abs(x);
    };
    for (const auto& x : h) sum += mg(x);
    std::ostringstream o;
    o.precision(17);
    o << "DBGOV " << dbgCall++ << ' ' << name << " n=" << h.size() << " sum=" << sum;
    const std::vector<std::size_t> idx = h.size() == 881 ? std::vector<std::size_t>{717, 740, 748, 756, 732, 739}
                                                         : std::vector<std::size_t>{17, 1392, 1418};
    for (std::size_t k : idx)
        if (k < h.size()) o << " [" << k << "]=" << mg(h[k]);
    std::cout << o.str() << std::endl;
}
}  // namespace

void OversetPimpleSolver::correctPressureOverset(fv::fvVectorMatrix& UEqn, bool finalInner, label nNonOrthCorr,
                                                 bool ddtCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const fv::GradScheme gradS = schemes_.grad("grad(p)");

    // rAU = 1/A; its boundary from these values; then mesh.interpolate(rAU)
    // in the interpolated cells.
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    // v2412 decomposed: the processor values of rAU and HbyA are those of
    // 1/A and (1/A) H, from before the passes over their acceptors (see
    // freshProcessorValues).
    const bool pinProcessor = io::v2412Dialect() && parallel::active() && !freshProcessorValues();
    Array<scalar> rAUPre(pinProcessor ? ctx.nCellsWithGhosts() : 0);
    // rAU keeps them for the whole corrector.
    const GhostPinGuard rAUPin{ctx, pinProcessor ? rAU.internal().data() : nullptr};
    {
        // A(U): its correctBoundaryConditions interpolates; rAU's boundary
        // values are those of 1/A on the non-overset patches.
        Array<scalar> A = UEqn.A();
        dbgDump("A0", A);
        overset_->interpolate(A.data());
        reciprocalKernel(nc, A.data(), rAU.internal().data());
        dbgDump("A1", A);
        // v2412: the 1.0/A result is interpolated once (its coupled overset
        // patches evaluated); there is no mesh.interpolate(rAU).
        if (pinProcessor) {
            linalg::copy(rAUPre.span(), rAU.internal().cspan());
            pinProcessorGhosts(ctx, rAUPre.data(), rAU.internal().data());
        }
        if (io::v2412Dialect()) overset_->interpolate(rAU.internal().data());
        rAU.evaluateBoundaries();
        dbgDump("rAU", rAU.internal());
        // v1912 mesh.interpolate(rAU): interpolate, then correctBoundaryConditions
        // (which interpolates again, rAU having overset patches).
        if (!io::v2412Dialect()) {
            overset_->interpolate(rAU.internal().data());
            rAU.correctBoundaryConditions();
        }
    }

    // HbyA = constrainHbyA(rAU H, U, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        // H(U): its correctBoundaryConditions interpolates.
        Array<Vec3> H = UEqn.H();
        dbgDump("H0", H);
        dbgDump("U", U.internal());
        overset_->interpolate(H.data());
        if (time_->writeTime()) {
            lastH_ = std::make_unique<fv::volVectorField>(ctx, "H", Vec3{}, "zeroGradient");
            lastH_->setInternal(H);
            lastH_->evaluateBoundaries();
        }
        hbyaKernel(v, rAU.internal().data(), rAU.boundary().data(), H.data(), HbyA.internal().data(),
                   HbyA.boundary().data());
        if (pinProcessor) {
            Array<Vec3> pre(ctx.nCellsWithGhosts());
            scaleKernel(nc, rAUPre.data(), H.data(), pre.data());
            pinProcessorGhosts(ctx, pre.data(), HbyA.internal().data());
        }
        // v2412: HbyA is not suppressed, so the acceptors take donor values.
        if (io::v2412Dialect()) overset_->interpolate(HbyA.internal().data());
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            // v2412: flux(HbyA) on an overset patch is the cell's
            // (interpolated) value (coupled, unit weights, zero neighbour).
            if (io::v2412Dialect() && pf.type() == "overset") {
                patchInternalKernel(v, pf.start(), pf.size(), HbyA.internal().data(), hbb);
                continue;
            }
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            copyBoundaryKernel(pf.size(), pf.boundaryStart(), ub, hbb);
        }
        detail::assignHbyAThroughU(U, HbyA);
        dbgDump("HbyA", HbyA.internal());
    }

    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    dbgDump("phiHbyA0", phiHbyA.values());
    if (pinProcessor) ctx.unpinGhosts(HbyA.internal().data());
    if (time_->writeTime()) {
        lastRAU_ = std::make_unique<fv::volScalarField>(ctx, "rAU", scalar(0), "zeroGradient");
        linalg::copy(lastRAU_->internal().span(), rAU.internal().cspan());
        linalg::copy(lastRAU_->boundary().span(), rAU.boundary().cspan());
        lastHbyA_ = std::make_unique<fv::volVectorField>(ctx, "HbyA", Vec3{}, "zeroGradient");
        lastHbyA_->setInternal(HbyA.internal());
        lastHbyA_->boundary().assign(HbyA.boundary().toHost());
    }
    // v2412's overPimpleDyMFoam has no ddtCorr term.
    if (ddtCorr && !io::v2412Dialect()) {
        const fv::DdtScheme ddtU = schemes_.ddt("ddt(" + U.name() + ")");
        if (ddtU.kind != fv::DdtScheme::Kind::Euler) {
            io::refuse("overset", "overPimpleDyMFoam: ddtCorr is implemented for ddt(U) Euler only");
        }
        Array<scalar> fixMask(std::vector<scalar>(static_cast<std::size_t>(nb), scalar(1)));
        {
            std::vector<scalar> h(static_cast<std::size_t>(nb), scalar(1));
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (!pf.fixesValue()) continue;
                for (label k = 0; k < pf.size(); ++k) h[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
            }
            fixMask.assign(h);
        }
        const Array<scalar> fmo = faceMask(cellMaskOld_);
        ctx.fillGhosts(U.oldTimeRef().data());  // processor neighbours of the interpolated old values
        ddtCorrKernel(v, UfOld_.data(), U.oldTime().data(), UoldB_.data(), rAU.internal().data(), rAU.boundary().data(),
                      fmo.data(), fixMask.data(), scalar(1) / static_cast<scalar>(time_->deltaT()),
                      phiHbyA.values().data());
    }

    // v2412's overPimpleDyMFoam pEqn has no adjustPhi.
    if (p.needReference() && !io::v2412Dialect()) {
        makeRelative(phiHbyA);
        adjustPhi(phiHbyA);
        makeRelative(phiHbyA, -1);
    }

    if (adjustFringe_) {
        makeRelative(phiHbyA);
        overset_->adjustPhi(phiHbyA.values().data(), ctx.nInternalFaces(), log_);
        makeRelative(phiHbyA, -1);
    }

    Array<scalar> pFlux;  // v2412: pEqn.flux() for the velocity correction
    fv::volScalarField rAUf(ctx, "rAUf", scalar(0), "zeroGradient");
    linalg::copy(rAUf.internal().span(), rAU.internal().cspan());
    linalg::copy(rAUf.boundary().span(), rAU.boundary().cspan());
    // Its processor values are rAU's (see rAUPre).
    if (pinProcessor) pinProcessorGhosts(ctx, rAUPre.data(), rAUf.internal().data());
    const GhostPinGuard rAUfPin{ctx, pinProcessor ? rAUf.internal().data() : nullptr};
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf,p)");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    dbgDump("phiHbyA1", phiHbyA.values());
    dbgDump("divPhiHbyA", divPhiHbyA.internal());
    for (label nonOrth = 0; nonOrth <= nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrthCorr;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(rAUf, p, lapS, gradS) == divPhiHbyA.internal();
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        logSolve(pEqn.solve(linearSolver(finalInner && finalNonOrth ? "pFinal" : "p")));
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            phiMinusKernel(nf, phiHbyA.values().data(), fl.values().data(), phi_->values().data());
            if (io::v2412Dialect()) pFlux = fl.values().clone();
            dbgDump("p", p.internal());
            dbgDump("phi", phi_->values());
        }
    }

    // continuityErrs.H: interpolatedCells cellMask div(phi).
    {
        auto contErr = fv::fvc::div(*phi_);
        scaleKernel(nc, interpolatedCells_.data(), contErr.internal().data());
        scaleKernel(nc, cellMask_.data(), contErr.internal().data());
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> r = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> t;
                t.v[0] = v.m.V[c];
                t.v[1] = v.m.V[c] * absS(ce[c]);
                t.v[2] = v.m.V[c] * ce[c];
                return t;
            });
        scalar sums[3] = {r.v[0], r.v[1], r.v[2]};
        parallel::sum(sums, 3);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * sums[1] / sums[0], gl = dt * sums[2] / sums[0];
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }
    if (time_->writeTime()) {
        lastPhiHbyA_ = std::make_unique<fv::surfaceScalarField>(ctx, "phiHbyA");
        linalg::copy(lastPhiHbyA_->values().span(), phiHbyA.values().cspan());
    }
    {
        const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", "p", finalInner);
        if (alpha >= 0 && alpha != 1) io::refuse("overset", "overPimpleDyMFoam: pressure field relaxation");
    }

    // U = cellMask (HbyA - rAU grad p), then its boundary conditions (which
    // interpolate the interpolated cells).
    {
        // v1912: grad(p); v2412: reconstruct(pEqn.flux()/rAUf), rAUf the
        // linear interpolate of rAU.
        auto gp = io::v2412Dialect() ? reconstructPressureFlux(rAU, pFlux) : fv::fvc::grad(p, gradS);
        // v2412 evaluates the coupled (overset) patches of every field
        // operation's result (GeometricField correctLocalBoundaryConditions),
        // so each intermediate is interpolated at the acceptors: an acceptor
        // whose stencil holds another acceptor sees that one's interpolated
        // value. reconstruct's own correctBoundaryConditions has done that
        // for gp.
        Array<Vec3> rhs(nb);
        correctUKernel(v, cellMask_.data(), HbyA.internal().data(), rAU.internal().data(), gp.internal().data(),
                       U.internal().data(), HbyA.boundary().data(), rAU.boundary().data(), gp.boundary().data(),
                       rhs.data());
        if (io::v2412Dialect()) {
            // cellMask*(HbyA - rAU*g): one pass per operation.
            Array<Vec3> z(nc);
            Vec3* zp = z.data();
            const scalar* ra = rAU.internal().data();
            const scalar* cm = cellMask_.data();
            const Vec3* hb = HbyA.internal().data();
            const Vec3* g = gp.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { zp[c] = ra[c] * g[c]; });
            overset_->interpolate(zp);
            parallel_for(nc, VELA_LAMBDA(label c) { zp[c] = hb[c] - zp[c]; });
            overset_->interpolate(zp);
            Vec3* u = U.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { u[c] = cm[c] * zp[c]; });
            overset_->interpolate(u);
        }
        Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            pf.assign(rhs.data(), ub);
        }
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }
    correctUf();
    makeRelative(*phi_);
    const Array<scalar> fm = faceMask(cellMask_);
    scaleKernel(nf, fm.data(), phi_->values().data());
}

void OversetPimpleSolver::courantNumber(scalar& meanCo, scalar& maxCo) const {
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const scalar* phi = phi_->values().data();
    const scalar* fm = masksSet_ || (io::v2412Dialect() && courantMask_.size() > 0) ? courantMask_.data() : nullptr;
    Array<scalar> sumPhi(nc);
    courantSumKernel(v, phi, fm, sumPhi.data());
    if (courantStencilLive_) overset_->interpolate(sumPhi.data());
    const std::vector<scalar> s = sumPhi.toHost();
    const std::vector<scalar> V = ctx_->mesh().hostCellVolumes();
    scalar sumS = 0, sumV = 0, mx = 0;
    for (label c = 0; c < nc; ++c) {
        sumS += s[c];
        sumV += V[c];
        mx = std::max(mx, s[c] / V[c]);
    }
    {
        scalar sums[2] = {sumS, sumV};
        parallel::sum(sums, 2);
        sumS = sums[0];
        sumV = sums[1];
        mx = parallel::max(mx);
    }
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sumS / sumV) * dt;
}

void OversetPimpleSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    const io::Dictionary& d = dict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const label nNonOrth = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool ddtCorr = d.getOrDefault<bool>("ddtCorr", true);
    if (d.getOrDefault<bool>("correctPhi", false)) {
        io::refuse("overset", "overPimpleDyMFoam: correctPhi is not supported yet");
    }
    if (d.getOrDefault<bool>("massFluxInterpolation", false)) {
        io::refuse("overset", "overPimpleDyMFoam: massFluxInterpolation is not supported yet");
    }
    adjustFringe_ = d.getOrDefault<bool>("oversetAdjustPhi", false);
    if (d.getOrDefault<bool>("moveMeshOuterCorrectors", false)) {
        io::refuse("overset", "overPimpleDyMFoam: moveMeshOuterCorrectors is not supported");
    }
    d.findEntry("checkMeshCourantNo");

    // mesh.update(): move, new stencil, interpolated fields (the boundary
    // evaluations of the move do not interpolate yet).
    // overPimpleDyMFoam calls mesh.update() before the PIMPLE loop, outside
    // finalIteration: a motion solve uses the non-Final solver settings.
    overset_->setSolving(true);
    moveMesh(false, false);
    overset_->setSolving(false);
    updateOverset();

    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIter();
        auto UEqn = assembleMomentum(true, final);
        if (momentumPredictor) solveMomentumOverset(*UEqn, final);
        for (label corr = 1; corr <= nCorr; ++corr) {
            correctPressureOverset(*UEqn, final && corr == nCorr, nNonOrth, ddtCorr);
        }
        if (!turbFinalOnly || final) {
            turbulence_->correctViscosity();
            if (!turbulence_->frozen()) turbulence_->correct(final);
        }
    }
}

void OversetPimpleSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    writeOversetFields(*ctx_, *overset_, data);
    if (lastH_) data.push_back(toFieldData(*lastH_, dimensions(0, 1, -2)));
    if (lastRAU_) data.push_back(toFieldData(*lastRAU_, dimensions(0, 0, 1)));
    if (lastHbyA_) data.push_back(toFieldData(*lastHbyA_, dimensions(0, 1, -1)));
    if (lastPhiHbyA_) data.push_back(toFieldData(*lastPhiHbyA_, dimensions(0, 3, -1)));
}

}  // namespace vela::solvers

namespace vela::solvers {

namespace {

// HbyA = cellMask rAU H; boundary cellMask_owner rAU_b H_owner (H and
// cellMask extrapolated).
void maskedHbyAKernel(const fv::FvView v, const scalar* cm, const scalar* ri, const scalar* rb, const Vec3* h, Vec3* hb,
                      Vec3* hbb) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { hb[c] = (cm[c] * ri[c]) * h[c]; });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            const label o = v.m.owner[v.m.nInternalFaces + b];
            hbb[b] = (cm[o] * rb[b]) * h[o];
        });
}

// rAUf = faceMask interpolate(rAU) (linear; boundary faces rAU_b).
void maskedRAUfKernel(const fv::FvView v, const scalar* fm, const scalar* ri, const scalar* rb, scalar* out) {
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            scalar r;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                r = w * (ri[v.m.owner[f]] - ri[v.m.neighbour[f]]) + ri[v.m.neighbour[f]];
            } else {
                r = rb[f - v.m.nInternalFaces];
            }
            out[f] = fm[f] * r;
        });
}

// U = HbyA - rAU cellMask grad(p), internal and boundary right-hand side.
void correctUSimpleKernel(const fv::FvView v, const scalar* cm, const Vec3* hb, const scalar* ri, const Vec3* g,
                          Vec3* u, const Vec3* hbb, const scalar* rb, const Vec3* gb, Vec3* rhs) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { u[c] = hb[c] - (ri[c] * cm[c]) * g[c]; });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { rhs[b] = hbb[b] - (rb[b] * cm[v.m.owner[v.m.nInternalFaces + b]]) * gb[b]; });
}

void relaxKernel(label n, const scalar* prev, scalar a, scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = prev[i] + a * (x[i] - prev[i]); });
}

}  // namespace

OversetSimpleSolver::OversetSimpleSolver(const std::string& caseDir, std::ostream& log)
    : SimpleSolver(caseDir, log, [] {
          allowOversetPatches(true);
          Setup s;
          s.movingMesh = true;
          s.overset = true;
          return s;
      }()) {
    if (!meshMoving()) {
        io::refuse("dynamicMesh", "overSimpleFoam needs a dynamicOversetFvMesh (constant/dynamicMeshDict)");
    }
    refuseOversetTurbulence("overSimpleFoam", turbulence_->type());
    const io::Dictionary& d = dict();
    if (d.getOrDefault<bool>("massFluxInterpolation", false)) {
        io::refuse("overset", "overSimpleFoam: massFluxInterpolation is not supported yet");
    }
    if (d.getOrDefault<bool>("consistent", false)) {
        io::refuse("overset", "overSimpleFoam has no SIMPLEC (SIMPLE/consistent)");
    }
    setupMeshMotion();
    overset_ = createCaseOverset(case_, *ctx_, startTimeName_);
    ctx_->setOverset(overset_);
    // createUpdatedDynamicFvMesh.H: mesh.update() once, before the fields
    // exist (nothing is interpolated); the motion solver sees time 0.
    overset_->setSolving(true);
    moveMesh(false, false);
    overset_->setSolving(false);
    overset_->update(*movedMesh_, computeGeometry(*movedMesh_));
    const overset::CellCellStencil& st = overset_->stencil();
    log_ << overset_->method() << " : detected " << st.nZones << " mesh regions\n";
    overset_->printAnalysis(log_);
    const label n = ctx_->nCells();
    cellMask_ = Array<scalar>(n + ctx_->nGhosts());
    interpolatedCells_ = Array<scalar>(n + ctx_->nGhosts());
    cellMaskKernel(n + ctx_->nGhosts(), overset_->cellTypesWithGhosts().data(), cellMask_.data(),
                   interpolatedCells_.data());
    faceMask_ = Array<scalar>(ctx_->nFaces());
    faceMaskKernel(ctx_->view(), cellMask_.data(), faceMask_.data());
    // turbulence->validate() comes after the update: nut is interpolated.
    if (turbulence_->type() != "Stokes") turbulence_->validate();
}

OversetSimpleSolver::~OversetSimpleSolver() { ctx_->setOverset(nullptr); }

void OversetSimpleSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    writeOversetFields(*ctx_, *overset_, data);
}

void OversetSimpleSolver::iterate() {
    clearSolverRecords();
    const io::Dictionary& d = dict();
    auto UEqn = assembleMomentum(false, false);
    if (d.getOrDefault<bool>("momentumPredictor", true)) {
        auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
        negScaleKernel(ctx_->nCells(), cellMask_.data(), gradp.internal().data());
        logSolve(UEqn->solve(linearSolver(U_->name()), gradp.internal()));
        fvOptions_->correct(*U_);
    }
    correctPressureOverset(*UEqn, d.getOrDefault<label>("nNonOrthogonalCorrectors", 0));
    profileMark("pressure correction");
    turbulence_->correctViscosity();
    if (!turbulence_->frozen()) turbulence_->correct(false);
    profileMark("turbulence");
}

void OversetSimpleSolver::correctPressureOverset(fv::fvVectorMatrix& UEqn, label nNonOrthCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const fv::GradScheme gradS = schemes_.grad("grad(p)");

    // rAU = 1/A, A(U) interpolated by its boundary evaluation; the boundary
    // values are 1/A of the owner (extrapolated A). No further interpolation
    // (v1912's overSimpleFoam has no mesh.interpolate(rAU)).
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    // v2412 decomposed: the processor values of rAU and HbyA are computed
    // patch by patch from those of 1/A and H (as in overPimpleDyMFoam),
    // so they miss the later passes over the interpolated cells.
    const bool pinProcessor = io::v2412Dialect() && parallel::active() && !freshProcessorValues();
    Array<scalar> rAUPre(pinProcessor ? ctx.nCellsWithGhosts() : 0);
    const GhostPinGuard rAUPin{ctx, pinProcessor ? rAU.internal().data() : nullptr};
    {
        Array<scalar> A = UEqn.A();
        overset_->interpolate(A.data());
        reciprocalKernel(nc, A.data(), rAU.internal().data());
        if (pinProcessor) {
            linalg::copy(rAUPre.span(), rAU.internal().cspan());
            pinProcessorGhosts(ctx, rAUPre.data(), rAU.internal().data());
        }
        // v2412: rAU itself takes donor values in the interpolated cells.
        if (io::v2412Dialect()) overset_->interpolate(rAU.internal().data());
        rAU.evaluateBoundaries();
    }
    fv::surfaceScalarField rAUf(ctx, "rAUf");
    maskedRAUfKernel(v, faceMask_.data(), rAU.internal().data(), rAU.boundary().data(), rAUf.values().data());

    // HbyA = constrainHbyA(cellMask rAU H, U, p); H(U) interpolated.
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        Array<Vec3> H = UEqn.H();
        overset_->interpolate(H.data());
        if (pinProcessor) {
            Array<Vec3> pre(ctx.nCellsWithGhosts());
            scaleKernel(nc, rAUPre.data(), H.data(), pre.data());
            scaleKernel(nc, cellMask_.data(), pre.data(), pre.data());
            pinProcessorGhosts(ctx, pre.data(), HbyA.internal().data());
        }
        maskedHbyAKernel(v, cellMask_.data(), rAU.internal().data(), rAU.boundary().data(), H.data(),
                         HbyA.internal().data(), HbyA.boundary().data());
        // v2412: HbyA is interpolated too (as in its overPimpleDyMFoam).
        if (io::v2412Dialect()) overset_->interpolate(HbyA.internal().data());
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            copyBoundaryKernel(pf.size(), pf.boundaryStart(), ub, hbb);
        }
        detail::assignHbyAThroughU(U, HbyA);
    }

    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    if (pinProcessor) ctx.unpinGhosts(HbyA.internal().data());
    if (p.needReference()) adjustPhi(phiHbyA);
    if (dict().getOrDefault<bool>("oversetAdjustPhi", false)) {
        overset_->adjustPhi(phiHbyA.values().data(), ctx.nInternalFaces(), log_);
    }

    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf,p)");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrthCorr;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(rAUf, p, lapS, gradS) == divPhiHbyA.internal();
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        logSolve(pEqn.solve(linearSolver(p.name())));
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            phiMinusKernel(nf, phiHbyA.values().data(), fl.values().data(), phi_->values().data());
        }
    }

    // continuityErrs.H: interpolatedCells cellMask div(phi).
    {
        auto contErr = fv::fvc::div(*phi_);
        scaleKernel(nc, interpolatedCells_.data(), contErr.internal().data());
        scaleKernel(nc, cellMask_.data(), contErr.internal().data());
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> r = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> t;
                t.v[0] = v.m.V[c];
                t.v[1] = v.m.V[c] * absS(ce[c]);
                t.v[2] = v.m.V[c] * ce[c];
                return t;
            });
        scalar sums[3] = {r.v[0], r.v[1], r.v[2]};
        parallel::sum(sums, 3);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * sums[1] / sums[0], gl = dt * sums[2] / sums[0];
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }

    // p.relax(): p = prev + alpha (p - prev), boundary values too.
    {
        const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", p.name(), false);
        if (alpha >= 0 && alpha != 1 && pPrevIter_.size() == p.internal().size()) {
            const scalar a = static_cast<scalar>(alpha);
            relaxKernel(nc, pPrevIter_.data(), a, p.internal().data());
            if (pPrevIterBoundary_.size() == p.boundary().size()) {
                relaxKernel(nb, pPrevIterBoundary_.data(), a, p.boundary().data());
            } else {
                p.correctBoundaryConditions();
            }
        }
    }

    // U = HbyA - rAU cellMask grad(p); U.correctBoundaryConditions()
    // interpolates U.
    {
        const auto gp = fv::fvc::grad(p, gradS);
        Array<Vec3> rhs(nb);
        correctUSimpleKernel(v, cellMask_.data(), HbyA.internal().data(), rAU.internal().data(), gp.internal().data(),
                             U.internal().data(), HbyA.boundary().data(), rAU.boundary().data(), gp.boundary().data(),
                             rhs.data());
        Vec3* ub = U.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            pf.assign(rhs.data(), ub);
        }
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }
}

}  // namespace vela::solvers
