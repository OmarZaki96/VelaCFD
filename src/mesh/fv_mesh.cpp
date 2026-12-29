// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/fv_mesh.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "ncc/stitcher.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela {

namespace {
label patchIndexOf(const PolyMesh& mesh, const std::string& name) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i)
        if (mesh.patches[i].name == name) return static_cast<label>(i);
    return -1;
}
}  // namespace

FvMesh::FvMesh(const PolyMesh& mesh) : nCells_(mesh.nCells), geometry_(computeGeometry(mesh)) {
    mesh.validate();
    couplings_ = buildCouplings(mesh, geometry_);
    build(mesh);
}

FvMesh::FvMesh(const PolyMesh& mesh, Couplings couplings)
    : nCells_(mesh.nCells), couplings_(std::move(couplings)), geometry_(computeGeometry(mesh)) {
    mesh.validate();
    if (couplings_.patchGhostStart.size() != mesh.patches.size()) {
        throw std::invalid_argument("FvMesh: couplings do not match the mesh patches");
    }
    build(mesh);
}

FvMesh::FvMesh(const PolyMesh& mesh, BoundaryCouplingFn boundaryCoupling)
    : nCells_(mesh.nCells), geometry_(computeGeometry(mesh)), boundaryCoupling_(std::move(boundaryCoupling)) {
    mesh.validate();
    couplings_ = buildCouplings(mesh, geometry_);
    build(mesh);
}

BoundaryCoupledView FvMesh::boundaryCoupledView() const {
    BoundaryCoupledView v;
    if (bcOffsets_.size() == 0) return v;
    v.offsets = bcOffsets_.data();
    v.cells = bcCells_.data();
    v.weights = bcWeights_.data();
    v.ownerWeight = bcOwnerWeight_.data();
    return v;
}

namespace {
std::uint64_t nextGeometryVersion() {
    static std::atomic<std::uint64_t> versions{0};
    return ++versions;
}
}  // namespace

void FvMesh::build(const PolyMesh& mesh, bool sameTopology, bool deviceAssemble) {
    const mem::MemOwner memOwner_("mesh geometry");
    geometryVersion_ = nextGeometryVersion();
    const Couplings& cp = couplings_;
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        // Processor patches are coupled by the decomposed-run setup
        // (parallel::addProcessorCouplings).
        if ((mesh.patches[i].type == "processor" || mesh.patches[i].type == "processorCyclic") &&
            cp.patchGhostStart[i] < 0) {
            io::refuse("processor", "patch " + mesh.patches[i].name +
                                        ": processor patches need a decomposed run (mpirun ... vela -parallel)");
        }
    }
    const label nG = cp.nGhosts;
    const label nPI = mesh.nInternalFaces();
    const label nPF = mesh.nFaces();
    // The nonConformalError patches of moving non-conformal couples (no
    // poly faces): two faces per face of their original patch (OpenFOAM
    // 13's moving fvMeshStitcher), boundary faces after the poly ones.
    const label np = static_cast<label>(mesh.patches.size());
    // (Patches after them, a processor mesh's processor patches, keep their
    // poly faces: the error faces come after all of these, in patch order.)
    std::vector<label> errorOrig(static_cast<std::size_t>(np), -1);
    // OpenFOAM 13 couples between regions (nonConformalMappedWall, no poly
    // faces): one boundary face per stitched face, after the poly ones.
    std::vector<label> mappedSize(static_cast<std::size_t>(np), -1);
    label nE = 0, nM = 0;
    for (label pi = 0; pi < np; ++pi) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(pi)];
        if (p.type == "nonConformalMappedWall") {
            if (!geometry_.stitch) throw std::logic_error("nonConformalMappedWall faces: the mesh was not stitched");
            if (nE > 0)
                throw std::runtime_error("patch " + p.name +
                                         ": nonConformalMappedWall patches after the nonConformalError patches of "
                                         "moving non-conformal couples are not supported");
            const label live = static_cast<label>(geometry_.stitch->polyFaces[static_cast<std::size_t>(pi)].size());
            label slots = live;
            if (p.coupling.stitchMoving) {
                // A moving mesh keeps a fixed number of faces on the patch:
                // the stitched ones, then zero-area placeholders.
                const auto& pos = geometry_.stitch->pairOrigSize;
                const label both = pi < static_cast<label>(pos.size()) ? pos[static_cast<std::size_t>(pi)] : -1;
                if (both < 0) throw std::logic_error("nonConformalMappedWall patch " + p.name + ": no stitched pair");
                slots = nonConformalGhostCapacity(both, 0);
                if (live > slots)
                    throw std::runtime_error("nonConformalMappedWall patch " + p.name + ": " + std::to_string(live) +
                                             " stitched faces, more than the " + std::to_string(slots) +
                                             " kept for a moving mesh; raise VELA_NCC_GHOST_FACTOR");
                if (couplings_.stitchedPatchSize.empty()) couplings_.stitchedPatchSize.assign(mesh.patches.size(), -1);
                couplings_.stitchedPatchSize[static_cast<std::size_t>(pi)] = live;
            }
            mappedSize[static_cast<std::size_t>(pi)] = slots;
            nM += slots;
            continue;
        }
        // (a processor mesh's processor patches keep their poly faces, before
        // the appended ones)
        if (nM > 0 && p.size > 0 && p.type != "processor" && p.type != "processorCyclic")
            throw std::runtime_error("patch " + p.name +
                                     ": patches with faces after the nonConformalMappedWall patches are not supported");
        if (p.type != "nonConformalError" || !p.coupling.stitchMoving) continue;
        label oi = -1;
        for (label j = 0; j < np; ++j)
            if (mesh.patches[static_cast<std::size_t>(j)].name == p.coupling.originalPatch) oi = j;
        if (oi < 0 || p.size != 0)
            throw std::runtime_error("nonConformalError patch " + p.name + ": no original patch");
        errorOrig[static_cast<std::size_t>(pi)] = oi;
        nE += 2 * mesh.patches[static_cast<std::size_t>(oi)].size;
        // OpenFOAM 13 writes no error faces for an original patch coupled
        // between regions only (its error faces here have no area).
        bool cyclicOrig = false;
        for (const Patch& q : mesh.patches)
            cyclicOrig =
                cyclicOrig || (q.type == "nonConformalCyclic" && q.coupling.originalPatch == p.coupling.originalPatch);
        if (!cyclicOrig) {
            if (couplings_.stitchedPatchSize.empty()) couplings_.stitchedPatchSize.assign(mesh.patches.size(), -1);
            couplings_.stitchedPatchSize[static_cast<std::size_t>(pi)] = 0;
        }
    }
    nInternalFaces_ = nPI + nG;
    nFaces_ = nPF + nG + nM + nE;
    mappedStart_ = nPF + nG;
    nMappedFaces_ = nM;
    errorStart_ = nPF + nG + nM;
    nErrorFaces_ = nE;

    // PolyMesh face of each FvMesh face.
    std::vector<label>& polyFace = polyFace_;
    // The faces of moving couples between regions follow the new stitch:
    // other poly faces, so other owners.
    std::vector<label> previousPolyFace;
    if (sameTopology && nM > 0) previousPolyFace = polyFace;
    polyFace.assign(static_cast<std::size_t>(nFaces_), 0);
    for (label f = 0; f < nPI; ++f) polyFace[f] = f;
    for (label g = 0; g < nG; ++g) polyFace[nPI + g] = cp.ghostFace[g];
    for (label f = nPI; f < nPF; ++f) polyFace[f + nG] = f;

    patches_ = mesh.patches;
    for (Patch& p : patches_) p.start += nG;
    {
        label e = mappedStart_;
        for (label pi = 0; pi < np; ++pi) {
            const label n = mappedSize[static_cast<std::size_t>(pi)];
            Patch& p = patches_[static_cast<std::size_t>(pi)];
            if (n >= 0) {
                const std::vector<int>& pf = geometry_.stitch->polyFaces[static_cast<std::size_t>(pi)];
                const label live = static_cast<label>(pf.size());
                const label ph =
                    live > 0
                        ? pf[0]
                        : mesh.patches[static_cast<std::size_t>(patchIndexOf(mesh, p.coupling.originalPatch))].start;
                p.start = e;
                p.size = n;
                for (label i = 0; i < n; ++i) polyFace[e + i] = i < live ? pf[static_cast<std::size_t>(i)] : ph;
                e += n;
            } else if (nM > 0 && p.size == 0 && errorOrig[static_cast<std::size_t>(pi)] < 0 && e > nPF + nG) {
                p.start = e;  // empty patches after the appended faces
            }
        }
        for (label pi = 0; pi < np; ++pi) {
            const label oi = errorOrig[static_cast<std::size_t>(pi)];
            if (oi < 0) continue;
            const Patch& op = mesh.patches[static_cast<std::size_t>(oi)];
            Patch& p = patches_[static_cast<std::size_t>(pi)];
            p.start = e;
            p.size = 2 * op.size;
            for (label i = 0; i < p.size; ++i) polyFace[e + i] = op.start + i / 2;
            e += p.size;
        }
    }

    if (deviceAssemble) {
        if (nM > 0 || boundaryCoupling_)
            throw std::logic_error("FvMesh::build: device assembly with couples between regions or boundary couplings");
        buildOnDevice(mesh, sameTopology, nPI, nG, nE);
        return;
    }
    // Geometry in FvMesh numbering (cell arrays without ghosts).
    MeshGeometry pg = std::move(geometry_);
    geometry_.cellCentres = pg.cellCentres;
    geometry_.cellVolumes = pg.cellVolumes;
    geometry_.faceAreas.resize(nFaces_);
    geometry_.faceCentres.resize(nFaces_);
    hostParallelFor(nFaces_, [&](label f) {
        geometry_.faceAreas[f] = pg.faceAreas[polyFace[f]];
        geometry_.faceCentres[f] = pg.faceCentres[polyFace[f]];
    });
    // Stitched (nonConformalCyclic) faces: their own part of the poly face.
    if (!cp.ghostOwnGeometry.empty())
        for (label gi = 0; gi < std::min(nG, static_cast<label>(cp.ghostOwnGeometry.size())); ++gi)
            if (cp.ghostOwnGeometry[gi]) {
                geometry_.faceAreas[nPI + gi] = cp.ghostSf[gi];
                geometry_.faceCentres[nPI + gi] = cp.ghostCf[gi];
            }
    geometry_.stitch = pg.stitch;
    // The faces of couples between regions: the stitched geometry.
    for (label pi = 0; pi < np && nM > 0; ++pi) {
        if (mappedSize[static_cast<std::size_t>(pi)] < 0) continue;
        const Patch& p = patches_[static_cast<std::size_t>(pi)];
        const auto& a = pg.stitch->Sf[static_cast<std::size_t>(pi)];
        const auto& c = pg.stitch->Cf[static_cast<std::size_t>(pi)];
        const label live = static_cast<label>(a.size());
        // Placeholders: rootVSmall along the owner cell-to-face direction at
        // the face of the first slot (as the moving couples' ghosts).
        for (label i = live; i < p.size; ++i) {
            const label f = p.start + i;
            const Vec3 Cf = pg.faceCentres[polyFace[f]];
            const Vec3 d = Cf - pg.cellCentres[mesh.owner[polyFace[f]]];
            const scalar rootVSmall = std::sqrt(std::numeric_limits<scalar>::min());
            geometry_.faceAreas[f] = d * (rootVSmall / std::max(mag(d), rootVSmall));
            geometry_.faceCentres[f] = Cf;
        }
        for (label i = 0; i < live; ++i) {
            const ncc::D3& ai = a[static_cast<std::size_t>(i)];
            const ncc::D3& ci = c[static_cast<std::size_t>(i)];
            geometry_.faceAreas[p.start + i] = Vec3(scalar(ai.x), scalar(ai.y), scalar(ai.z));
            geometry_.faceCentres[p.start + i] = Vec3(scalar(ci.x), scalar(ci.y), scalar(ci.z));
        }
    }
    // The error faces: +-rootVSmall n of the unstitched face, at its centre
    // (resized after each move to carry the mesh-flux error).
    if (nE > 0) {
        if (!pg.stitch) throw std::logic_error("nonConformalError faces: the mesh was not stitched");
        const ncc::StitchResult& st = *pg.stitch;
        std::unordered_map<label, std::size_t> changed;
        for (std::size_t i = 0; i < st.changedFaces.size(); ++i) changed[st.changedFaces[i]] = i;
        const scalar rootVSmall = std::sqrt(std::numeric_limits<scalar>::min());
        for (label k = 0; k < nE; ++k) {
            const label f = errorStart_ + k;
            const auto it = changed.find(polyFace[f]);
            if (it == changed.end()) throw std::logic_error("nonConformalError faces: original face not stitched");
            const ncc::D3 a = st.changedPolySf[it->second], c = st.changedPolyCf[it->second];
            const Vec3 Sf(scalar(a.x), scalar(a.y), scalar(a.z));
            geometry_.faceAreas[f] = Sf * ((k % 2 == 0 ? rootVSmall : -rootVSmall) / mag(Sf));
            geometry_.faceCentres[f] = Vec3(scalar(c.x), scalar(c.y), scalar(c.z));
        }
    }
    const MeshGeometry& g = geometry_;
    if (nM > 0 && polyFace != previousPolyFace) sameTopology = false;

    std::vector<label> owner(nFaces_), neighbour(nInternalFaces_);
    for (label f = 0; f < nFaces_; ++f) owner[f] = mesh.owner[polyFace[f]];
    for (label f = 0; f < nPI; ++f) neighbour[f] = mesh.neighbour[f];
    for (label gi = 0; gi < nG; ++gi) neighbour[nPI + gi] = nCells_ + gi;

    std::vector<Vec3> C = g.cellCentres;
    std::vector<scalar> V = g.cellVolumes;
    for (label gi = 0; gi < nG; ++gi) {
        C.push_back(g.cellCentres[owner[nPI + gi]] + cp.delta[gi]);
        const label d0 = cp.donorOffsets[gi], d1 = cp.donorOffsets[gi + 1];
        V.push_back(d1 > d0 ? g.cellVolumes[cp.donorCells[d0]] : g.cellVolumes[owner[nPI + gi]]);
    }

    // Boundary-coupled faces (FvMesh(mesh, BoundaryCouplingFn)).
    const label nBF = nFaces_ - nInternalFaces_;
    std::vector<char> bcFace;
    std::vector<Vec3> bcDelta;
    if (boundaryCoupling_) {
        bcFace.assign(static_cast<std::size_t>(nBF), 0);
        bcDelta.assign(static_cast<std::size_t>(nBF), Vec3{});
        std::vector<label> off(static_cast<std::size_t>(nBF) + 1, 0), cells;
        std::vector<scalar> wts, ow(static_cast<std::size_t>(nBF), scalar(1));
        BoundaryCoupledFace bc;
        for (label b = 0; b < nBF; ++b) {
            bc = BoundaryCoupledFace{};
            if (boundaryCoupling_(polyFace[nInternalFaces_ + b], bc)) {
                bcFace[b] = 1;
                bcDelta[b] = bc.delta;
                ow[b] = bc.weight;
                cells.insert(cells.end(), bc.cells.begin(), bc.cells.end());
                wts.insert(wts.end(), bc.weights.begin(), bc.weights.end());
            }
            off[b + 1] = static_cast<label>(cells.size());
        }
        bcOffsets_.assign(off);
        bcCells_.assign(cells);
        bcWeights_.assign(wts);
        bcOwnerWeight_.assign(ow);
    }
    std::vector<Vec3> bk(boundaryCoupling_ ? static_cast<std::size_t>(nBF) : 0);
    std::vector<scalar> magSf(nFaces_), w(nFaces_), dc(nFaces_), ndc(nFaces_);
    hostParallelFor(nFaces_, [&](label f) {
        magSf[f] = mag(g.faceAreas[f]);
        const Vec3 nf = g.faceAreas[f] / std::max(magSf[f], scalar(1e-300));
        const Vec3& Co = g.cellCentres[owner[f]];
        Vec3 d;
        if (f < nPI) {
            const Vec3& Cn = g.cellCentres[neighbour[f]];
            // OpenFOAM surfaceInterpolation::makeWeights
            const scalar dOwn = std::abs(dot(g.faceAreas[f], g.faceCentres[f] - Co));
            const scalar dNei = std::abs(dot(g.faceAreas[f], Cn - g.faceCentres[f]));
            w[f] = (dOwn + dNei > 0) ? dNei / (dOwn + dNei) : scalar(0.5);
            d = Cn - Co;
        } else if (f < nInternalFaces_) {
            // Coupled face: the patch's own weights and delta.
            w[f] = cp.weight[f - nPI];
            d = cp.delta[f - nPI];
        } else {
            w[f] = 1;
            // OpenFOAM fvPatch::delta(): patch-normal component of Cf - C
            // for non-coupled patches.
            d = nf * dot(nf, g.faceCentres[f] - Co);
            if (!bcFace.empty() && bcFace[f - nInternalFaces_]) d = bcDelta[f - nInternalFaces_];
            // nonConformalErrorFvPatch::delta: Cf - C
            if (f >= errorStart_ && f < errorStart_ + nErrorFaces_) d = g.faceCentres[f] - Co;
        }
        const scalar magD = std::max(mag(d), scalar(1e-300));
        dc[f] = 1 / magD;
        ndc[f] = 1 / std::max(dot(nf, d), scalar(0.05) * magD);
        if (f >= nInternalFaces_ && !bcFace.empty() && bcFace[f - nInternalFaces_])
            bk[static_cast<std::size_t>(f - nInternalFaces_)] = nf - d * ndc[f];
    });

    if (!sameTopology) uploadTopology(owner, neighbour, nPI, nPF);
    Sf_.assign(g.faceAreas);
    Cf_.assign(g.faceCentres);
    C_.assign(C);
    magSf_.assign(magSf);
    V_.assign(V);
    weights_.assign(w);
    deltaCoeffs_.assign(dc);
    nonOrthDeltaCoeffs_.assign(ndc);
    if (boundaryCoupling_) boundaryCorrVecs_.assign(bk);
    uploadCouplings();
    // geometry_ was computed again above (a released copy is back).
    geometryStale_.store(false, std::memory_order_release);
}

// The face cells and the cell -> faces CSR of a new topology (or new
// coupled faces).
void FvMesh::uploadTopology(const std::vector<label>& owner, const std::vector<label>& neighbour, label nPI,
                            label nPF) {
    const Couplings& cp = couplings_;
    const label nG = cp.nGhosts;
    polyFaceDev_ = Array<label>();  // moveOnDevice uploads it again
    static std::atomic<std::uint64_t> versions{0};
    topologyVersion_ = ++versions;
    // Cell -> faces CSR, faces of each cell in increasing face order.
    // Faces of empty patches are left out: they carry no flux and every
    // consumer weighted them by zero (FvView::boundaryActive), so dropping
    // them only saves work (2D cases have about as many empty faces as
    // internal ones). The boundary copies of coupled faces are left out
    // the same way; ghost cells have no face lists.
    std::vector<char> listed(nFaces_, 1);
    for (label pi = 0; pi < static_cast<label>(patches_.size()); ++pi) {
        const Patch& p = patches_[pi];
        if (p.type != "empty" && cp.patchGhostStart[pi] < 0) continue;
        for (label i = 0; i < p.size; ++i) listed[p.start + i] = 0;
    }
    for (std::size_t gi = 0; gi < cp.ghostPlaceholder.size(); ++gi)
        if (cp.ghostPlaceholder[gi]) listed[nPI + static_cast<label>(gi)] = 0;
    std::vector<label> offsets(nCells_ + 1, 0);
    for (label f = 0; f < nFaces_; ++f) {
        if (listed[f]) ++offsets[owner[f] + 1];
    }
    for (label f = 0; f < nPI; ++f) ++offsets[neighbour[f] + 1];
    for (label c = 0; c < nCells_; ++c) offsets[c + 1] += offsets[c];
    std::vector<label> cellFaces(offsets.back());
    std::vector<label> fill(offsets.begin(), offsets.end() - 1);
    for (label f = 0; f < nFaces_; ++f) {
        if (!listed[f]) continue;
        cellFaces[fill[owner[f]]++] = f;
        if (f < nPI) cellFaces[fill[neighbour[f]]++] = f;
    }
    owner_.assign(owner);
    neighbour_.assign(neighbour);
    cellFaceOffsets_.assign(offsets);
    cellFaces_.assign(cellFaces);
    // The same lists in OpenFOAM's face order, for order-dependent
    // per-face updates (multi-directional limiters): the PolyMesh's
    // internal faces, then its patches in order, the coupled faces
    // where their patch is (cellFaces puts them right after the
    // internal faces). Only coupled meshes differ.
    if (nG > 0) {
        // OpenFOAM sums a cell's faces in fvMesh order: the internal faces,
        // then each patch's faces in patch order. A coupled face (ghost) is
        // at its patch's place, so a nonConformalCyclic face comes after the
        // remainder of its original patch, and the error faces last, as in
        // the boundary list.
        const label np = static_cast<label>(patches_.size());
        std::vector<label> ghostPatch(static_cast<std::size_t>(nG), -1);
        {
            std::vector<std::pair<label, label>> starts;
            for (label pi = 0; pi < np; ++pi)
                if (cp.patchGhostStart[pi] >= 0) starts.emplace_back(cp.patchGhostStart[pi], pi);
            std::sort(starts.begin(), starts.end());
            for (std::size_t k = 0; k < starts.size(); ++k) {
                const label e = k + 1 < starts.size() ? starts[k + 1].first : nG;
                for (label g = starts[k].first; g < e; ++g) ghostPatch[static_cast<std::size_t>(g)] = starts[k].second;
            }
        }
        std::vector<label> patchKey(static_cast<std::size_t>(np) + 1, 0);
        {
            label acc = nPI;
            for (label pi = 0; pi < np; ++pi) {
                patchKey[static_cast<std::size_t>(pi)] = acc;
                label n = patches_[static_cast<std::size_t>(pi)].size;
                if (cp.patchGhostStart[pi] >= 0) {
                    label m = 0;
                    for (label g = 0; g < nG; ++g) m += ghostPatch[static_cast<std::size_t>(g)] == pi;
                    n = std::max(n, m);
                }
                acc += n;
            }
            patchKey[static_cast<std::size_t>(np)] = acc;
        }
        std::vector<label> boundaryKey(static_cast<std::size_t>(nFaces_ - nInternalFaces_), -1);
        for (label pi = 0; pi < np; ++pi) {
            const Patch& p = patches_[static_cast<std::size_t>(pi)];
            if (cp.patchGhostStart[pi] >= 0) continue;
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i;
                if (f >= nInternalFaces_ && f < nFaces_)
                    boundaryKey[static_cast<std::size_t>(f - nInternalFaces_)] =
                        patchKey[static_cast<std::size_t>(pi)] + i;
            }
        }
        // Control (VELA_COUPLED_FACE_ORDER_POLY=1): coupled faces at their
        // poly face, appended faces last (the order before 2026-12-29).
        const bool polyOrder = std::getenv("VELA_COUPLED_FACE_ORDER_POLY") != nullptr;
        const label nPlain = nPF + nG;
        auto key = [&](label f) -> label {
            if (polyOrder) return f < nPlain ? polyFace_[f] : nPlain + f;
            if (f < nPI) return f;
            if (f < nInternalFaces_) {
                const label g = f - nPI;
                const label pi = ghostPatch[static_cast<std::size_t>(g)];
                return pi < 0 ? patchKey[static_cast<std::size_t>(np)] + f
                              : patchKey[static_cast<std::size_t>(pi)] + (g - cp.patchGhostStart[pi]);
            }
            const label k = boundaryKey[static_cast<std::size_t>(f - nInternalFaces_)];
            return k >= 0 ? k : patchKey[static_cast<std::size_t>(np)] + f;
        };
        std::vector<label> order;
        order.reserve(static_cast<std::size_t>(nFaces_));
        for (label f = 0; f < nFaces_; ++f)
            if (listed[f]) order.push_back(f);
        std::stable_sort(order.begin(), order.end(), [&](label a, label b) { return key(a) < key(b); });
        std::vector<label> foam(offsets.back());
        std::vector<label> fill2(offsets.begin(), offsets.end() - 1);
        for (const label f : order) {
            foam[fill2[owner[f]]++] = f;
            if (f < nPI) foam[fill2[neighbour[f]]++] = f;
        }
        cellFacesFoam_.assign(foam);
    } else {
        cellFacesFoam_ = Array<label>();
    }
}

void FvMesh::setFaceAreas(const std::vector<std::pair<label, Vec3>>& faces) {
    if (faces.empty()) return;
    // Only these faces change: set on the device (and in the host copy when
    // it is current).
    std::vector<label> f;
    std::vector<Vec3> a;
    std::vector<scalar> m;
    f.reserve(faces.size());
    a.reserve(faces.size());
    m.reserve(faces.size());
    for (const auto& [fi, s] : faces) {
        if (fi < 0 || fi >= nFaces_) throw std::out_of_range("FvMesh::setFaceAreas: face out of range");
        if (!geometryStale_) geometry_.faceAreas.at(fi) = s;
        f.push_back(fi);
        a.push_back(s);
        m.push_back(mag(s));
    }
    scatterFaceAreas(Sf_.data(), magSf_.data(), f, a, m);
}

void FvMesh::setCellGeometry(const std::vector<label>& cells, const std::vector<scalar>& V,
                             const std::vector<Vec3>& C) {
    if (cells.empty()) return;
    if (moving_ || deviceGeometry_)
        throw std::runtime_error("FvMesh::setCellGeometry: the mesh moves (its geometry is rebuilt each step)");
    if (geometryStale_) refreshHostGeometry();
    // The device arrays also hold the ghost cells (kept).
    std::vector<Vec3> Ch = C_.toHost();
    std::vector<scalar> Vh = V_.toHost();
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const auto c = static_cast<std::size_t>(cells[i]);
        geometry_.cellVolumes.at(c) = V[i];
        geometry_.cellCentres.at(c) = C[i];
        Vh.at(c) = V[i];
        Ch.at(c) = C[i];
    }
    V_.assign(Vh);
    C_.assign(Ch);
}

void FvMesh::setFaceDeltaCoeffs(label start, const Array<scalar>& values) {
    const label n = values.size();
    if (n == 0) return;
    if (start < 0 || start + n > nFaces_) throw std::out_of_range("FvMesh::setFaceDeltaCoeffs: faces out of range");
    mem::copyBackendToBackend(deltaCoeffs_.data() + start, values.data(), sizeof(scalar) * static_cast<std::size_t>(n));
    mem::copyBackendToBackend(nonOrthDeltaCoeffs_.data() + start, values.data(),
                              sizeof(scalar) * static_cast<std::size_t>(n));
}

namespace {
bool envFlag(const char* name) {
    const char* v = std::getenv(name);
    return v && *v && std::string(v) != "0";
}

// VELA_CHECK_DEVICE_GEOMETRY: the backend geometry against the host loops,
// bit for bit.
void checkDeviceGeometry(const PolyMesh& moved, const std::vector<Vec3>& oldPoints, const DeviceGeometry& dg) {
    const std::vector<scalar> hsv = faceSweptVolumes(moved, oldPoints, moved.points);
    const MeshGeometry h = computeGeometry(moved);
    const std::vector<scalar> sv = dg.sweptVolumes();
    const MeshGeometry g = dg.toHost();
    const auto same = [](const auto& a, const auto& b) {
        return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), sizeof(a[0]) * a.size()) == 0);
    };
    const bool ok = same(sv, hsv) && same(g.faceCentres, h.faceCentres) && same(g.faceAreas, h.faceAreas) &&
                    same(g.cellCentres, h.cellCentres) && same(g.cellVolumes, h.cellVolumes);
    std::fprintf(stderr, "VELA_CHECK_DEVICE_GEOMETRY: %s\n", ok ? "identical" : "DIFFERENT");
    if (!ok) throw std::runtime_error("device geometry differs from the host geometry");
}
}  // namespace

namespace {

// OpenFOAM face::areaNormal: the triangles from each edge to the point
// average, the centre point last in each.
Vec3 ofFaceAreaNormal(const PolyMesh& m, label f) {
    const label* v = m.face(f);
    const label n = m.faceSize(f);
    const auto& P = m.points;
    auto tri = [](const Vec3& a, const Vec3& b, const Vec3& c) { return scalar(0.5) * cross(b - a, c - a); };
    if (n == 3) return tri(P[v[0]], P[v[1]], P[v[2]]);
    Vec3 c{};
    for (label k = 0; k < n; ++k) c += P[v[k]];
    c /= scalar(n);
    Vec3 a{};
    for (label k = 0; k < n; ++k) a += tri(P[v[k]], P[v[(k + 1) % n]], c);
    return a;
}

}  // namespace

// v2412 cyclicAMIFvPatch::movePoints with createAMIFaces: the owner side's
// mesh fluxes scale by the split face's area over its geometric area (at
// the new points), the neighbour's are minus their partner's.
void scaleSplitAmiSweptVolumes(const PolyMesh& m, std::vector<scalar>& sv) {
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
        const Patch& p = m.patches[pi];
        if (p.coupling.amiFaceAreas.empty() && !p.coupling.amiPartnerGlobal) continue;
        label ni = -1;
        for (std::size_t q = 0; q < m.patches.size(); ++q)
            if (m.patches[q].name == p.coupling.neighbourPatch) ni = static_cast<label>(q);
        if (ni < 0 || static_cast<label>(pi) > ni) continue;  // the owner side does both
        const Patch& nb = m.patches[static_cast<std::size_t>(ni)];
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i;
            sv[f] *= mag(p.coupling.amiFaceAreas[i]) / mag(ofFaceAreaNormal(m, f));
        }
        if (p.coupling.amiPartnerGlobal) {
            // The partners may be on other processes (collective).
            const std::vector<scalar> mine(sv.begin() + p.start, sv.begin() + p.start + p.size);
            const std::vector<scalar> all = parallel::allGathervOf(mine);
            for (label j = 0; j < nb.size; ++j)
                sv[nb.start + j] = -all[static_cast<std::size_t>(nb.coupling.amiPartner[j])];
            continue;
        }
        for (label j = 0; j < nb.size; ++j) {
            const label partner = nb.coupling.amiPartner[j];
            sv[nb.start + j] = -sv[p.start + partner];
        }
    }
}

// FvMesh::build's face and cell arrays from deviceGeometry_ (its last
// compute, with the stitched poly faces set): the same numbering and
// formulas, with only the faces that have their own geometry (the stitched
// ghost faces and the error faces) computed on the host.
void FvMesh::buildOnDevice(const PolyMesh& mesh, bool sameTopology, label nPI, label nG, label nE) {
    const Couplings& cp = couplings_;
    const std::vector<label>& polyFace = polyFace_;
    DeviceGeometry::FaceOverrides ov;
    if (!cp.ghostOwnGeometry.empty())
        for (label gi = 0; gi < std::min(nG, static_cast<label>(cp.ghostOwnGeometry.size())); ++gi)
            if (cp.ghostOwnGeometry[gi]) {
                ov.faces.push_back(nPI + gi);
                ov.kinds.push_back(1);
                ov.Sf.push_back(cp.ghostSf[gi]);
                ov.Cf.push_back(cp.ghostCf[gi]);
            }
    if (nE > 0) {
        if (!geometry_.stitch) throw std::logic_error("nonConformalError faces: the mesh was not stitched");
        const ncc::StitchResult& st = *geometry_.stitch;
        std::unordered_map<label, std::size_t> changed;
        for (std::size_t i = 0; i < st.changedFaces.size(); ++i) changed[st.changedFaces[i]] = i;
        const scalar rootVSmall = std::sqrt(std::numeric_limits<scalar>::min());
        for (label k = 0; k < nE; ++k) {
            const label f = errorStart_ + k;
            const auto it = changed.find(polyFace[f]);
            if (it == changed.end()) throw std::logic_error("nonConformalError faces: original face not stitched");
            const ncc::D3 a = st.changedPolySf[it->second], c = st.changedPolyCf[it->second];
            const Vec3 Sf(scalar(a.x), scalar(a.y), scalar(a.z));
            ov.faces.push_back(f);
            ov.kinds.push_back(3);
            ov.Sf.push_back(Sf * ((k % 2 == 0 ? rootVSmall : -rootVSmall) / mag(Sf)));
            ov.Cf.push_back(Vec3(scalar(c.x), scalar(c.y), scalar(c.z)));
        }
    }
    if (!sameTopology) {
        std::vector<label> owner(nFaces_), neighbour(nInternalFaces_);
        for (label f = 0; f < nFaces_; ++f) owner[f] = mesh.owner[polyFace[f]];
        for (label f = 0; f < nPI; ++f) neighbour[f] = mesh.neighbour[f];
        for (label gi = 0; gi < nG; ++gi) neighbour[nPI + gi] = nCells_ + gi;
        uploadTopology(owner, neighbour, nPI, mesh.nFaces());
    }
    if (polyFaceDev_.size() != nFaces_) polyFaceDev_.assign(polyFace_);
    if (nG > 0) {
        coupledWeightDev_.assign(cp.weight);
        coupledDeltaDev_.assign(cp.delta);
        std::vector<label> gvc(static_cast<std::size_t>(nG));
        for (label g = 0; g < nG; ++g) {
            const label d0 = cp.donorOffsets[g], d1 = cp.donorOffsets[g + 1];
            gvc[g] = d1 > d0 ? cp.donorCells[d0] : mesh.owner[polyFace_[nPI + g]];
        }
        ghostVolumeCellDev_.assign(gvc);
    }
    auto sized = [](auto& a, label n) {
        if (a.size() != n) a = std::remove_reference_t<decltype(a)>(n);
    };
    sized(Sf_, nFaces_);
    sized(Cf_, nFaces_);
    sized(magSf_, nFaces_);
    sized(weights_, nFaces_);
    sized(deltaCoeffs_, nFaces_);
    sized(nonOrthDeltaCoeffs_, nFaces_);
    sized(sweptVolumes_, nFaces_);
    sized(C_, nCells_ + nG);
    sized(V_, nCells_ + nG);
    DeviceGeometry::FvArrays a;
    a.nCells = nCells_;
    a.nGhosts = nG;
    a.nFaces = nFaces_;
    a.nInternalFaces = nInternalFaces_;
    a.polyFace = polyFaceDev_.data();
    a.owner = owner_.data();
    a.neighbour = neighbour_.data();
    a.coupledWeight = coupledWeightDev_.data();
    a.coupledDelta = coupledDeltaDev_.data();
    a.ghostVolumeCell = ghostVolumeCellDev_.data();
    a.Sf = Sf_.data();
    a.Cf = Cf_.data();
    a.C = C_.data();
    a.V = V_.data();
    a.magSf = magSf_.data();
    a.weights = weights_.data();
    a.deltaCoeffs = deltaCoeffs_.data();
    a.nonOrthDeltaCoeffs = nonOrthDeltaCoeffs_.data();
    a.sweptVolumes = sweptVolumes_.data();
    deviceGeometry_->assemble(a);
    DeviceGeometry::applyOverrides(ov, a);
    uploadCouplings();
    // The host arrays are FvMesh-numbered again on request (the stitch
    // result stays).
    geometry_.faceAreas.clear();
    geometry_.faceCentres.clear();
    geometry_.cellCentres.clear();
    geometry_.cellVolumes.clear();
    geometryStale_ = true;
}

// Moving OpenFOAM 13 non-conformal couples with the geometry on the
// backend: the poly geometry computed there, stitched on the host (which
// downloads it), the stitched faces set, and the FvMesh arrays assembled
// there (buildOnDevice). Serial runs without couples between regions,
// cyclicACMI or boundary couplings; otherwise false (the host path).
bool FvMesh::moveStitchedOnDevice(const PolyMesh& moved, const std::vector<Vec3>& oldPoints,
                                  const Couplings* couplings) {
    bool ncc = false;
    for (const Patch& p : moved.patches) {
        if (p.type == "nonConformalMappedWall" || p.type == "nonConformalProcessorCyclic") return false;
        if (p.type == "nonConformalCyclic") ncc = true;
    }
    if (!ncc || couplings || parallel::nRanks() > 1) return false;
    static const bool check = envFlag("VELA_CHECK_DEVICE_GEOMETRY");
    if (!deviceGeometry_ || !deviceGeometry_->matches(moved)) {
        deviceGeometry_ = std::make_unique<DeviceGeometry>(moved);
        // Only couples (no other coupled patches): the stitch and the
        // couplings read the original patches' faces and their cells.
        stitchPartial_ = true;
        std::vector<label> faces, cells;
        stitchFaceMask_.assign(static_cast<std::size_t>(moved.nFaces()), 0);
        auto patchOf = [&](const std::string& name) -> const Patch* {
            for (const Patch& q : moved.patches)
                if (q.name == name) return &q;
            return nullptr;
        };
        for (const Patch& p : moved.patches) {
            if (p.type == "nonConformalCyclic") {
                const Patch* op = patchOf(p.coupling.originalPatch);
                if (!op) {
                    stitchPartial_ = false;
                    break;
                }
                for (label i = 0; i < op->size; ++i) {
                    const label f = op->start + i;
                    if (stitchFaceMask_[static_cast<std::size_t>(f)]) continue;
                    stitchFaceMask_[static_cast<std::size_t>(f)] = 1;
                    faces.push_back(f);
                    cells.push_back(moved.owner[static_cast<std::size_t>(f)]);
                }
            } else if (isCoupledPatchType(p.type)) {
                stitchPartial_ = false;
            }
        }
        std::sort(cells.begin(), cells.end());
        cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        // The stitch also corrects the other faces of those cells (those
        // sharing an edge with an original face); a face it changes outside
        // these switches to the whole geometry.
        {
            std::vector<char> inCell(static_cast<std::size_t>(moved.nCells), 0);
            for (label c : cells) inCell[static_cast<std::size_t>(c)] = 1;
            for (label f = 0; f < moved.nFaces(); ++f) {
                const bool o = inCell[static_cast<std::size_t>(moved.owner[f])] != 0;
                const bool n = f < moved.nInternalFaces() && inCell[static_cast<std::size_t>(moved.neighbour[f])] != 0;
                if ((o || n) && !stitchFaceMask_[static_cast<std::size_t>(f)]) {
                    stitchFaceMask_[static_cast<std::size_t>(f)] = 1;
                    faces.push_back(f);
                }
            }
        }
        stitchFacesDev_.assign(faces);
        stitchCellsDev_.assign(cells);
        stitchGeometry_ = MeshGeometry{};
    }
    deviceGeometry_->compute(oldPoints, moved.points, foundationGeometry());
    if (check) checkDeviceGeometry(moved, oldPoints, *deviceGeometry_);
    bool partial = stitchPartial_;
    if (partial) {
        stitchGeometry_.stitch.reset();
        deviceGeometry_->gatherInto(stitchFacesDev_, stitchCellsDev_, stitchGeometry_);
        stitchNonConformalCouples(moved, stitchGeometry_);
        if (stitchGeometry_.stitch)
            for (int f : stitchGeometry_.stitch->changedFaces)
                if (!stitchFaceMask_[static_cast<std::size_t>(f)]) partial = false;
        if (!partial) stitchPartial_ = false;  // (from now on, the whole geometry)
    }
    MeshGeometry whole;
    if (!partial) {
        whole = deviceGeometry_->toHost();
        stitchNonConformalCouples(moved, whole);
    }
    MeshGeometry& sg = partial ? stitchGeometry_ : whole;
    geometry_ = MeshGeometry{};
    geometry_.stitch = sg.stitch;
    if (sg.stitch) {
        const ncc::StitchResult& st = *sg.stitch;
        std::vector<label> faces(st.changedFaces.begin(), st.changedFaces.end());
        std::vector<Vec3> Sf, Cf;
        Sf.reserve(faces.size());
        Cf.reserve(faces.size());
        for (label f : faces) {
            Sf.push_back(sg.faceAreas[static_cast<std::size_t>(f)]);
            Cf.push_back(sg.faceCentres[static_cast<std::size_t>(f)]);
        }
        deviceGeometry_->setPolyFaces(faces, Sf, Cf);
    }
    const std::vector<label> ghostFaces = std::move(couplings_.ghostFace);
    const label nGhosts = couplings_.nGhosts;
    couplings_ = buildCouplings(moved, sg);
    if (couplings_.nGhosts != nGhosts)
        throw std::invalid_argument("FvMesh::movePoints: the moved couplings change the ghosts");
    build(moved, couplings_.ghostFace == ghostFaces, true);
    return true;
}

void FvMesh::movePoints(const PolyMesh& moved, const std::vector<Vec3>& oldPoints, bool newTimeStep,
                        const Couplings* couplings) {
    for (const Patch& p : moved.patches) {
        if (!couplings && (p.type == "processor" || p.type == "processorCyclic")) {
            throw std::logic_error("FvMesh::movePoints: a decomposed mesh needs the moved couplings");
        }
        if (p.type == "cyclicACMI" && couplings)
            io::refuse("dynamicMesh", "decomposed moving meshes with cyclicACMI patches are not supported yet");
    }
    if (static_cast<label>(oldPoints.size()) != moved.nPoints() || moved.nCells != nCells_) {
        throw std::invalid_argument("FvMesh::movePoints: the moved mesh does not match");
    }
    geometryVersion_ = nextGeometryVersion();
    if (newTimeStep || !moving_) {
        if (oldCf_.size() != Cf_.size()) oldCf_ = Array<Vec3>(Cf_.size());
        if (Cf_.size() > 0) mem::copyBackendToBackend(oldCf_.data(), Cf_.data(), sizeof(Vec3) * Cf_.size());
        oldFaceCentresStale_ = true;
        if (hasV00cn_ && V00cn_.size() == V0_.size() && V0_.size() > 0)
            mem::copyBackendToBackend(V00cn_.data(), V0_.data(), sizeof(scalar) * V0_.size());
        if (V0_.size() != V_.size()) V0_ = Array<scalar>(V_.size());
        if (V00_.size() != V_.size()) V00_ = Array<scalar>(V_.size());
        // V00 <- V0 (the volumes before the first move on the first one)
        if (V_.size() > 0)
            mem::copyBackendToBackend(V00_.data(), moving_ || presetV0_ ? V0_.data() : V_.data(),
                                      sizeof(scalar) * V_.size());
        presetV0_ = false;
        if (V_.size() > 0) mem::copyBackendToBackend(V0_.data(), V_.data(), sizeof(scalar) * V_.size());
        if (!topoOldV0_.empty()) {
            // A topology change at the start of this step (v2412
            // fvMesh::updateMesh: storeOldVol(oldCellVolumes)).
            V0_.assign(topoOldV0_);
            V00_.assign(topoOldV00_.empty() ? topoOldV0_ : topoOldV00_);
            topoOldV0_.clear();
            topoOldV00_.clear();
        }
    }
    moving_ = true;

    // The geometry on the backend (bit for bit the host's), unless face
    // areas need the cyclicACMI overlap scaling or faces have boundary
    // couplings (built on the host). VELA_HOST_GEOMETRY=1 keeps the host
    // loops; VELA_CHECK_DEVICE_GEOMETRY=1 compares the two every move.
    static const bool hostOnly = envFlag("VELA_HOST_GEOMETRY");
    // Split AMI faces (v2412 createAMIFaces) too: their areas are set.
    const bool acmi = std::any_of(moved.patches.begin(), moved.patches.end(), [](const Patch& p) {
        return p.type == "cyclicACMI" || !p.coupling.amiFaceAreas.empty();
    });
    if (!hostOnly && !acmi && !boundaryCoupling_ && moveOnDevice(moved, oldPoints, couplings)) return;
    if (!hostOnly && !acmi && !boundaryCoupling_ && moveStitchedOnDevice(moved, oldPoints, couplings)) return;

    std::vector<scalar> sv;
    bool sameTopology = false;
    if (deviceGeometry_ && !hostOnly && !acmi && !boundaryCoupling_) {
        // New coupled faces (moveOnDevice built the couplings): the FvMesh
        // arrays are built again on the host from the device geometry.
        sv = deviceGeometry_->sweptVolumes();
        geometry_ = deviceGeometry_->toHost();
    } else {
        sv = faceSweptVolumes(moved, oldPoints, moved.points);
        scaleSplitAmiSweptVolumes(moved, sv);
        geometry_ = computeGeometry(moved);
        // The faces and their cells stay; coupled (AMI) faces change only
        // their donors and transforms, which build() uploads again.
        const std::vector<label> ghostFaces = std::move(couplings_.ghostFace);
        const label nGhosts = couplings_.nGhosts;
        if (couplings) {
            if (couplings->nGhosts != nGhosts) {
                throw std::invalid_argument("FvMesh::movePoints: the moved couplings change the ghosts (" +
                                            std::to_string(nGhosts) + " -> " + std::to_string(couplings->nGhosts) + ", " + std::to_string(nCells_) + " cells" +
                                            ")");
            }
            couplings_ = *couplings;
        } else {
            couplings_ = buildCouplings(moved, geometry_);
        }
        sameTopology = couplings_.ghostFace == ghostFaces;
    }
    geometryStale_ = false;
    build(moved, sameTopology);
    std::vector<scalar> swept(static_cast<std::size_t>(nFaces_));
    // (none on the error faces: their mesh flux is set by the solver)
    // (nor on the faces of couples between regions, after the poly faces)
    const label e0 = errorStart_, e1 = errorStart_ + nErrorFaces_;
    const label m0 = mappedStart_, m1 = mappedStart_ + nMappedFaces_;
    for (label f = 0; f < nFaces_; ++f)
        swept[f] = (f >= e0 && f < e1) || (f >= m0 && f < m1) ? scalar(0) : sv[polyFace_[f]];
    sweptVolumes_.assign(swept);
}

bool FvMesh::moveOnDevice(const PolyMesh& moved, const std::vector<Vec3>& oldPoints, const Couplings* couplings) {
    // Non-conformal couples are stitched again (computeGeometry) on the host.
    if (std::any_of(moved.patches.begin(), moved.patches.end(), [](const Patch& p) {
            return p.type == "nonConformalCyclic" || p.type == "nonConformalMappedWall" ||
                   p.type == "nonConformalProcessorCyclic";
        }))
        return false;
    static const bool check = envFlag("VELA_CHECK_DEVICE_GEOMETRY");
    if (!deviceGeometry_ || !deviceGeometry_->matches(moved)) deviceGeometry_ = std::make_unique<DeviceGeometry>(moved);
    deviceGeometry_->compute(oldPoints, moved.points, foundationGeometry());
    if (check) checkDeviceGeometry(moved, oldPoints, *deviceGeometry_);

    // The faces and their cells stay; coupled (AMI) faces change only their
    // donors and transforms. The couplings are built on the host from the
    // geometry (only meshes with coupled patches download it).
    const std::vector<label> ghostFaces = couplings_.ghostFace;
    const label nGhosts = couplings_.nGhosts;
    if (couplings) {
        if (couplings->nGhosts != nGhosts) {
            throw std::invalid_argument("FvMesh::movePoints: the moved couplings change the ghosts (" +
                                        std::to_string(nGhosts) + " -> " + std::to_string(couplings->nGhosts) + ")");
        }
        couplings_ = *couplings;
    } else {
        const bool coupled = std::any_of(moved.patches.begin(), moved.patches.end(),
                                         [](const Patch& p) { return isCoupledPatchType(p.type); });
        couplings_ = buildCouplings(moved, coupled ? deviceGeometry_->toHost() : MeshGeometry{});
    }
    // New coupled faces: the FvMesh arrays are built again on the host.
    if (couplings_.ghostFace != ghostFaces) return false;

    const Couplings& cp = couplings_;
    const label nG = cp.nGhosts;
    const label nPI = nInternalFaces_ - nG;
    if (polyFaceDev_.size() != nFaces_) polyFaceDev_.assign(polyFace_);
    if (nG > 0) {
        coupledWeightDev_.assign(cp.weight);
        coupledDeltaDev_.assign(cp.delta);
        std::vector<label> gvc(static_cast<std::size_t>(nG));
        for (label g = 0; g < nG; ++g) {
            const label d0 = cp.donorOffsets[g], d1 = cp.donorOffsets[g + 1];
            gvc[g] = d1 > d0 ? cp.donorCells[d0] : moved.owner[polyFace_[nPI + g]];
        }
        ghostVolumeCellDev_.assign(gvc);
    }
    if (sweptVolumes_.size() != nFaces_) sweptVolumes_ = Array<scalar>(nFaces_);
    DeviceGeometry::FvArrays a;
    a.nCells = nCells_;
    a.nGhosts = nG;
    a.nFaces = nFaces_;
    a.nInternalFaces = nInternalFaces_;
    a.polyFace = polyFaceDev_.data();
    a.owner = owner_.data();
    a.neighbour = neighbour_.data();
    a.coupledWeight = coupledWeightDev_.data();
    a.coupledDelta = coupledDeltaDev_.data();
    a.ghostVolumeCell = ghostVolumeCellDev_.data();
    a.Sf = Sf_.data();
    a.Cf = Cf_.data();
    a.C = C_.data();
    a.V = V_.data();
    a.magSf = magSf_.data();
    a.weights = weights_.data();
    a.deltaCoeffs = deltaCoeffs_.data();
    a.nonOrthDeltaCoeffs = nonOrthDeltaCoeffs_.data();
    a.sweptVolumes = sweptVolumes_.data();
    deviceGeometry_->assemble(a);
    uploadCouplings();
    geometryStale_ = true;
    return true;
}

std::vector<scalar> FvMesh::hostCellVolumes() const {
    if (!geometryStale_) return geometry_.cellVolumes;
    std::vector<scalar> v = V_.toHost();
    v.resize(static_cast<std::size_t>(nCells_));
    return v;
}

std::vector<Vec3> FvMesh::cellCentresAt(const Array<label>& cells) const {
    const label n = cells.size();
    Array<Vec3> out(n);
    if (n > 0) {
        const Vec3* C = C_.data();
        const label* idx = cells.data();
        Vec3* o = out.data();
        parallel_for(n, VELA_LAMBDA(label i) { o[i] = C[idx[i]]; });
    }
    return out.toHost();
}

std::vector<scalar> FvMesh::magSfAt(label start, label n) const {
    if (start < 0 || n < 0 || start + n > nFaces_) throw std::out_of_range("FvMesh::magSfAt: faces out of range");
    std::vector<scalar> m(static_cast<std::size_t>(n));
    if (n == 0) return m;
    if (!geometryStale_) {
        for (label i = 0; i < n; ++i) m[static_cast<std::size_t>(i)] = mag(geometry_.faceAreas[start + i]);
    } else {
        mem::copyBackendToHost(m.data(), magSf_.data() + start, sizeof(scalar) * static_cast<std::size_t>(n));
    }
    return m;
}

std::vector<Vec3> FvMesh::faceAreasAt(label start, label n) const {
    if (start < 0 || n < 0 || start + n > nFaces_) throw std::out_of_range("FvMesh::faceAreasAt: faces out of range");
    std::vector<Vec3> a(static_cast<std::size_t>(n));
    if (n == 0) return a;
    if (!geometryStale_) {
        std::copy(geometry_.faceAreas.begin() + start, geometry_.faceAreas.begin() + start + n, a.begin());
    } else {
        mem::copyBackendToHost(a.data(), Sf_.data() + start, sizeof(Vec3) * static_cast<std::size_t>(n));
    }
    return a;
}

std::vector<Vec3> FvMesh::cellCentresHost() const {
    if (!geometryStale_) return geometry_.cellCentres;
    std::vector<Vec3> c = C_.toHost();
    c.resize(static_cast<std::size_t>(nCells_));
    return c;
}

namespace {
std::mutex& hostGeometryMutex() {
    static std::mutex m;
    return m;
}
}  // namespace

void FvMesh::refreshHostGeometry() const {
    std::lock_guard<std::mutex> lock(hostGeometryMutex());
    if (!geometryStale_.load(std::memory_order_relaxed)) return;
    geometry_.faceAreas = Sf_.toHost();
    geometry_.faceCentres = Cf_.toHost();
    geometry_.cellCentres = C_.toHost();
    geometry_.cellCentres.resize(static_cast<std::size_t>(nCells_));
    geometry_.cellVolumes = V_.toHost();
    geometry_.cellVolumes.resize(static_cast<std::size_t>(nCells_));
    geometryStale_.store(false, std::memory_order_release);
}

void FvMesh::releaseHostGeometry() const {
    std::lock_guard<std::mutex> lock(hostGeometryMutex());
    if (geometryStale_.load(std::memory_order_relaxed)) return;
    std::vector<Vec3>().swap(geometry_.faceAreas);
    std::vector<Vec3>().swap(geometry_.faceCentres);
    std::vector<Vec3>().swap(geometry_.cellCentres);
    std::vector<scalar>().swap(geometry_.cellVolumes);
    geometryStale_.store(true, std::memory_order_release);
}

void FvMesh::uploadCouplings() {
    const Couplings& cp = couplings_;
    if (cp.nGhosts > 0) {
        donorOffsets_.assign(cp.donorOffsets);
        if (!cp.donorCells.empty()) {
            donorCells_.assign(cp.donorCells);
            donorWeights_.assign(cp.donorWeights);
        }
        ghostTransform_.assign(cp.ghostTransform);
        if (!cp.transforms.empty()) transforms_.assign(cp.transforms);
        donorTransform_.assign(cp.donorTransform);
    }
}

void FvMesh::requestV00() const {
    if (hasV00cn_ && V00cn_.size() == V_.size()) return;
    const Array<scalar>& v0 = moving_ || presetV0_ ? V0_ : V_;
    V00cn_ = Array<scalar>(v0.size());
    if (v0.size() > 0) mem::copyBackendToBackend(V00cn_.data(), v0.data(), sizeof(scalar) * v0.size());
    hasV00cn_ = true;
}

FvMeshView FvMesh::view() const {
    FvMeshView v;
    v.nCells = nCells_;
    v.nFaces = nFaces_;
    v.nInternalFaces = nInternalFaces_;
    v.owner = owner_.data();
    v.neighbour = neighbour_.data();
    v.Sf = Sf_.data();
    v.magSf = magSf_.data();
    v.Cf = Cf_.data();
    v.C = C_.data();
    v.V = V_.data();
    v.V0 = moving_ ? V0_.data() : V_.data();
    v.V00 = moving_ ? V00_.data() : V_.data();
    v.V00cn = hasV00cn_ && V00cn_.size() == V_.size() ? V00cn_.data() : v.V0;
    v.weights = weights_.data();
    v.deltaCoeffs = deltaCoeffs_.data();
    v.nonOrthDeltaCoeffs = nonOrthDeltaCoeffs_.data();
    v.cellFaceOffsets = cellFaceOffsets_.data();
    v.cellFaces = cellFaces_.data();
    v.cellFacesFoam = cellFacesFoam_.size() > 0 ? cellFacesFoam_.data() : cellFaces_.data();
    v.nGhosts = couplings_.nGhosts;
    return v;
}

GhostView FvMesh::ghostView() const {
    GhostView v;
    v.nCells = nCells_;
    v.nGhosts = couplings_.nGhosts;
    v.donorOffsets = donorOffsets_.data();
    v.donorCells = donorCells_.data();
    v.donorWeights = donorWeights_.data();
    v.transform = ghostTransform_.data();
    v.transforms = transforms_.data();
    v.donorTransform = donorTransform_.size() > 0 ? donorTransform_.data() : nullptr;
    return v;
}

void FvMesh::presetOldVolumes(const std::vector<scalar>& V0) {
    if (static_cast<label>(V0.size()) != nCells_) throw std::invalid_argument("FvMesh::presetOldVolumes: size mismatch");
    // Decomposed: the read volumes are the owned cells; the arrays also
    // hold the ghost cells (a size mismatch would re-size, and so zero,
    // V0 at the first move). Ghost slots keep the current volumes (the
    // time derivatives are cell-local).
    std::vector<scalar> all = V0;
    if (V_.size() > nCells_) {
        const std::vector<scalar> v = V_.toHost();
        all.insert(all.end(), v.begin() + nCells_, v.end());
    }
    V0_.assign(all);
    presetV0_ = true;
}

}  // namespace vela
