// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Adaptive mesh refinement of the incompressible transient solvers
// (pimpleFoam and interFoam with a dynamicRefineFvMesh), following
// OpenFOAM v1912:
//
//  - at the start of every refineInterval-th time step (after the time
//    increment) the refinement field selects cells to split into 8 and
//    split cells to merge back (vela/mesh/dynamic_refinement.hpp);
//  - the fields are mapped to the new mesh as v1912's mapPolyMesh does:
//    new cells copy their parent, merged cells take the volume-weighted
//    mean of their children; a face split by a refinement copies its
//    parent face's value (the whole flux, no flip), a merged face takes the
//    mean of its parts, and a new face inside a refined cell takes the mean
//    over the other faces of its two cells (fluxes: of the flux velocities
//    phi Sf/|Sf|^2, dotted with its own Sf);
//  - the solver is rebuilt on the new mesh from the mapped fields (served
//    through an io::CaseOverlay) and continues the time step: with
//    correctPhi (the default), phi becomes the flux of the mapped Uf, made
//    divergence free by CorrectPhi.
//  Between changes the mesh is static, but as a dynamic mesh the pressure
//  equation's flux correction uses Uf's old time level.
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <ostream>
#include <random>
#include <sstream>
#include <type_traits>
#include <unordered_map>

#include "../utilities/coupled_order13.hpp"
#include "../utilities/decomposition.hpp"
#include "../utilities/refinement_history.hpp"
#include "../utilities/snappy_parallel.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/dynamic_refinement.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/geometry_kernels.hpp"
#include "vela/mesh/layer_addition_removal.hpp"
#include "vela/mesh/refined_base_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/split_ami.hpp"
#include "vela/parallel/split_ncc.hpp"
#include "vela/solvers/body_motion.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/solvers/laplacian_motion.hpp"

namespace fs = std::filesystem;

namespace vela::solvers {

// A decomposed OpenFOAM 13/14 refiner run that follows the serial run:
// per processor cell its label in the undecomposed mesh (kept through each
// refinement and unrefinement), and the undecomposed cell count.
struct SerialLabels {
    std::vector<label> cell;
    long long nCells = 0;
    // With non-conformal couples (their stitch takes the serial mesh's
    // face order): per processor face its serial label and whether this
    // processor sees it from the serial neighbour side, per point an
    // identity shared by the processors holding it (a free number for new
    // points: nextPoint), and the serial mesh's patches (start, size).
    bool ncc = false;
    std::vector<label> face, point;
    std::vector<char> flip;
    label nextPoint = 0;
    std::vector<Patch> patches;
    // (the boundary faces' points before a refinement: a split face's
    // first part keeps its label)
    std::vector<std::vector<label>> oldBoundary;
};

struct MeshRefinement {
    std::unique_ptr<io::Dictionary> dict;
    DynamicRefinementControls controls;
    std::unique_ptr<DynamicRefinement> engine;
    std::string snapshotDir;   // the rebuilt solvers' fields
    bool meshWritten = false;  // the current mesh is written
    bool changed = false;      // the topology changed in this run
    bool memoryWarned = false;  // the whole-mesh memory warning is out
    // Values OpenFOAM computes once on the starting mesh (interfaceProperties'
    // deltaN), kept for the rebuilt solvers.
    std::map<std::string, scalar> startValues;
    // An OpenFOAM Foundation mover with the refiner: the motion's initial
    // points of the current mesh, for the rebuilt solver (empty before the
    // first change).
    std::vector<Vec3> points0;
    // ... moved by a body (rigidBodyMotion): its state, and the start time
    // of the run (where its pointDisplacement conditions are).
    std::vector<double> bodyState;
    std::vector<double> bodyWeights;     // per point of the current mesh
    std::vector<Vec3> bodyDisplacement;  // the mapped point displacements
    std::string bodyStartTime;
    // A decomposed run: every processor holds the whole (undecomposed) mesh
    // in the engine and refines it as v1912's synchronised hexRef8 does
    // (children stay on their parent's processor); this processor's mesh is
    // its part of it, with the addressing below.
    struct Distribution {
        io::MeshExtras globalExtras;   // the undecomposed mesh's patches
        std::vector<label> cellProc;   // per engine cell: its processor
        std::vector<label> cellAddr;   // this processor's cell -> engine cell
        std::vector<label> pointAddr;  // this processor's point -> engine point
        std::vector<label> faceAddr;   // this processor's face -> engine face
        std::vector<char> faceFlip;    // ... seen from the engine face's neighbour side
        std::vector<Vec3> points0;     // a moving mesh's initial points, per engine point
    };
    std::unique_ptr<Distribution> dist;
    // A decomposed run whose processors each refine their own mesh (the
    // engine holds this processor's mesh, as v1912's hexRef8 does).
    bool local = false;
    // ... following the serial run (OpenFOAM 13/14): processorRefinement.
    std::shared_ptr<SerialLabels> serial;
    MeshRefinement() = default;
    MeshRefinement(const MeshRefinement&) = delete;
    MeshRefinement& operator=(const MeshRefinement&) = delete;
    ~MeshRefinement() {
        if (snapshotDir.empty()) return;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(snapshotDir, ec)) fs::remove(e.path(), ec);
        fs::remove(snapshotDir, ec);
    }
};

// A decomposed run that refines the whole mesh on every processor (OpenFOAM
// 13/14 refiner cases): roughly the host memory that mesh takes on each
// processor (about 2.8 kB a cell, measured on a refining cavity) against
// this node's memory shared by its processors. Warned once, by the master.
void warnWholeMeshMemory(MeshRefinement& r, long long cells, std::ostream& log) {
    if (r.memoryWarned || !parallel::master()) return;
    long long totalKb = 0;
    if (std::ifstream mi("/proc/meminfo"); mi) {
        std::string key, unit;
        long long v = 0;
        while (mi >> key >> v >> unit)
            if (key == "MemTotal:") totalKb = v;
    }
    if (totalKb <= 0) return;
    long long ranksHere = parallel::nRanks();
    if (const char* l = std::getenv("OMPI_COMM_WORLD_LOCAL_SIZE")) ranksHere = std::max(1LL, std::atoll(l));
    const double need = 2.8e3 * static_cast<double>(cells);
    const double share = 1024.0 * static_cast<double>(totalKb) / static_cast<double>(ranksHere);
    if (need < 0.5 * share) return;
    r.memoryWarned = true;
    std::ostringstream m;
    m.precision(1);
    m << std::fixed << "--> VelaCFD warning: this decomposed refinement keeps the whole mesh on every processor "
      << "(OpenFOAM 13/14 refiner cases do, to match the serial run); at " << cells << " cells that is about "
      << need / 1e9 << " GB per processor, and each of the " << ranksHere << " processors on this node has about "
      << share / 1e9 << " GB. Fewer processors per node leave more memory to each.\n";
    log << m.str();
}

struct LayerTopology {
    std::unique_ptr<LayerAdditionRemoval> engine;
    // The motion solver's initial points (points0), mapped through the
    // changes.
    std::vector<Vec3> points0;
    std::string snapshotDir;  // the rebuilt solvers' fields
    // The topology changed (in this run or before the start time): v1912
    // then writes the whole mesh, points0 and meshModifiers at every write.
    bool changed = false;
    LayerTopology() = default;
    LayerTopology(const LayerTopology&) = delete;
    LayerTopology& operator=(const LayerTopology&) = delete;
    ~LayerTopology() {
        if (snapshotDir.empty()) return;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(snapshotDir, ec)) fs::remove(e.path(), ec);
        fs::remove(snapshotDir, ec);
    }
};

// The meshToMesh topology changer a solver built from an overlay continues
// with (mesh_to_mesh_change.cpp).
std::shared_ptr<MeshToMeshChanger>& carriedMeshToMesh();

struct AmiTopology {
    PolyMesh base;              // the original faces (its points are not kept)
    label src = -1, tgt = -1;   // the cyclicAMI pair (src: the owner, lower index)
    std::vector<Vec3> points0;  // the motion's reference points
    std::string snapshotDir;
    // The volumes the rebuilt mesh's first move keeps as V0 and V00.
    std::vector<scalar> V0, V00;
    // Decomposed: the undecomposed face of each of this processor's source
    // and target faces (faceProcAddressing), so that the gathered pair is
    // walked in the serial face order (empty: process order).
    std::vector<label> globalSrc, globalTgt;
    AmiTopology() = default;
    AmiTopology(const AmiTopology&) = delete;
    AmiTopology& operator=(const AmiTopology&) = delete;
    ~AmiTopology() {
        if (snapshotDir.empty()) return;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(snapshotDir, ec)) fs::remove(e.path(), ec);
        fs::remove(snapshotDir, ec);
    }
};

namespace {

// The split-AMI topology a solver built from an overlay continues with.
std::shared_ptr<AmiTopology>& carriedAmi() {
    static thread_local std::shared_ptr<AmiTopology> a;
    return a;
}

// The refinement a solver built from an overlay continues with.
std::shared_ptr<MeshRefinement>& carriedRefinement() {
    static thread_local std::shared_ptr<MeshRefinement> r;
    return r;
}

// The layer topology a solver built from an overlay continues with.
std::shared_ptr<LayerTopology>& carriedLayers() {
    static thread_local std::shared_ptr<LayerTopology> l;
    return l;
}

// ---- field mapping ----------------------------------------------------------------

// Number of components of a "List<type>" token.
int listComponents(const std::string& t) {
    if (t.find("List<scalar>") != std::string::npos) return 1;
    if (t.find("List<vector>") != std::string::npos) return 3;
    if (t.find("List<symmTensor>") != std::string::npos) return 6;
    if (t.find("List<sphericalTensor>") != std::string::npos) return 1;
    if (t.find("List<tensor>") != std::string::npos) return 9;
    return 0;
}

std::string listText(const std::vector<double>& v, int n) {
    const char* type = n == 1 ? "scalar" : n == 3 ? "vector" : n == 6 ? "symmTensor" : "tensor";
    std::ostringstream os;
    os.precision(17);
    os << "nonuniform List<" << type << "> " << v.size() / static_cast<std::size_t>(n) << " (";
    for (std::size_t i = 0; i < v.size(); i += static_cast<std::size_t>(n)) {
        if (n == 1) {
            os << v[i] << " ";
        } else {
            os << "(";
            for (int c = 0; c < n; ++c) os << (c ? " " : "") << v[i + static_cast<std::size_t>(c)];
            os << ") ";
        }
    }
    os << ")";
    return os.str();
}

// One topology change: the meshes before and after and the map.
struct MeshChange {
    const PolyMesh* oldMesh;
    const PolyMesh* newMesh;
    const HexRefinementMap* map;
};

// Per new boundary face of patch `pi`, the old boundary faces (patch-local
// indices of the same patch) whose mean it takes (one for a copy).
std::vector<std::vector<label>> patchSources(const MeshChange& ch, std::size_t pi) {
    const Patch& np = ch.newMesh->patches[pi];
    const Patch& op = ch.oldMesh->patches[pi];
    std::vector<std::vector<label>> out(static_cast<std::size_t>(np.size));
    for (label k = 0; k < np.size; ++k) {
        const label f = np.start + k;
        if (ch.map->faceKind[f] == HexRefinementMap::FaceKind::merged) {
            for (label g : ch.map->faceSources[f]) out[k].push_back(g - op.start);
        } else {
            out[k].push_back(ch.map->faceMap[f] - op.start);
        }
    }
    return out;
}

std::vector<double> meanOf(const std::vector<double>& old, const std::vector<std::vector<label>>& src, int n) {
    std::vector<double> out(src.size() * static_cast<std::size_t>(n), 0.0);
    for (std::size_t i = 0; i < src.size(); ++i) {
        for (int c = 0; c < n; ++c) {
            double s = 0;
            for (label j : src[i]) s += old[static_cast<std::size_t>(j) * n + c];
            out[i * n + c] = s / static_cast<double>(src[i].size());
        }
    }
    return out;
}

// Maps the non-uniform entries of a patch dictionary (refValue, gradient, ...).
void mapPatchDict(io::Dictionary& d, const std::vector<std::vector<label>>& src, std::size_t oldSize) {
    for (const io::Entry* e : d.entries()) {
        if (!e->isStream() || e->keyword() == "value") continue;
        const io::TokenList& t = e->stream();
        if (t.empty() || !t[0].isWord("nonuniform") || t.size() < 2) continue;
        const int n =
            t[1].compound ? (t[1].compound->isLabel ? 0 : t[1].compound->nComponents) : listComponents(t[1].text);
        if (n == 0) continue;
        const std::vector<double> old = io::readPatchEntry(d, e->keyword(), n, oldSize);
        d.setText(e->keyword(), listText(meanOf(old, src, n), n));
    }
}

template <class T>
void fillBoundaryValues(const fv::VolField<T>& field, io::FieldData& d) {
    if (d.className.rfind("vol", 0) != 0) return;
    const std::vector<T> b = field.boundaryToHost();
    for (label i = 0; i < field.nPatches() && static_cast<std::size_t>(i) < d.patches.size(); ++i) {
        io::PatchFieldData& pd = d.patches[static_cast<std::size_t>(i)];
        const fv::PatchField<T>& pf = field.patchField(i);
        if (pd.hasValue || pf.isEmpty() || pf.coupled()) continue;
        pd.hasValue = true;
        pd.valueUniform = false;
        pd.value.clear();
        for (label k = 0; k < pf.size(); ++k) {
            if constexpr (std::is_same_v<T, scalar>) {
                pd.value.push_back(static_cast<double>(b[pf.boundaryStart() + k]));
            } else {
                const Vec3& v = b[pf.boundaryStart() + k];
                pd.value.insert(pd.value.end(), {double(v.x), double(v.y), double(v.z)});
            }
        }
    }
}

void mapField(io::FieldData& f, const MeshChange& ch, const std::vector<scalar>& oldVolumes,
              const MeshGeometry* newGeometry, bool foundation = false) {
    const int n = f.nComponents;
    const PolyMesh& om = *ch.oldMesh;
    const PolyMesh& nm = *ch.newMesh;
    const HexRefinementMap& map = *ch.map;
    const bool vol = f.className.rfind("vol", 0) == 0;
    const bool surface = f.className.rfind("surface", 0) == 0;
    if (!vol && !surface) throw std::runtime_error("adaptive refinement: cannot map field " + f.name);
    std::vector<std::vector<std::vector<label>>> bsrc(nm.patches.size());
    for (std::size_t pi = 0; pi < nm.patches.size(); ++pi) bsrc[pi] = patchSources(ch, pi);

    if (vol) {
        if (!f.internalUniform) {
            std::vector<double> out(map.cellMap.size() * static_cast<std::size_t>(n));
            for (std::size_t c = 0; c < map.cellMap.size(); ++c) {
                for (int k = 0; k < n; ++k) {
                    if (map.cellMap[c] >= 0) {
                        out[c * n + k] = f.internal[static_cast<std::size_t>(map.cellMap[c]) * n + k];
                    } else {
                        double s = 0, v = 0;
                        for (label o : map.cellSources[c]) {
                            s += oldVolumes[o] * f.internal[static_cast<std::size_t>(o) * n + k];
                            v += oldVolumes[o];
                        }
                        out[c * n + k] = s / v;
                    }
                }
            }
            f.internal = std::move(out);
        }
    } else {
        // All face values of the old mesh: internal, then the patches.
        const label nOldF = om.nFaces(), nOldI = om.nInternalFaces();
        std::vector<double> oldAll(static_cast<std::size_t>(nOldF) * n, 0.0);
        const std::vector<double> oi = f.internalValues(static_cast<std::size_t>(nOldI));
        std::copy(oi.begin(), oi.end(), oldAll.begin());
        for (std::size_t pi = 0; pi < om.patches.size() && pi < f.patches.size(); ++pi) {
            const Patch& p = om.patches[pi];
            const std::vector<double> pv = f.patchValues(pi, static_cast<std::size_t>(p.size));
            // A stitched non-conformal patch (no poly faces): its values are
            // left unset by the change, as OpenFOAM 13 leaves them (the
            // rebuilt solver's stitch sets them again).
            if (pv.empty() || pv.size() != static_cast<std::size_t>(p.size) * static_cast<std::size_t>(n)) continue;
            std::copy(pv.begin(), pv.end(), oldAll.begin() + static_cast<std::ptrdiff_t>(p.start) * n);
        }
        const label nF = nm.nFaces(), nI = nm.nInternalFaces();
        std::vector<double> all(static_cast<std::size_t>(nF) * n, 0.0);
        for (label fi = 0; fi < nF; ++fi) {
            const auto kind = map.faceKind[fi];
            for (int k = 0; k < n; ++k) {
                if (kind == HexRefinementMap::FaceKind::copy) {
                    const bool flip = n == 1 && !map.faceFlip.empty() && map.faceFlip[fi] != 0;
                    all[fi * n + k] = (flip ? -1.0 : 1.0) * oldAll[static_cast<std::size_t>(map.faceMap[fi]) * n + k];
                } else if (kind == HexRefinementMap::FaceKind::merged) {
                    double s = 0;
                    const auto& sf = n == 1 && fi < static_cast<label>(map.faceSourceFlip.size())
                                         ? map.faceSourceFlip[fi]
                                         : std::vector<char>{};
                    for (std::size_t q = 0; q < map.faceSources[fi].size(); ++q)
                        s += (q < sf.size() && sf[q] ? -1.0 : 1.0) *
                             oldAll[static_cast<std::size_t>(map.faceSources[fi][q]) * n + k];
                    all[fi * n + k] = s / static_cast<double>(map.faceSources[fi].size());
                }
            }
        }
        for (label fi = 0; fi < nF; ++fi) {
            if (map.faceKind[fi] != HexRefinementMap::FaceKind::newInternal) continue;
            const auto& src = map.faceSources[fi];
            if (n == 1) {
                // A flux: of the mean flux velocity of the source faces.
                Vec3 u{};
                for (label g : src) {
                    const Vec3& Sg = newGeometry->faceAreas[g];
                    u += (static_cast<scalar>(all[g]) / dot(Sg, Sg)) * Sg;
                }
                u /= static_cast<scalar>(src.size());
                all[fi] = dot(newGeometry->faceAreas[fi], u);
            } else if (foundation) {
                // OpenFOAM 13 maps it plainly: the value of its master face,
                // or of face 0 for an inserted face (no internal master).
                label g = fi < static_cast<label>(map.newFaceMaster.size()) ? map.newFaceMaster[fi] : -1;
                if (g < 0 || g >= nOldI) g = 0;
                for (int k = 0; k < n; ++k) all[fi * n + k] = oldAll[static_cast<std::size_t>(g) * n + k];
            } else {
                for (int k = 0; k < n; ++k) {
                    double s = 0;
                    for (label g : src) s += all[static_cast<std::size_t>(g) * n + k];
                    all[fi * n + k] = s / static_cast<double>(src.size());
                }
            }
        }
        if (!f.internalUniform) f.internal.assign(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(nI) * n);
        for (std::size_t pi = 0; pi < nm.patches.size() && pi < f.patches.size(); ++pi) {
            io::PatchFieldData& pd = f.patches[pi];
            if (!pd.hasValue || pd.valueUniform) continue;
            const Patch& p = nm.patches[pi];
            if (p.size == 0 && om.patches[pi].size == 0) continue;  // stitched: kept for the rebuilt solver
            pd.value.assign(all.begin() + static_cast<std::ptrdiff_t>(p.start) * n,
                            all.begin() + static_cast<std::ptrdiff_t>(p.start + p.size) * n);
        }
        // Other patch entries map like volume fields' (below).
    }
    for (std::size_t pi = 0; pi < nm.patches.size() && pi < f.patches.size(); ++pi) {
        io::PatchFieldData& pd = f.patches[pi];
        const std::size_t oldSize = static_cast<std::size_t>(om.patches[pi].size);
        if (vol && pd.hasValue && !pd.valueUniform) pd.value = meanOf(pd.value, bsrc[pi], n);
        (void)oldSize;
        mapPatchDict(pd.dict, bsrc[pi], oldSize);
    }
}

// OpenFOAM.org's refiner (refineUfs/unrefineUfs): after a change the face
// velocity Uf of the faces it touched is the linear interpolate of the
// mapped U on the new mesh. A refinement touches the parts of split faces,
// the new faces inside refined cells and their master faces; an
// unrefinement the faces that used a removed point next (along an edge) to
// a removed split point.
void foundationRemapUf(io::FieldData* U, io::FieldData* Uf, const MeshChange& ch, const MeshGeometry& g);

// Each face velocity named <U>f or <U>f_0 is remade from <U> or <U>_0 (the
// refiner's Uname: Uf from U, Uf_0 from U_0; Uf_0_0 maps plainly). The
// snapshot is taken before the step stores its old levels, so its Uf_0
// becomes the old-old level of the step: OpenFOAM's refiner, which runs
// before the fields store theirs, remakes it from U_0 too.
// (A compressible solver's rhoUf: the interpolate of the mapped rhoU.)
void foundationRemapUf(std::vector<io::FieldData>& data, const MeshChange& ch, const MeshGeometry& g,
                       const char* volName = "U", const char* faceName = "Uf") {
    const std::string vn = volName, fn = faceName;
    for (const auto& [un, ufn] : {std::pair<std::string, std::string>{vn, fn}, std::pair<std::string, std::string>{vn + "_0", fn + "_0"}}) {
        io::FieldData* U = nullptr;
        io::FieldData* Uf = nullptr;
        for (io::FieldData& f : data) {
            if (f.name == un && f.className == "volVectorField") U = &f;
            if (f.name == ufn && f.className == "surfaceVectorField") Uf = &f;
        }
        if (U && Uf) foundationRemapUf(U, Uf, ch, g);
    }
}

void foundationRemapUf(io::FieldData* U, io::FieldData* Uf, const MeshChange& ch, const MeshGeometry& g) {
    const PolyMesh& om = *ch.oldMesh;
    const PolyMesh& nm = *ch.newMesh;
    const HexRefinementMap& map = *ch.map;
    const label nF = nm.nFaces(), nI = nm.nInternalFaces();
    std::vector<char> touched(static_cast<std::size_t>(nF), 0);
    if (map.splitPoints.empty()) {
        std::vector<label> uses(static_cast<std::size_t>(om.nFaces()), 0);
        for (label fi = 0; fi < nF; ++fi)
            if (map.faceKind[fi] == HexRefinementMap::FaceKind::copy) ++uses[static_cast<std::size_t>(map.faceMap[fi])];
        // The master faces of new faces inside refined cells too
        // (OpenFOAM's reverseFaceMap test sees them added from it).
        std::vector<char> master(static_cast<std::size_t>(om.nFaces()), 0);
        for (label g : map.masterFaces) master[static_cast<std::size_t>(g)] = 1;
        for (label fi = 0; fi < nF; ++fi) {
            if (map.faceKind[fi] == HexRefinementMap::FaceKind::newInternal) {
                touched[fi] = 1;
            } else if (map.faceKind[fi] == HexRefinementMap::FaceKind::copy) {
                const auto g = static_cast<std::size_t>(map.faceMap[fi]);
                if (uses[g] > 1 || master[g]) touched[fi] = 1;
            }
        }
    } else {
        // A face counts through a point next to a split point that the
        // unrefinement removed too (a face middle of a merged face).
        std::vector<char> split(om.points.size(), 0), near(om.points.size(), 0), kept(om.points.size(), 0);
        for (label p : map.splitPoints) split[static_cast<std::size_t>(p)] = 1;
        for (label p : map.pointMap)
            if (p >= 0) kept[static_cast<std::size_t>(p)] = 1;
        for (label f = 0; f < om.nFaces(); ++f) {
            const label* v = om.face(f);
            const label n = om.faceSize(f);
            for (label k = 0; k < n; ++k) {
                const label a = v[k], b = v[(k + 1) % n];
                if (split[a] && !kept[b]) near[b] = 1;
                if (split[b] && !kept[a]) near[a] = 1;
            }
        }
        std::vector<char> oldTouched(static_cast<std::size_t>(om.nFaces()), 0);
        for (label f = 0; f < om.nFaces(); ++f) {
            const label* v = om.face(f);
            for (label k = 0; k < om.faceSize(f); ++k)
                if (near[v[k]]) oldTouched[f] = 1;
        }
        for (label fi = 0; fi < nF; ++fi) {
            if (map.faceKind[fi] == HexRefinementMap::FaceKind::copy) {
                touched[fi] = oldTouched[static_cast<std::size_t>(map.faceMap[fi])];
            } else if (map.faceKind[fi] == HexRefinementMap::FaceKind::merged) {
                for (label o : map.faceSources[fi]) touched[fi] = touched[fi] || oldTouched[static_cast<std::size_t>(o)];
            }
        }
    }
    const std::vector<double> u = U->internalValues(static_cast<std::size_t>(nm.nCells));
    std::vector<double> ufi = Uf->internalValues(static_cast<std::size_t>(nI));
    for (label fi = 0; fi < nI; ++fi) {
        if (!touched[fi]) continue;
        const label o = nm.owner[fi], n = nm.neighbour[fi];
        const Vec3& Sf = g.faceAreas[fi];
        const Vec3& Cf = g.faceCentres[fi];
        const scalar dOwn = std::abs(dot(Sf, Cf - g.cellCentres[o]));
        const scalar dNei = std::abs(dot(Sf, g.cellCentres[n] - Cf));
        const scalar w = dNei / (dOwn + dNei);
        for (int k = 0; k < 3; ++k)
            ufi[static_cast<std::size_t>(fi) * 3 + k] =
                w * u[static_cast<std::size_t>(o) * 3 + k] + (1 - w) * u[static_cast<std::size_t>(n) * 3 + k];
    }
    Uf->internalUniform = false;
    Uf->internal = std::move(ufi);
    // A decomposed run: on processor faces the interpolate takes the cell
    // across (its value and its distance to the face, from the processor
    // holding it; both sides list the faces in the same order). A face is
    // touched where either side finds it so (as the serial run: the split
    // point of a merged cell is on its own processor only).
    std::vector<std::vector<double>> across(nm.patches.size());
    if (parallel::nRanks() > 1) {
        parallel::Exchange ex;
        std::vector<std::vector<double>> out(nm.patches.size());
        for (std::size_t pi = 0; pi < nm.patches.size(); ++pi) {
            const Patch& p = nm.patches[pi];
            if (p.type != "processor" || p.size == 0) continue;
            const auto to = p.name.rfind("to");
            const int nbr = std::stoi(p.name.substr(to + 2));
            out[pi].resize(static_cast<std::size_t>(p.size) * 5);
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i, o = nm.owner[f];
                const Vec3& Sf = g.faceAreas[f];
                const scalar d = std::abs(dot(Sf, g.faceCentres[f] - g.cellCentres[o])) / mag(Sf);
                for (int k = 0; k < 3; ++k)
                    out[pi][static_cast<std::size_t>(i) * 5 + k] = u[static_cast<std::size_t>(o) * 3 + k];
                out[pi][static_cast<std::size_t>(i) * 5 + 3] = d;
                out[pi][static_cast<std::size_t>(i) * 5 + 4] = touched[static_cast<std::size_t>(f)] ? 1.0 : 0.0;
            }
            across[pi].resize(out[pi].size());
            ex.receive(nbr, 7101, across[pi].data(), across[pi].size() * sizeof(double));
            ex.send(nbr, 7101, out[pi].data(), out[pi].size() * sizeof(double));
        }
        ex.waitAll();
        for (std::size_t pi = 0; pi < nm.patches.size(); ++pi)
            for (std::size_t i = 0; 5 * i < across[pi].size(); ++i)
                if (across[pi][5 * i + 4] != 0.0) touched[static_cast<std::size_t>(nm.patches[pi].start) + i] = 1;
    }
    // Cyclic pairs whose faces need no rotation (the refiner's
    // interpolate(U) on them takes the cell across the pair).
    std::vector<label> nbrOf(nm.patches.size(), -1);
    for (std::size_t pi = 0; pi < nm.patches.size(); ++pi) {
        const Patch& p = nm.patches[pi];
        if (p.type != "cyclic" || p.coupling.neighbourPatch.empty() || p.coupling.transform == "rotational") continue;
        for (std::size_t qi = 0; qi < nm.patches.size(); ++qi)
            if (nm.patches[qi].name == p.coupling.neighbourPatch && nm.patches[qi].size == p.size)
                nbrOf[pi] = static_cast<label>(qi);
    }
    for (std::size_t pi = 0; pi < nm.patches.size() && pi < Uf->patches.size() && pi < U->patches.size(); ++pi) {
        const Patch& p = nm.patches[pi];
        io::PatchFieldData& pd = Uf->patches[pi];
        if (!pd.hasValue) continue;
        std::vector<double> pv = Uf->patchValues(pi, static_cast<std::size_t>(p.size));
        const std::vector<double> up = U->patchValues(pi, static_cast<std::size_t>(p.size));
        // (A coupled patch's own U values are not needed: the cells
        // either side give its face values.)
        if (pv.empty() || (up.empty() && nbrOf[pi] < 0 && across[pi].empty())) continue;
        bool any = false;
        for (label i = 0; i < p.size; ++i) {
            if (!touched[static_cast<std::size_t>(p.start + i)]) continue;
            if (nbrOf[pi] >= 0) {
                // A cyclic face (no rotation): interpolate weighs the cell
                // across by its distance to the neighbour patch's face.
                const Patch& q = nm.patches[static_cast<std::size_t>(nbrOf[pi])];
                const label f = p.start + i, o = nm.owner[f];
                const label fq = q.start + i, n = nm.owner[fq];
                const scalar dOwn = std::abs(dot(g.faceAreas[f], g.faceCentres[f] - g.cellCentres[o])) / mag(g.faceAreas[f]);
                const scalar dNei = std::abs(dot(g.faceAreas[fq], g.faceCentres[fq] - g.cellCentres[n])) / mag(g.faceAreas[fq]);
                const scalar w = dNei / (dOwn + dNei);
                for (int k = 0; k < 3; ++k)
                    pv[static_cast<std::size_t>(i) * 3 + k] =
                        w * u[static_cast<std::size_t>(o) * 3 + k] + (1 - w) * u[static_cast<std::size_t>(n) * 3 + k];
            } else if (!across[pi].empty()) {
                const label f = p.start + i, o = nm.owner[f];
                const Vec3& Sf = g.faceAreas[f];
                const scalar dOwn = std::abs(dot(Sf, g.faceCentres[f] - g.cellCentres[o])) / mag(Sf);
                const double dNei = across[pi][static_cast<std::size_t>(i) * 5 + 3];
                const double w = dNei / (dOwn + dNei);
                for (int k = 0; k < 3; ++k)
                    pv[static_cast<std::size_t>(i) * 3 + k] = w * u[static_cast<std::size_t>(o) * 3 + k] +
                                                              (1 - w) * across[pi][static_cast<std::size_t>(i) * 5 + k];
            } else {
                for (int k = 0; k < 3; ++k)
                    pv[static_cast<std::size_t>(i) * 3 + k] = up[static_cast<std::size_t>(i) * 3 + k];
            }
            any = true;
        }
        if (!any) continue;
        pd.valueUniform = false;
        pd.value = std::move(pv);
    }
}

// A change's map after its new faces are renumbered (oldOfNew: the face
// each new face was before).
void permuteMapFaces(HexRefinementMap& map, const std::vector<label>& oldOfNew) {
    std::vector<label> newOfOld(oldOfNew.size(), -1);
    for (std::size_t f = 0; f < oldOfNew.size(); ++f) newOfOld[static_cast<std::size_t>(oldOfNew[f])] = static_cast<label>(f);
    const auto permute = [&](auto& v) {
        if (v.size() != oldOfNew.size()) return;
        auto old = v;
        for (std::size_t f = 0; f < oldOfNew.size(); ++f) v[f] = old[static_cast<std::size_t>(oldOfNew[f])];
    };
    permute(map.faceKind);
    permute(map.faceMap);
    permute(map.faceFlip);
    permute(map.faceSources);
    permute(map.faceSourceFlip);
    permute(map.newFaceMaster);
    // New internal faces name new faces as their sources.
    for (std::size_t f = 0; f < map.faceKind.size(); ++f)
        if (map.faceKind[f] == HexRefinementMap::FaceKind::newInternal)
            for (label& q : map.faceSources[f]) q = newOfOld[static_cast<std::size_t>(q)];
}

// OpenFOAM 13/14: polyTopoChange orders each cyclic pair by a walk over
// its faces (coupledPolyPatch::order) after every refinement and
// unrefinement.
void orderFoundationCyclics(HexRefinement& hex, HexRefinementMap& map, const io::MeshExtras& extras) {
    PolyMesh nm = hex.mesh();
    const std::vector<label> oldOfNew = utilities::orderCyclics13(nm, extras);
    if (oldOfNew.empty()) return;
    bool moved = false;
    for (std::size_t f = 0; f < oldOfNew.size() && !moved; ++f) moved = oldOfNew[f] != static_cast<label>(f);
    hex.adoptFaceOrder(nm, oldOfNew);  // (rotated faces too)
    if (moved) permuteMapFaces(map, oldOfNew);
}

// A decomposed run whose processors each refine their own mesh: the
// exchanges across the processor patches (snappyHexMesh -parallel's, on the
// engine's current mesh; the patches keep their names and neighbours).
// computePolyGeometry of a processor mesh as the serial mesh has it, where
// a processor face is an internal face (serial labels: SerialLabels::cell):
// the processor face's centre and area as the side of its serial owner (the
// lower-labelled cell) computes them, and the cells next to processor faces
// summed in the serial mesh's face order (owned faces by neighbour label,
// boundary faces last, then the faces seen as neighbour by owner label).
// Every processor must call it.
MeshGeometry serialPolyGeometry(const PolyMesh& m, const std::vector<label>& serial) {
    namespace sp = utilities::snappy_par;
    MeshGeometry g = computePolyGeometry(m);
    const label nIF = m.nInternalFaces(), nF = m.nFaces();
    const std::size_t nB = static_cast<std::size_t>(nF - nIF);
    std::vector<label> across(nB);
    std::vector<Vec3> cf(nB), sf(nB);
    for (std::size_t i = 0; i < nB; ++i) {
        const label f = nIF + static_cast<label>(i);
        across[i] = serial[static_cast<std::size_t>(m.owner[f])];
        cf[i] = g.faceCentres[f];
        sf[i] = g.faceAreas[f];
    }
    sp::swapBoundaryFaceList(m, across);
    sp::swapBoundaryFaceList(m, cf);
    sp::swapBoundaryFaceList(m, sf);
    std::vector<char> isProc(nB, 0);
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        if (sp::patchNeighbour(m, p) < 0) continue;
        for (label i = 0; i < m.patches[p].size; ++i)
            isProc[static_cast<std::size_t>(m.patches[p].start + i - nIF)] = 1;
    }
    // Per processor face: whether this side holds its serial neighbour.
    std::vector<char> nbrSide(nB, 0), touched(static_cast<std::size_t>(m.nCells), 0);
    for (std::size_t i = 0; i < nB; ++i) {
        if (!isProc[i]) continue;
        const label f = nIF + static_cast<label>(i);
        touched[static_cast<std::size_t>(m.owner[f])] = 1;
        if (across[i] < serial[static_cast<std::size_t>(m.owner[f])]) {
            nbrSide[i] = 1;
            g.faceCentres[f] = cf[i];
            g.faceAreas[f] = -sf[i];
        }
    }
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < nF; ++f)
        if (touched[static_cast<std::size_t>(m.owner[f])]) cellFaces[static_cast<std::size_t>(m.owner[f])].push_back(f);
    for (label f = 0; f < nIF; ++f)
        if (touched[static_cast<std::size_t>(m.neighbour[f])])
            cellFaces[static_cast<std::size_t>(m.neighbour[f])].push_back(f);
    for (label c = 0; c < m.nCells; ++c) {
        if (!touched[static_cast<std::size_t>(c)]) continue;
        const label sc = serial[static_cast<std::size_t>(c)];
        // (serial owner side, key, face): the serial mesh's order
        struct Entry {
            bool asNeighbour;
            long long k1, k2;
            label f;
        };
        std::vector<Entry> e;
        for (label f : cellFaces[static_cast<std::size_t>(c)]) {
            if (f < nIF) {
                const bool own = m.owner[f] == c;
                const label o = serial[static_cast<std::size_t>(m.owner[f])],
                            n = serial[static_cast<std::size_t>(m.neighbour[f])];
                e.push_back({!own, own ? 0 : o, own ? n : 0, f});
            } else {
                const std::size_t i = static_cast<std::size_t>(f - nIF);
                if (!isProc[i])
                    e.push_back({false, 1, f, f});
                else if (nbrSide[i])
                    e.push_back({true, across[i], 0, f});
                else
                    e.push_back({false, 0, across[i], f});
            }
            (void)sc;
        }
        std::sort(e.begin(), e.end(), [](const Entry& a, const Entry& b) {
            return std::tie(a.asNeighbour, a.k1, a.k2, a.f) < std::tie(b.asNeighbour, b.k1, b.k2, b.f);
        });
        Vec3 sum{};
        for (const Entry& x : e) sum += g.faceCentres[x.f];
        const Vec3 cEst = sum / scalar(std::max<std::size_t>(e.size(), 1));
        Vec3 cc{};
        scalar v = 0;
        for (const Entry& x : e) {
            const Vec3& Cf = g.faceCentres[x.f];
            // The face's serial area (outward from the serial owner).
            const bool nbrHere = x.asNeighbour;
            const Vec3 S = (x.f >= nIF && nbrSide[static_cast<std::size_t>(x.f - nIF)])
                               ? sf[static_cast<std::size_t>(x.f - nIF)]
                               : g.faceAreas[x.f];
            const scalar pyr = nbrHere ? dot(S, cEst - Cf) : dot(S, Cf - cEst);
            const Vec3 pc = scalar(0.75) * Cf + scalar(0.25) * cEst;
            cc += pyr * pc;
            v += pyr;
        }
        g.cellCentres[static_cast<std::size_t>(c)] = std::abs(v) > geom::vSmall ? cc / v : cEst;
        g.cellVolumes[static_cast<std::size_t>(c)] = v * (scalar(1) / scalar(3));
    }
    return g;
}

// A decomposed refiner run with non-conformal couples: the serial labels of
// the faces of this processor's changed mesh `m` (map: from the mesh
// before), as the serial run's engine numbers them (HexRefinement::
// buildMesh): internal faces, processor faces among them, by their serial
// owner and then neighbour cell; a patch's faces in the order of their
// rank, where an old face keeps its label, a split face's part at its first
// corner takes the face's label, the other parts follow all old faces (by
// face, then corner in the face's point order) and a merged face takes the
// lowest label of its parts. Also the processor faces' sides, the points'
// identities and the serial patches' sizes. Collective.
void updateSerialFaces(const HexRefinement& hex, const HexRefinementMap& map, SerialLabels& s) {
    namespace sp = utilities::snappy_par;
    const PolyMesh& m = hex.mesh();
    const label nIF = m.nInternalFaces(), nF = m.nFaces();
    const auto sc = [&](label c) { return s.cell[static_cast<std::size_t>(c)]; };
    std::vector<char> isProc(m.patches.size(), 0);
    for (std::size_t p = 0; p < m.patches.size(); ++p) isProc[p] = sp::patchNeighbour(m, p) >= 0;
    std::vector<label> across(static_cast<std::size_t>(nF - nIF), -1);
    for (label f = nIF; f < nF; ++f) across[static_cast<std::size_t>(f - nIF)] = sc(m.owner[f]);
    sp::swapBoundaryFaceList(m, across);
    std::vector<label> face(static_cast<std::size_t>(nF), -1);
    std::vector<char> flip(static_cast<std::size_t>(nF), 0);
    // Internal faces: per serial owner cell its faces, counted over all
    // processors (one count per serial cell), then by neighbour.
    {
        const std::size_t nSerial = static_cast<std::size_t>(s.nCells);
        std::vector<scalar> count(nSerial, 0);  // (small counts: exact in single precision)
        std::vector<std::array<label, 3>> owned;  // (owner, neighbour, face)
        bool turned = false;
        for (label f = 0; f < nIF; ++f) {
            const label a = sc(m.owner[f]), b = sc(m.neighbour[f]);
            turned = turned || a > b;
            owned.push_back({std::min(a, b), std::max(a, b), f});
        }
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (!isProc[p]) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label a = sc(m.owner[f]), b = across[static_cast<std::size_t>(f - nIF)];
                flip[static_cast<std::size_t>(f)] = a > b ? 1 : 0;
                if (a < b) owned.push_back({a, b, f});
            }
        }
        if (parallel::any(turned))
            throw std::logic_error("refiner in a decomposed run: an internal face against the serial cell order");
        for (const auto& o : owned) count[static_cast<std::size_t>(o[0])] += 1;
        for (std::size_t k = 0; k < nSerial; k += std::size_t(1) << 26) {
            const int n = static_cast<int>(std::min<std::size_t>(nSerial - k, std::size_t(1) << 26));
            parallel::sum(count.data() + k, n);
        }
        std::sort(owned.begin(), owned.end());
        bool twice = false;
        for (std::size_t i = 1; i < owned.size(); ++i)
            twice = twice || (owned[i][0] == owned[i - 1][0] && owned[i][1] == owned[i - 1][1]);
        if (parallel::any(twice))
            io::notices().approximated(
                "constant/dynamicMeshDict", "refiner",
                "refiner in a decomposed run with non-conformal couples: two faces between the same two cells; "
                "their order (and the stitch's round-off) may differ from the serial run's");
        // (prefix sums of the counts, walked in owner order)
        double before = 0;
        std::size_t at = 0;
        label prevOwner = -1, k = 0;
        for (const auto& o : owned) {
            for (; at < static_cast<std::size_t>(o[0]); ++at) before += count[at];
            if (o[0] != prevOwner) k = 0;
            prevOwner = o[0];
            face[static_cast<std::size_t>(o[2])] = static_cast<label>(before) + k++;
        }
    }
    // The other side's label of the processor faces this side does not own.
    {
        std::vector<label> b(face.begin() + nIF, face.end());
        sp::swapBoundaryFaceList(m, b);
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (!isProc[p]) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f)
                if (flip[static_cast<std::size_t>(f)])
                    face[static_cast<std::size_t>(f)] = b[static_cast<std::size_t>(f - nIF)];
        }
    }
    long long nProcFaces = 0;
    for (std::size_t p = 0; p < m.patches.size(); ++p)
        if (isProc[p]) nProcFaces += m.patches[p].size;
    // (each processor face on both sides)
    const label nInternal =
        static_cast<label>(parallel::sum(static_cast<long long>(nIF)) + parallel::sum(nProcFaces) / 2);
    // The patches (the serial ones, in order; every processor calls the
    // gather for each): (group, label, corner) ranks.
    const std::vector<label>& level = hex.pointLevel();
    label start = nInternal;
    for (Patch& gp : s.patches) {
        const Patch* lp = nullptr;
        for (std::size_t p = 0; p < m.patches.size(); ++p)
            if (!isProc[p] && m.patches[p].name == gp.name) lp = &m.patches[p];
        const label pStart = lp ? lp->start : 0, pSize = lp ? lp->size : 0;
        // Parts per old face (a split face's).
        std::unordered_map<label, int> parts;
        for (label f = pStart; f < pStart + pSize; ++f)
            if (map.faceKind[static_cast<std::size_t>(f)] == HexRefinementMap::FaceKind::copy)
                ++parts[map.faceMap[static_cast<std::size_t>(f)]];
        std::vector<std::array<long long, 3>> mine(static_cast<std::size_t>(pSize));
        for (label f = pStart; f < pStart + pSize; ++f) {
            const auto fi = static_cast<std::size_t>(f);
            std::array<long long, 3>& key = mine[static_cast<std::size_t>(f - pStart)];
            if (map.faceKind[fi] == HexRefinementMap::FaceKind::merged) {
                long long lo = std::numeric_limits<long long>::max();
                for (label q : map.faceSources[fi]) lo = std::min<long long>(lo, s.face[static_cast<std::size_t>(q)]);
                key = {0, lo, 0};
                continue;
            }
            const label parent = map.faceMap[fi];
            const long long pl = s.face[static_cast<std::size_t>(parent)];
            if (parts[parent] <= 1) {
                key = {0, pl, 0};
                continue;
            }
            // A part of a split face: its corner (its old point of the lowest
            // level) and the corner's place in the face's points.
            label corner = -1, best = std::numeric_limits<label>::max();
            for (label k = 0; k < m.faceSize(f); ++k) {
                const label v = m.face(f)[k];
                const label o = map.pointMap[static_cast<std::size_t>(v)];
                if (o >= 0 && level[static_cast<std::size_t>(v)] < best) {
                    best = level[static_cast<std::size_t>(v)];
                    corner = o;
                }
            }
            const std::vector<label>& pv = s.oldBoundary.at(static_cast<std::size_t>(parent));
            const auto it = std::find(pv.begin(), pv.end(), corner);
            if (it == pv.end()) throw std::logic_error("refiner: a split boundary face's part without its corner");
            key = {1, pl, static_cast<long long>(it - pv.begin())};
        }
        {
            // The part at the first corner keeps the face's label.
            std::unordered_map<long long, long long> first;
            for (const auto& k : mine)
                if (k[0] == 1) {
                    auto [it, added] = first.emplace(k[1], k[2]);
                    if (!added) it->second = std::min(it->second, k[2]);
                }
            for (auto& k : mine)
                if (k[0] == 1 && first.at(k[1]) == k[2]) k = {0, k[1], 0};
        }
        std::vector<long long> keys;
        for (const auto& k : mine) keys.insert(keys.end(), k.begin(), k.end());
        const std::vector<long long> all = parallel::allGathervOf(keys);
        std::vector<std::array<long long, 3>> sorted(all.size() / 3);
        for (std::size_t i = 0; i < sorted.size(); ++i) sorted[i] = {all[3 * i], all[3 * i + 1], all[3 * i + 2]};
        std::sort(sorted.begin(), sorted.end());
        // (VELA_REFINER_COUPLE_ORDER=reversed, a gate's control: each patch
        // in the reverse order)
        const char* ctl = std::getenv("VELA_REFINER_COUPLE_ORDER");
        const bool reversed = ctl && std::string(ctl) == "reversed";
        for (label f = pStart; f < pStart + pSize; ++f) {
            const auto at = static_cast<label>(
                std::lower_bound(sorted.begin(), sorted.end(), mine[static_cast<std::size_t>(f - pStart)]) -
                sorted.begin());
            face[static_cast<std::size_t>(f)] = start + (reversed ? static_cast<label>(sorted.size()) - 1 - at : at);
        }
        gp.start = start;
        gp.size = static_cast<label>(sorted.size());
        start += gp.size;
    }
    s.oldBoundary.clear();
    // Points: old ones keep theirs, new ones take free numbers, the highest
    // where processors share them.
    std::vector<label> point(m.points.size(), -1);
    {
        std::vector<label> added;
        for (std::size_t v = 0; v < point.size(); ++v) {
            const label o = map.pointMap[v];
            if (o >= 0)
                point[v] = s.point[static_cast<std::size_t>(o)];
            else
                added.push_back(static_cast<label>(v));
        }
        const std::vector<long long> counts = parallel::allGather(static_cast<long long>(added.size()));
        long long base = s.nextPoint, total = 0;
        for (int r = 0; r < static_cast<int>(counts.size()); ++r) {
            if (r < parallel::myRank()) base += counts[static_cast<std::size_t>(r)];
            total += counts[static_cast<std::size_t>(r)];
        }
        if (s.nextPoint + total > std::numeric_limits<label>::max())
            throw std::runtime_error("refiner in a decomposed run: too many points for the couples' numbering");
        for (std::size_t i = 0; i < added.size(); ++i)
            point[static_cast<std::size_t>(added[i])] = static_cast<label>(base + static_cast<long long>(i));
        s.nextPoint = static_cast<label>(s.nextPoint + total);
        sp::syncPointMax(m, point);
    }
    s.face = std::move(face);
    s.flip = std::move(flip);
    s.point = std::move(point);
}

// serialStart (an OpenFOAM 13/14 case): per processor cell its label in
// the undecomposed mesh. The processors then keep those labels through
// each refinement and unrefinement (as the serial run numbers its cells,
// from the cells every processor refines or removes) and refine their
// meshes in the serial mesh's face order (HexRefinement::setSerialOrder).
RefinementParallel processorRefinement(const DynamicRefinement& engine, const PolyMesh& start,
                                       const io::MeshExtras& extras, std::shared_ptr<SerialLabels> serial = {}) {
    namespace sp = utilities::snappy_par;
    sp::State& st = sp::state();
    st.on = true;
    st.rank = parallel::myRank();
    st.nProcs = parallel::nRanks();
    st.neighbour.clear();
    for (const parallel::ProcessorPatch& p : parallel::processorPatches(start, extras))
        st.neighbour[start.patches[static_cast<std::size_t>(p.patchi)].name] = p.neighbProcNo;
    const DynamicRefinement* e = &engine;
    RefinementParallel par;
    par.sum = [](long long v) { return parallel::sum(v); };
    par.swapBoundary = [e](std::vector<label>& b) { sp::swapBoundaryFaceList(e->hex().mesh(), b); };
    par.processorFace = [e](label f) {
        const PolyMesh& m = e->hex().mesh();
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            const Patch& pt = m.patches[p];
            if (f >= pt.start && f < pt.start + pt.size) return sp::patchNeighbour(m, p) >= 0;
        }
        return false;
    };
    par.beforeRefine = [serial](HexRefinement& hex, const std::vector<char>& refine, std::vector<Vec3>& faceCentres) {
        const PolyMesh& m = hex.mesh();
        if (serial && !serial->cell.empty()) {
            std::vector<label> across(static_cast<std::size_t>(m.nFaces() - m.nInternalFaces()));
            for (std::size_t i = 0; i < across.size(); ++i)
                across[i] = serial->cell[static_cast<std::size_t>(m.owner[m.nInternalFaces() + static_cast<label>(i)])];
            sp::swapBoundaryFaceList(m, across);
            for (std::size_t p = 0; p < m.patches.size(); ++p) {
                if (sp::patchNeighbour(m, p) >= 0) continue;
                const Patch& pt = m.patches[p];
                for (label i = 0; i < pt.size; ++i)
                    across[static_cast<std::size_t>(pt.start + i - m.nInternalFaces())] = -1;
            }
            hex.setSerialOrder(serial->cell, std::move(across));
            if (serial->ncc) {
                // (the boundary faces' points: a split face's parts are
                // numbered by its corners)
                serial->oldBoundary.assign(static_cast<std::size_t>(m.nFaces()), {});
                for (std::size_t p = 0; p < m.patches.size(); ++p) {
                    if (sp::patchNeighbour(m, p) >= 0) continue;
                    const Patch& pt = m.patches[p];
                    for (label f = pt.start; f < pt.start + pt.size; ++f)
                        serial->oldBoundary[static_cast<std::size_t>(f)].assign(m.face(f), m.face(f) + m.faceSize(f));
                }
            }
        }
        std::vector<char> isProc(m.patches.size(), 0);
        for (std::size_t p = 0; p < m.patches.size(); ++p) isProc[p] = sp::patchNeighbour(m, p) >= 0;
        hex.setExternalPatches(std::move(isProc));
        sp::ProcSplits ps = sp::procSplits(m, hex.cellLevel(), hex.pointLevel(), refine, faceCentres);
        hex.setExternalSplits(std::move(ps.faces), std::move(ps.edges));
    };
    par.afterRefine = [serial](HexRefinement& hex, HexRefinementMap& map) {
        // (A restart's replay runs with no labels: the written mesh's
        // numbering is taken over afterwards.)
        if (serial && !serial->cell.empty()) {
            // The serial labels of the new cells. A refinement appends the
            // children after the old cells, 7 per refined cell in the
            // order of the refined cells; an unrefinement removes cells and
            // closes the gaps (polyTopoChange without cell ordering).
            const std::vector<label> old = serial->cell;
            const std::size_t nc = map.cellMap.size();
            std::vector<label> now(nc, -1);
            bool refined = false;
            for (std::size_t c = 0; c < nc && !refined; ++c) refined = c < map.addedCell.size() && map.addedCell[c];
            if (parallel::any(refined)) {
                std::vector<label> parents;
                for (std::size_t c = 0; c < nc; ++c)
                    if (c < map.addedCell.size() && map.addedCell[c])
                        parents.push_back(old[static_cast<std::size_t>(map.cellMap[c])]);
                parents.erase(std::unique(parents.begin(), parents.end()), parents.end());
                std::sort(parents.begin(), parents.end());
                std::vector<label> all = parallel::allGathervOf(parents);
                std::sort(all.begin(), all.end());
                std::unordered_map<label, label> next;  // parent -> its next child label
                for (std::size_t c = 0; c < nc; ++c) {
                    const label o = old[static_cast<std::size_t>(map.cellMap[c])];
                    if (c < map.addedCell.size() && map.addedCell[c]) {
                        auto it = next.find(o);
                        if (it == next.end()) {
                            const auto r = std::lower_bound(all.begin(), all.end(), o) - all.begin();
                            it = next.emplace(o, static_cast<label>(serial->nCells + 7 * r)).first;
                        }
                        now[c] = it->second++;
                    } else {
                        now[c] = o;
                    }
                }
                serial->nCells += 7 * static_cast<long long>(all.size());
            } else {
                // (reverseCellMap: per old cell the cell it stays, -1 removed)
                std::vector<label> removed;
                for (std::size_t c = 0; c < old.size(); ++c)
                    if (map.reverseCellMap[c] < 0) removed.push_back(old[c]);
                std::vector<label> all = parallel::allGathervOf(removed);
                std::sort(all.begin(), all.end());
                for (std::size_t c = 0; c < old.size(); ++c) {
                    const label n = map.reverseCellMap[c];
                    if (n < 0) continue;
                    now[static_cast<std::size_t>(n)] =
                        old[c] - static_cast<label>(std::lower_bound(all.begin(), all.end(), old[c]) - all.begin());
                }
                serial->nCells -= static_cast<long long>(all.size());
            }
            serial->cell = std::move(now);
        }
        // processorPolyPatch::order: the neighbour side follows the owner's.
        PolyMesh nm = hex.mesh();
        std::vector<label> oldOfNew = sp::orderProcessorFaces(nm);
        if (serial && !serial->cell.empty()) {
            // The serial run's split meshes list a processor patch's faces in
            // the serial mesh's face order: by the lower, then the higher
            // serial label of their two cells (both sides alike).
            const label nIF = nm.nInternalFaces();
            std::vector<label> across(static_cast<std::size_t>(nm.nFaces() - nIF));
            for (std::size_t i = 0; i < across.size(); ++i)
                across[i] = serial->cell[static_cast<std::size_t>(nm.owner[nIF + static_cast<label>(i)])];
            sp::swapBoundaryFaceList(nm, across);
            PolyMesh sorted = nm;
            std::vector<label> perm(oldOfNew.size());
            for (std::size_t f = 0; f < perm.size(); ++f) perm[f] = static_cast<label>(f);
            for (std::size_t p = 0; p < nm.patches.size(); ++p) {
                if (sp::patchNeighbour(nm, p) < 0) continue;
                const Patch& pt = nm.patches[p];
                std::vector<std::pair<std::pair<label, label>, label>> key;
                for (label f = pt.start; f < pt.start + pt.size; ++f) {
                    const label a = serial->cell[static_cast<std::size_t>(nm.owner[f])];
                    const label b = across[static_cast<std::size_t>(f - nIF)];
                    key.push_back({{std::min(a, b), std::max(a, b)}, f});
                }
                std::sort(key.begin(), key.end());
                label at = sorted.faceOffsets[static_cast<std::size_t>(pt.start)];
                for (label i = 0; i < pt.size; ++i) {
                    const label from = key[static_cast<std::size_t>(i)].second, to = pt.start + i;
                    perm[static_cast<std::size_t>(to)] = from;
                    sorted.owner[static_cast<std::size_t>(to)] = nm.owner[static_cast<std::size_t>(from)];
                    sorted.faceOffsets[static_cast<std::size_t>(to)] = at;
                    for (label k = 0; k < nm.faceSize(from); ++k)
                        sorted.faceVertices[static_cast<std::size_t>(at++)] = nm.face(from)[k];
                }
            }
            std::vector<label> composed(oldOfNew.size());
            for (std::size_t f = 0; f < composed.size(); ++f) composed[f] = oldOfNew[static_cast<std::size_t>(perm[f])];
            oldOfNew = std::move(composed);
            nm = std::move(sorted);
        }
        bool moved = false;
        for (std::size_t f = 0; f < oldOfNew.size() && !moved; ++f) moved = oldOfNew[f] != static_cast<label>(f);
        // (rotated faces too)
        hex.adoptFaceOrder(nm, oldOfNew);
        if (moved) permuteMapFaces(map, oldOfNew);
        if (serial && serial->ncc && !serial->cell.empty()) updateSerialFaces(hex, map, *serial);
    };
    par.beforeUnrefine = [](HexRefinement& hex, std::vector<label>& pointKept) {
        // removeFaces syncs across the processors: a processor-boundary point
        // stays while a cell on any side keeps it as a corner (a face or an
        // edge of the boundary stays split on both sides).
        const PolyMesh& m = hex.mesh();
        sp::syncPointMax(m, pointKept);
        std::vector<label> keep;
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            if (sp::patchNeighbour(m, p) < 0) continue;
            const Patch& pt = m.patches[p];
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label* v = m.face(f);
                for (label i = 0; i < m.faceSize(f); ++i)
                    if (pointKept[static_cast<std::size_t>(v[i])]) keep.push_back(v[i]);
            }
        }
        hex.setExternalKeep(std::move(keep));
    };
    return par;
}

// A topology change of the engine's (undecomposed) mesh seen from one
// processor: the processor's cells, faces and points before (o*) and after
// (n*) as engine labels.
HexRefinementMap localMap(const HexRefinementMap& g, const std::vector<label>& oCell, const std::vector<label>& oFace,
                          std::size_t nOldCells, std::size_t nOldFaces, const std::vector<label>& nCell,
                          const std::vector<label>& nFace, std::size_t nNewFaces, const std::vector<label>& oPoint,
                          std::size_t nOldPoints, const std::vector<label>& nPoint, const std::vector<char>& oFlip,
                          const std::vector<char>& nFlip) {
    std::vector<label> rc(nOldCells, -1), rf(nOldFaces, -1), rnf(nNewFaces, -1);
    for (std::size_t i = 0; i < oCell.size(); ++i) rc[static_cast<std::size_t>(oCell[i])] = static_cast<label>(i);
    for (std::size_t i = 0; i < oFace.size(); ++i) rf[static_cast<std::size_t>(oFace[i])] = static_cast<label>(i);
    for (std::size_t i = 0; i < nFace.size(); ++i) rnf[static_cast<std::size_t>(nFace[i])] = static_cast<label>(i);
    auto get = [](const std::vector<label>& r, label i) {
        const label v = r[static_cast<std::size_t>(i)];
        if (v < 0) throw std::runtime_error("adaptive refinement: a mapped cell or face is on another processor");
        return v;
    };
    HexRefinementMap m;
    const std::size_t nc = nCell.size(), nf = nFace.size();
    m.cellMap.resize(nc);
    m.cellSources.resize(nc);
    m.addedCell.assign(nc, 0);
    for (std::size_t c = 0; c < nc; ++c) {
        const std::size_t gc = static_cast<std::size_t>(nCell[c]);
        m.cellMap[c] = g.cellMap[gc] >= 0 ? get(rc, g.cellMap[gc]) : -1;
        for (label o : g.cellSources[gc]) m.cellSources[c].push_back(get(rc, o));
        if (gc < g.addedCell.size()) m.addedCell[c] = g.addedCell[gc];
    }
    m.faceKind.resize(nf);
    m.faceMap.assign(nf, -1);
    m.faceSources.resize(nf);
    for (std::size_t f = 0; f < nf; ++f) {
        const std::size_t gf = static_cast<std::size_t>(nFace[f]);
        m.faceKind[f] = g.faceKind[gf];
        // A flux changes sign where this processor orients the face (old or
        // new) against the undecomposed mesh.
        const char nf1 = f < nFlip.size() ? nFlip[f] : 0;
        switch (g.faceKind[gf]) {
            case HexRefinementMap::FaceKind::copy: {
                m.faceMap[f] = get(rf, g.faceMap[gf]);
                const char of1 = static_cast<std::size_t>(m.faceMap[f]) < oFlip.size() ? oFlip[m.faceMap[f]] : 0;
                const char gfl = gf < g.faceFlip.size() ? g.faceFlip[gf] : 0;
                if ((of1 ^ nf1 ^ gfl) != 0) {
                    m.faceFlip.resize(nf, 0);
                    m.faceFlip[f] = 1;
                }
                break;
            }
            case HexRefinementMap::FaceKind::merged: {
                std::vector<char> sf;
                bool anyFlip = false;
                for (label o : g.faceSources[gf]) {
                    const label l = get(rf, o);
                    m.faceSources[f].push_back(l);
                    const char of1 = static_cast<std::size_t>(l) < oFlip.size() ? oFlip[l] : 0;
                    sf.push_back(static_cast<char>(of1 ^ nf1));
                    anyFlip = anyFlip || (of1 ^ nf1);
                }
                if (anyFlip) {
                    m.faceSourceFlip.resize(nf);
                    m.faceSourceFlip[f] = std::move(sf);
                }
                break;
            }
            case HexRefinementMap::FaceKind::newInternal:
                for (label o : g.faceSources[gf]) m.faceSources[f].push_back(get(rnf, o));
                if (gf < g.newFaceMaster.size() && g.newFaceMaster[gf] >= 0) {
                    // A master on this processor's boundary is none here.
                    m.newFaceMaster.resize(nf, -1);
                    m.newFaceMaster[f] = rf[static_cast<std::size_t>(g.newFaceMaster[gf])];
                }
                break;
        }
    }
    // The point maps, and the old faces and points the change names (those
    // of this processor).
    std::vector<label> rp(nOldPoints, -1);
    for (std::size_t i = 0; i < oPoint.size(); ++i) rp[static_cast<std::size_t>(oPoint[i])] = static_cast<label>(i);
    const auto local = [](const std::vector<label>& r, label i) {
        return i < 0 ? label(-1) : r[static_cast<std::size_t>(i)];
    };
    m.pointMap.assign(nPoint.size(), -1);
    if (!g.pointMaster.empty()) m.pointMaster.assign(nPoint.size(), -1);
    for (std::size_t q = 0; q < nPoint.size(); ++q) {
        const std::size_t gq = static_cast<std::size_t>(nPoint[q]);
        if (gq < g.pointMap.size()) m.pointMap[q] = local(rp, g.pointMap[gq]);
        if (gq < g.pointMaster.size()) m.pointMaster[q] = local(rp, g.pointMaster[gq]);
    }
    for (label p : g.splitPoints)
        if (const label l = local(rp, p); l >= 0) m.splitPoints.push_back(l);
    for (label f : g.masterFaces)
        if (const label l = local(rf, f); l >= 0) m.masterFaces.push_back(l);
    std::sort(m.masterFaces.begin(), m.masterFaces.end());
    return m;
}

// The engine's (undecomposed) points from every processor's points.
std::vector<Vec3> gatherEnginePoints(const std::vector<Vec3>& local, const std::vector<label>& pointAddr,
                                     std::size_t nEngine) {
    std::vector<scalar> xyz;
    xyz.reserve(3 * local.size());
    for (const Vec3& p : local) {
        xyz.push_back(p.x);
        xyz.push_back(p.y);
        xyz.push_back(p.z);
    }
    const std::vector<scalar> all = parallel::allGatherv(xyz);
    const std::vector<label> addr = parallel::allGathervOf(pointAddr);
    if (all.size() != 3 * addr.size()) throw std::logic_error("gatherEnginePoints: inconsistent processor points");
    std::vector<Vec3> g(nEngine);
    std::vector<char> seen(nEngine, 0);
    for (std::size_t i = 0; i < addr.size(); ++i) {
        const auto k = static_cast<std::size_t>(addr[i]);
        g[k] = Vec3{all[3 * i], all[3 * i + 1], all[3 * i + 2]};
        seen[k] = 1;
    }
    if (std::find(seen.begin(), seen.end(), char(0)) != seen.end())
        throw std::logic_error("gatherEnginePoints: the processors do not cover the mesh points");
    return g;
}

void distributeChange(const PolyMesh& current, MeshRefinement::Distribution& d,
                      std::vector<std::unique_ptr<PolyMesh>>& meshes, std::vector<HexRefinementMap>& maps,
                      std::vector<std::vector<scalar>>& oldVolumes, io::MeshExtras& extras) {
    // The engine's meshes and maps become this processor's: the processor of
    // a new cell is its parent's (refinement) or its children's
    // (unrefinement), and each mesh is split as decomposePar splits it.
    const int rank = parallel::myRank(), nProcs = parallel::nRanks();
    std::vector<std::unique_ptr<PolyMesh>> local;
    std::vector<HexRefinementMap> lmaps;
    local.push_back(std::make_unique<PolyMesh>(current));
    std::vector<label> oCell = d.cellAddr, oFace = d.faceAddr, oPoint = d.pointAddr;
    std::vector<char> oFlip = d.faceFlip;
    std::vector<label> cellProc = d.cellProc;
    for (std::size_t i = 0; i < maps.size(); ++i) {
        const HexRefinementMap& g = maps[i];
        std::vector<label> next(g.cellMap.size());
        for (std::size_t c = 0; c < next.size(); ++c)
            next[c] = cellProc[static_cast<std::size_t>(g.cellMap[c] >= 0 ? g.cellMap[c] : g.cellSources[c][0])];
        cellProc = std::move(next);
        // Zones are those of the last mesh, so only its split takes them.
        const io::MeshExtras noZones = [&] {
            io::MeshExtras e = d.globalExtras;
            e.cellZones.clear();
            e.faceZones.clear();
            e.pointZones.clear();
            return e;
        }();
        // (Non-conformal couples: the refined whole mesh's stitch gives
        // the processor couple patches.)
        bool nonConformal = false;
        for (const Patch& p : meshes[i + 1]->patches) nonConformal = nonConformal || p.type == "nonConformalCyclic";
        const std::vector<std::vector<label>> ncPolyFaces =
            nonConformal ? utilities::stitchedNonConformalPolyFaces(*meshes[i + 1]) : std::vector<std::vector<label>>{};
        std::vector<utilities::ProcMesh> procs =
            utilities::splitMesh(*meshes[i + 1], i + 1 == maps.size() ? d.globalExtras : noZones, cellProc, nProcs,
                                 nonConformal ? &ncPolyFaces : nullptr);
        utilities::ProcMesh& pm = procs[static_cast<std::size_t>(rank)];
        std::vector<label> nFace;
        std::vector<char> nFlip;
        for (const utilities::ProcFace& f : pm.faces) {
            nFace.push_back(f.orig);
            nFlip.push_back(f.flip ? 1 : 0);
        }
        lmaps.push_back(localMap(g, oCell, oFace, static_cast<std::size_t>(meshes[i]->nCells),
                                 static_cast<std::size_t>(meshes[i]->nFaces()), pm.cellAddr, nFace,
                                 static_cast<std::size_t>(meshes[i + 1]->nFaces()), oPoint, meshes[i]->points.size(),
                                 pm.pointAddr, oFlip, nFlip));
        local.push_back(std::make_unique<PolyMesh>(std::move(pm.mesh)));
        oCell = pm.cellAddr;
        oFace = nFace;
        oPoint = pm.pointAddr;
        oFlip = nFlip;
        if (i + 1 == maps.size()) {
            d.cellAddr = std::move(pm.cellAddr);
            d.pointAddr = std::move(pm.pointAddr);
            d.faceAddr = std::move(nFace);
            d.faceFlip = std::move(nFlip);
            extras = std::move(pm.extras);
        }
    }
    d.cellProc = std::move(cellProc);
    oldVolumes.clear();
    for (std::size_t i = 0; i < maps.size(); ++i) oldVolumes.push_back(computeGeometry(*local[i]).cellVolumes);
    meshes = std::move(local);
    maps = std::move(lmaps);
}

// The zones through a refinement: `ex` holds the zones of `first`, the
// mesh before `maps`.
void mapZones(io::MeshExtras& ex, const PolyMesh& first, const std::vector<HexRefinementMap>& maps) {
    // cellZones: a refined cell's children stay in its zone, a merged cell
    // takes its children's (OpenFOAM v1912).
    if (!ex.cellZones.empty()) {
        std::vector<label> zone(static_cast<std::size_t>(first.nCells), -1);
        for (std::size_t z = 0; z < ex.cellZones.size(); ++z)
            for (label c : ex.cellZones[z].labels) zone[static_cast<std::size_t>(c)] = static_cast<label>(z);
        for (const HexRefinementMap& m : maps) {
            std::vector<label> next(m.cellMap.size(), -1);
            for (std::size_t c = 0; c < next.size(); ++c) {
                const label src = m.cellMap[c] >= 0 ? m.cellMap[c] : m.cellSources[c][0];
                next[c] = zone[static_cast<std::size_t>(src)];
            }
            zone = std::move(next);
        }
        for (io::Zone& z : ex.cellZones) z.labels.clear();
        for (std::size_t c = 0; c < zone.size(); ++c) {
            if (zone[c] >= 0) ex.cellZones[static_cast<std::size_t>(zone[c])].labels.push_back(static_cast<label>(c));
        }
    }
    // faceZones: a split face's parts take its zone and flip as they are
    // (also where a part's owner and neighbour are swapped, as v1912 does),
    // new faces inside a refined cell are in no zone, and a merged face
    // takes the zone of its first part. pointZones keep their points; new
    // points are in no zone. A face or point in several zones keeps only
    // the first (OpenFOAM's whichZone).
    if (!ex.faceZones.empty()) {
        std::vector<label> zone(static_cast<std::size_t>(first.nFaces()), -1);
        std::vector<char> flip(zone.size(), 0);
        auto& zs = ex.faceZones;
        for (std::size_t z = zs.size(); z-- > 0;) {
            for (std::size_t k = 0; k < zs[z].labels.size(); ++k) {
                zone[static_cast<std::size_t>(zs[z].labels[k])] = static_cast<label>(z);
                flip[static_cast<std::size_t>(zs[z].labels[k])] = k < zs[z].flipMap.size() && zs[z].flipMap[k];
            }
        }
        for (const HexRefinementMap& m : maps) {
            std::vector<label> next(m.faceKind.size(), -1);
            std::vector<char> nflip(next.size(), 0);
            for (std::size_t f = 0; f < next.size(); ++f) {
                label src = -1;
                if (m.faceKind[f] == HexRefinementMap::FaceKind::copy)
                    src = m.faceMap[f];
                else if (m.faceKind[f] == HexRefinementMap::FaceKind::merged)
                    src = m.faceSources[f][0];
                if (src < 0) continue;
                next[f] = zone[static_cast<std::size_t>(src)];
                nflip[f] = flip[static_cast<std::size_t>(src)];
            }
            zone = std::move(next);
            flip = std::move(nflip);
        }
        for (io::Zone& z : zs) {
            z.labels.clear();
            z.flipMap.clear();
        }
        for (std::size_t f = 0; f < zone.size(); ++f) {
            if (zone[f] < 0) continue;
            zs[static_cast<std::size_t>(zone[f])].labels.push_back(static_cast<label>(f));
            zs[static_cast<std::size_t>(zone[f])].flipMap.push_back(flip[f] != 0);
        }
    }
    if (!ex.pointZones.empty()) {
        std::vector<label> zone(first.points.size(), -1);
        auto& zs = ex.pointZones;
        for (std::size_t z = zs.size(); z-- > 0;) {
            for (label p : zs[z].labels) zone[static_cast<std::size_t>(p)] = static_cast<label>(z);
        }
        for (const HexRefinementMap& m : maps) {
            std::vector<label> next(m.pointMap.size(), -1);
            for (std::size_t p = 0; p < next.size(); ++p) {
                if (m.pointMap[p] >= 0) next[p] = zone[static_cast<std::size_t>(m.pointMap[p])];
            }
            zone = std::move(next);
        }
        for (io::Zone& z : zs) z.labels.clear();
        for (std::size_t p = 0; p < zone.size(); ++p) {
            if (zone[p] >= 0) zs[static_cast<std::size_t>(zone[p])].labels.push_back(static_cast<label>(p));
        }
    }
}

// The zones of the assembled mesh (a restart of a decomposed run): every
// processor's members in the assembled numbering, in ascending order; a
// processor face counts once, from the side that owns it.
void assembleZones(const io::MeshExtras& local, MeshRefinement::Distribution& d) {
    io::MeshExtras& g = d.globalExtras;
    const auto fail = [] { throw std::runtime_error("the processors' zones differ from constant/polyMesh's"); };
    const bool ok = local.cellZones.size() == g.cellZones.size() && local.faceZones.size() == g.faceZones.size() &&
                    local.pointZones.size() == g.pointZones.size();
    if (parallel::any(!ok)) fail();
    const auto gather = [](std::vector<label> v) {
        v = parallel::allGathervOf(v);
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        return v;
    };
    for (std::size_t z = 0; z < g.cellZones.size(); ++z) {
        std::vector<label> v;
        for (label c : local.cellZones[z].labels) v.push_back(d.cellAddr[static_cast<std::size_t>(c)]);
        g.cellZones[z].labels = gather(v);
    }
    for (std::size_t z = 0; z < g.pointZones.size(); ++z) {
        std::vector<label> v;
        for (label q : local.pointZones[z].labels) v.push_back(d.pointAddr[static_cast<std::size_t>(q)]);
        g.pointZones[z].labels = gather(v);
    }
    for (std::size_t z = 0; z < g.faceZones.size(); ++z) {
        // (face, flip) pairs, encoded as 2 face + flip.
        const io::Zone& lz = local.faceZones[z];
        std::vector<label> v;
        for (std::size_t k = 0; k < lz.labels.size(); ++k) {
            const std::size_t f = static_cast<std::size_t>(lz.labels[k]);
            if (d.faceFlip[f]) continue;
            const bool fl = k < lz.flipMap.size() && lz.flipMap[k];
            v.push_back(2 * d.faceAddr[f] + (fl ? 1 : 0));
        }
        v = gather(v);
        g.faceZones[z].labels.clear();
        g.faceZones[z].flipMap.clear();
        for (label e : v) {
            g.faceZones[z].labels.push_back(e / 2);
            g.faceZones[z].flipMap.push_back((e % 2) != 0);
        }
    }
}

// A restart of a decomposed run: every processor's refined mesh (written
// by OpenFOAM or Vela at the start time) is assembled into one mesh, the
// target of the engine's replay. Cells are numbered processor by
// processor, points shared between processors are merged by position,
// processor faces become internal faces (seen from the lower processor)
// and the internal faces are put in upper-triangular order. `d` receives
// this processor's addressing into the assembled mesh.
void assembleDecomposed(const PolyMesh& m, const io::MeshExtras& ex, const std::vector<label>& pointLevel,
                        const PolyMesh& global, MeshRefinement::Distribution& d, PolyMesh& target,
                        std::vector<label>& targetPointLevel) {
    const int rank = parallel::myRank(), nProcs = parallel::nRanks();
    const auto fail = [](const std::string& why) {
        throw std::runtime_error("the processor meshes do not fit together: " + why);
    };
    const std::vector<parallel::ProcessorPatch> pp = parallel::processorPatches(m, ex);
    const std::size_t nG = global.patches.size();
    bool ok = m.patches.size() == nG + pp.size();
    for (std::size_t i = 0; ok && i < nG; ++i) ok = m.patches[i].name == global.patches[i].name;
    for (std::size_t i = 0; ok && i < pp.size(); ++i) ok = pp[i].patchi == static_cast<label>(nG + i);
    if (parallel::any(!ok)) fail("the patches differ from constant/polyMesh's (processor patches last)");
    std::vector<label> info{m.nCells, m.nInternalFaces()};
    for (std::size_t i = 0; i < nG; ++i) info.push_back(m.patches[i].start), info.push_back(m.patches[i].size);
    info.push_back(static_cast<label>(pp.size()));
    for (const parallel::ProcessorPatch& q : pp)
        info.push_back(q.neighbProcNo), info.push_back(q.start), info.push_back(q.size);
    std::vector<int> cInfo, cPts, cOff, cVert, cOwn;
    const std::vector<label> aInfo = parallel::allGathervOf(info, &cInfo);
    const std::vector<Vec3> aPts = parallel::allGathervOf(m.points, &cPts);
    const std::vector<label> aLev = parallel::allGathervOf(pointLevel);
    const std::vector<label> aOff = parallel::allGathervOf(m.faceOffsets, &cOff);
    const std::vector<label> aVert = parallel::allGathervOf(m.faceVertices, &cVert);
    const std::vector<label> aOwn = parallel::allGathervOf(m.owner, &cOwn);
    const std::vector<label> aNei = parallel::allGathervOf(m.neighbour);
    if (aLev.size() != aPts.size()) fail("pointLevel has the wrong size");
    const auto prefix = [](const std::vector<int>& c) {
        std::vector<std::size_t> o(c.size() + 1, 0);
        for (std::size_t i = 0; i < c.size(); ++i) o[i + 1] = o[i] + static_cast<std::size_t>(c[i]);
        return o;
    };
    const std::vector<std::size_t> oInfo = prefix(cInfo), oPts = prefix(cPts), oOff = prefix(cOff),
                                   oVert = prefix(cVert), oOwn = prefix(cOwn);
    struct Proc {
        label nCells, nInternal;
        std::vector<label> start, size;                 // regular patches
        std::vector<std::array<label, 3>> procPatches;  // neighbour, start, size
    };
    std::vector<Proc> procs(static_cast<std::size_t>(nProcs));
    std::vector<std::size_t> nei0(static_cast<std::size_t>(nProcs) + 1, 0);
    std::vector<label> cellOff(static_cast<std::size_t>(nProcs) + 1, 0);
    for (int p = 0; p < nProcs; ++p) {
        const label* v = aInfo.data() + oInfo[p];
        Proc& P = procs[p];
        P.nCells = v[0];
        P.nInternal = v[1];
        std::size_t k = 2;
        for (std::size_t i = 0; i < nG; ++i, k += 2) P.start.push_back(v[k]), P.size.push_back(v[k + 1]);
        const label np = v[k++];
        for (label i = 0; i < np; ++i, k += 3) P.procPatches.push_back({v[k], v[k + 1], v[k + 2]});
        cellOff[p + 1] = cellOff[p] + P.nCells;
        nei0[p + 1] = nei0[p] + static_cast<std::size_t>(P.nInternal);
    }
    const auto faceOf = [&](int p, label f, std::vector<label>& out) {
        const label* o = aOff.data() + oOff[p];
        out.assign(aVert.begin() + static_cast<std::ptrdiff_t>(oVert[p] + o[f]),
                   aVert.begin() + static_cast<std::ptrdiff_t>(oVert[p] + o[f + 1]));
    };
    // Points: merged by position (a hundredth of the smallest edge).
    scalar minEdge = std::numeric_limits<scalar>::max();
    std::vector<label> fv;
    for (int p = 0; p < nProcs; ++p) {
        const label nf = static_cast<label>(cOwn[p]);
        for (label f = 0; f < nf; ++f) {
            faceOf(p, f, fv);
            for (std::size_t k = 0; k < fv.size(); ++k)
                minEdge = std::min(minEdge, mag(aPts[oPts[p] + fv[k]] - aPts[oPts[p] + fv[(k + 1) % fv.size()]]));
        }
    }
    if (!(minEdge > 0)) fail("zero-length edge");
    const scalar h = minEdge / 10, tol = minEdge / 100;
    struct GridHash {
        std::size_t operator()(const std::array<long long, 3>& k) const {
            return static_cast<std::size_t>(k[0] * 73856093LL ^ k[1] * 19349663LL ^ k[2] * 83492791LL);
        }
    };
    std::unordered_map<std::array<long long, 3>, std::vector<label>, GridHash> grid;
    const auto key = [&](const Vec3& x) {
        return std::array<long long, 3>{static_cast<long long>(std::floor(x.x / h)),
                                        static_cast<long long>(std::floor(x.y / h)),
                                        static_cast<long long>(std::floor(x.z / h))};
    };
    target = PolyMesh{};
    targetPointLevel.clear();
    std::vector<std::vector<label>> pmap(static_cast<std::size_t>(nProcs));
    for (int p = 0; p < nProcs; ++p) {
        for (std::size_t i = oPts[p]; i < oPts[p + 1]; ++i) {
            const Vec3& x = aPts[i];
            const auto c = key(x);
            label best = -1;
            scalar bd = tol;
            for (long long a = -1; a <= 1; ++a)
                for (long long b = -1; b <= 1; ++b)
                    for (long long e = -1; e <= 1; ++e) {
                        const auto it = grid.find({c[0] + a, c[1] + b, c[2] + e});
                        if (it == grid.end()) continue;
                        for (label q : it->second) {
                            const scalar dd = mag(target.points[q] - x);
                            if (dd < bd) bd = dd, best = q;
                        }
                    }
            if (best < 0) {
                best = static_cast<label>(target.points.size());
                target.points.push_back(x);
                targetPointLevel.push_back(aLev[i]);
                grid[c].push_back(best);
            } else if (targetPointLevel[best] != aLev[i]) {
                fail("a shared point has different levels");
            }
            pmap[p].push_back(best);
        }
    }
    // Internal faces, then upper-triangular order.
    struct F {
        label o, n;
        int proc;
        label face;
        int proc2;
        label face2;
    };
    std::vector<F> in;
    for (int p = 0; p < nProcs; ++p) {
        const label* own = aOwn.data() + oOwn[p];
        const label* nei = aNei.data() + nei0[p];
        for (label f = 0; f < procs[p].nInternal; ++f)
            in.push_back({cellOff[p] + own[f], cellOff[p] + nei[f], p, f, -1, -1});
        for (const auto& [q, start, size] : procs[p].procPatches) {
            if (q <= p) continue;
            const auto it = std::find_if(procs[q].procPatches.begin(), procs[q].procPatches.end(),
                                         [&](const std::array<label, 3>& a) { return a[0] == p; });
            if (it == procs[q].procPatches.end() || (*it)[2] != size) fail("processor patches do not pair up");
            const label* ownq = aOwn.data() + oOwn[q];
            for (label k = 0; k < size; ++k)
                in.push_back({cellOff[p] + own[start + k], cellOff[q] + ownq[(*it)[1] + k], p, start + k,
                              static_cast<int>(q), (*it)[1] + k});
        }
    }
    std::stable_sort(in.begin(), in.end(), [](const F& a, const F& b) { return a.o != b.o ? a.o < b.o : a.n < b.n; });
    target.nCells = cellOff[nProcs];
    target.faceOffsets.push_back(0);
    d.faceAddr.assign(static_cast<std::size_t>(m.nFaces()), -1);
    d.faceFlip.assign(static_cast<std::size_t>(m.nFaces()), 0);
    const auto addFace = [&](int p, label f, label o) {
        faceOf(p, f, fv);
        for (label v : fv) target.faceVertices.push_back(pmap[p][static_cast<std::size_t>(v)]);
        target.faceOffsets.push_back(static_cast<label>(target.faceVertices.size()));
        target.owner.push_back(o);
    };
    for (const F& f : in) {
        const label gf = target.nFaces();
        addFace(f.proc, f.face, f.o);
        target.neighbour.push_back(f.n);
        if (f.proc == rank) d.faceAddr[f.face] = gf;
        if (f.proc2 == rank) d.faceAddr[f.face2] = gf, d.faceFlip[f.face2] = 1;
    }
    for (std::size_t i = 0; i < nG; ++i) {
        Patch pt = global.patches[i];
        pt.start = target.nFaces();
        for (int p = 0; p < nProcs; ++p) {
            const label* own = aOwn.data() + oOwn[p];
            for (label k = 0; k < procs[p].size[i]; ++k) {
                const label f = procs[p].start[i] + k;
                if (p == rank) d.faceAddr[f] = target.nFaces();
                addFace(p, f, cellOff[p] + own[f]);
            }
        }
        pt.size = target.nFaces() - pt.start;
        target.patches.push_back(pt);
    }
    if (std::find(d.faceAddr.begin(), d.faceAddr.end(), label(-1)) != d.faceAddr.end()) fail("unmatched faces");
    d.cellAddr.resize(static_cast<std::size_t>(m.nCells));
    for (label c = 0; c < m.nCells; ++c) d.cellAddr[c] = cellOff[rank] + c;
    d.pointAddr = pmap[static_cast<std::size_t>(rank)];
    d.cellProc.assign(static_cast<std::size_t>(target.nCells), 0);
    for (int p = 0; p < nProcs; ++p)
        for (label c = cellOff[p]; c < cellOff[p + 1]; ++c) d.cellProc[c] = p;
}

// A restart of a decomposed run that refined the whole mesh (OpenFOAM
// 13/14 refiner cases): the whole mesh rebuilt in the order the run had,
// from the addressing Vela writes beside each processor's mesh
// (velaCellAddressing, velaPointAddressing, velaFaceAddressing: this
// processor's cells, points and faces in the whole mesh, faces 1-based and
// negative where the processor sees the face from its neighbour side), so
// that the faces the refiner picks by their order are the run's. False on
// every processor, with nothing changed, when the files are missing on any
// processor or do not describe one whole mesh (such as after a new
// decomposePar).
bool assembleFromAddressing(const PolyMesh& m, const io::MeshExtras& ex, const std::vector<label>& pointLevel,
                            const PolyMesh& global, const std::string& meshDir, MeshRefinement::Distribution& d,
                            PolyMesh& target, std::vector<label>& targetPointLevel) {
    std::vector<label> cellA, pointA, faceA;
    bool ok = io::fileExists(meshDir + "/velaCellAddressing") && io::fileExists(meshDir + "/velaPointAddressing") &&
              io::fileExists(meshDir + "/velaFaceAddressing");
    if (ok) {
        try {
            cellA = io::readSetLabels(meshDir + "/velaCellAddressing");
            pointA = io::readSetLabels(meshDir + "/velaPointAddressing");
            faceA = io::readSetLabels(meshDir + "/velaFaceAddressing");
        } catch (const std::exception&) {
            ok = false;
        }
    }
    ok = ok && cellA.size() == static_cast<std::size_t>(m.nCells) && pointA.size() == m.points.size() &&
         faceA.size() == static_cast<std::size_t>(m.nFaces()) && pointLevel.size() == m.points.size();
    const std::vector<parallel::ProcessorPatch> pp = ok ? parallel::processorPatches(m, ex) : std::vector<parallel::ProcessorPatch>{};
    const std::size_t nG = global.patches.size();
    ok = ok && m.patches.size() == nG + pp.size();
    for (std::size_t i = 0; ok && i < nG; ++i) ok = m.patches[i].name == global.patches[i].name;
    for (label v : cellA) ok = ok && v >= 0;
    for (label v : pointA) ok = ok && v >= 0;
    for (label v : faceA) ok = ok && v != 0;
    if (parallel::any(!ok)) return false;
    // Per local face: its whole-mesh face, the side it is seen from, the
    // whole-mesh owner (and neighbour of an internal face) and its patch
    // (-1 internal, -2 processor).
    std::vector<label> faceInfo;
    std::vector<label> faceVerts, faceSizes;
    const label nInt = m.nInternalFaces();
    std::vector<label> patchOf(static_cast<std::size_t>(m.nFaces()), -1);
    for (std::size_t i = 0; i < m.patches.size(); ++i)
        for (label k = 0; k < m.patches[i].size; ++k)
            patchOf[static_cast<std::size_t>(m.patches[i].start + k)] = i < nG ? static_cast<label>(i) : -2;
    for (label f = 0; f < m.nFaces(); ++f) {
        const label a = faceA[static_cast<std::size_t>(f)];
        faceInfo.push_back(std::abs(a) - 1);
        faceInfo.push_back(a < 0 ? 1 : 0);
        faceInfo.push_back(cellA[static_cast<std::size_t>(m.owner[f])]);
        faceInfo.push_back(f < nInt ? cellA[static_cast<std::size_t>(m.neighbour[f])] : -1);
        faceInfo.push_back(patchOf[static_cast<std::size_t>(f)]);
        faceSizes.push_back(m.faceOffsets[f + 1] - m.faceOffsets[f]);
        for (label k = m.faceOffsets[f]; k < m.faceOffsets[f + 1]; ++k)
            faceVerts.push_back(pointA[static_cast<std::size_t>(m.faceVertices[k])]);
    }
    const std::vector<label> aInfo = parallel::allGathervOf(faceInfo);
    const std::vector<label> aSizes = parallel::allGathervOf(faceSizes);
    const std::vector<label> aVerts = parallel::allGathervOf(faceVerts);
    const std::vector<label> aPointA = parallel::allGathervOf(pointA);
    const std::vector<Vec3> aPts = parallel::allGathervOf(m.points);
    const std::vector<label> aLev = parallel::allGathervOf(pointLevel);
    std::vector<int> cCells;
    const std::vector<label> aCellA = parallel::allGathervOf(cellA, &cCells);
    label nC = 0, nP = 0, nF = 0;
    for (label v : aCellA) nC = std::max(nC, v + 1);
    for (label v : aPointA) nP = std::max(nP, v + 1);
    for (std::size_t k = 0; k < aInfo.size(); k += 5) nF = std::max(nF, aInfo[k] + 1);
    // (Every processor gathered the same lists, so every check below gives
    // the same answer everywhere.)
    std::vector<label> cellProc(static_cast<std::size_t>(nC), -1);
    {
        std::size_t k = 0;
        for (std::size_t p = 0; p < cCells.size(); ++p)
            for (int i = 0; i < cCells[p]; ++i, ++k) {
                label& c = cellProc[static_cast<std::size_t>(aCellA[k])];
                if (c >= 0) return false;  // a cell on two processors
                c = static_cast<label>(p);
            }
    }
    if (std::find(cellProc.begin(), cellProc.end(), label(-1)) != cellProc.end()) return false;
    PolyMesh t;
    t.nCells = nC;
    t.points.assign(static_cast<std::size_t>(nP), Vec3{});
    std::vector<label> lev(static_cast<std::size_t>(nP), -1);
    std::vector<char> seen(static_cast<std::size_t>(nP), 0);
    for (std::size_t k = 0; k < aPointA.size(); ++k) {
        const std::size_t q = static_cast<std::size_t>(aPointA[k]);
        if (!seen[q]) {
            seen[q] = 1, t.points[q] = aPts[k], lev[q] = aLev[k];
        } else if (t.points[q].x != aPts[k].x || t.points[q].y != aPts[k].y || t.points[q].z != aPts[k].z ||
                   lev[q] != aLev[k]) {
            return false;  // a shared point that differs
        }
    }
    if (std::find(seen.begin(), seen.end(), char(0)) != seen.end()) return false;
    std::vector<label> own(static_cast<std::size_t>(nF), -1), nei(static_cast<std::size_t>(nF), -1),
        patch(static_cast<std::size_t>(nF), -3), from(static_cast<std::size_t>(nF), -1), other(static_cast<std::size_t>(nF), -1);
    std::vector<std::size_t> vOff(aSizes.size() + 1, 0);
    for (std::size_t i = 0; i < aSizes.size(); ++i) vOff[i + 1] = vOff[i] + static_cast<std::size_t>(aSizes[i]);
    for (std::size_t i = 0; i < aSizes.size(); ++i) {
        const label* v = aInfo.data() + 5 * i;
        const std::size_t g = static_cast<std::size_t>(v[0]);
        const label pt = v[4];
        if (v[1] == 0) {
            if (from[g] >= 0) return false;  // a face owned twice
            from[g] = static_cast<label>(i), own[g] = v[2];
            if (pt == -1) nei[g] = v[3];
            if (patch[g] != -3 && patch[g] != pt) return false;
            patch[g] = pt;
        } else {
            if (pt != -2 || other[g] >= 0) return false;  // only processor faces are seen from both sides
            other[g] = v[2];
            if (patch[g] != -3 && patch[g] != -2) return false;
            patch[g] = -2;
        }
    }
    label nInternal = 0;
    for (std::size_t g = 0; g < static_cast<std::size_t>(nF); ++g) {
        if (from[g] < 0) return false;
        if (patch[g] == -2) {
            if (other[g] < 0) return false;
            nei[g] = other[g];
        }
        if (nei[g] >= 0) {
            if (static_cast<label>(g) != nInternal) return false;  // internal faces first
            ++nInternal;
        }
    }
    // The regular patches: contiguous, in the whole mesh's patch order.
    label at = nInternal;
    for (std::size_t i = 0; i < nG; ++i) {
        Patch pt = global.patches[i];
        pt.start = at;
        while (at < nF && patch[static_cast<std::size_t>(at)] == static_cast<label>(i)) ++at;
        pt.size = at - pt.start;
        t.patches.push_back(pt);
    }
    if (at != nF) return false;
    t.faceOffsets.push_back(0);
    for (std::size_t g = 0; g < static_cast<std::size_t>(nF); ++g) {
        const std::size_t i = static_cast<std::size_t>(from[g]);
        t.faceVertices.insert(t.faceVertices.end(), aVerts.begin() + static_cast<std::ptrdiff_t>(vOff[i]),
                              aVerts.begin() + static_cast<std::ptrdiff_t>(vOff[i + 1]));
        t.faceOffsets.push_back(static_cast<label>(t.faceVertices.size()));
        t.owner.push_back(own[g]);
        if (static_cast<label>(g) < nInternal) t.neighbour.push_back(nei[g]);
    }
    target = std::move(t);
    targetPointLevel = std::move(lev);
    d.cellAddr = cellA;
    d.pointAddr = pointA;
    d.faceAddr.resize(faceA.size());
    d.faceFlip.resize(faceA.size());
    for (std::size_t f = 0; f < faceA.size(); ++f)
        d.faceAddr[f] = std::abs(faceA[f]) - 1, d.faceFlip[f] = faceA[f] < 0 ? 1 : 0;
    d.cellProc = std::move(cellProc);
    return true;
}

}  // namespace

// ---- set-up -------------------------------------------------------------------------

void IncompressibleSolver::createRefinement() {
    const bool movingV2412 = motion_ && motion_->refining();
    if (io::caseOverlay()) {
        refinement_ = carriedRefinement();
        if (motion_ && refinement_ && !refinement_->points0.empty()) {
            // Rebuilt after a refinement of a moving mesh: the motion goes on
            // from the initial points of the new mesh.
            motion_->setPoints0(refinement_->points0);
            meshPoints0_ = refinement_->points0;
            carriedBodyState_ = refinement_->bodyState;
            carriedBodyWeights_ = refinement_->bodyWeights;
            carriedBodyDisplacement_ = refinement_->bodyDisplacement;
            bodyStartTime_ = refinement_->bodyStartTime;
        }
        return;
    }
    const std::string file = case_.dir() + "/constant/dynamicMeshDict";
    if (!io::fileExists(file)) return;
    io::ParseOptions po;
    po.caseDir = case_.dir();
    auto dict = std::make_unique<io::Dictionary>(io::readDynamicMeshDict(file, po));
    std::string type = "staticFvMesh";
    if (const io::Entry* e = dict->findEntry("dynamicFvMesh"); e && e->isStream() && e->stream().size() == 1)
        type = e->stream()[0].text;
    // OpenFOAM Foundation: a mover with `topoChanger { type refiner; }`
    // (the motion read by fv::MeshMotion, the refiner here).
    const bool moving = motion_ && motion_->refiner();
    if (type != "dynamicRefineFvMesh" && !moving) return;
    io::notices().watch(*dict, "constant/dynamicMeshDict");
    dict->findEntry("dynamicFvMesh");
    if (moving) {
        if (!setup_.movingRefinement)
            io::refuse("dynamicMesh", "a mover with the refiner topology changer works in incompressibleVoF only "
                                      "so far");
        if (!motion_->solidBody() && motion_->solver() != "rigidBodyMotion")
            io::refuse("dynamicMesh",
                       "a mover with the refiner topology changer: only the solidBody and rigidBodyMotion "
                       "motion solvers are supported so far");
        if (motion_->solidBody() && motion_->nMovingPoints() != polyMesh_->points.size() && motion_->cellZone().empty())
            io::refuse("dynamicMesh",
                       "a mover with the refiner topology changer: a solidBody motion of a cellSet is not "
                       "supported yet (use a cellZone)");
        if (startTimeValue_ != 0 || io::fileExists(case_.dataDir() + "/" + startTimeName_ + "/polyMesh/faces")) {
            // A restart: the motion goes on from the initial points of the
            // start time's mesh, as written (OpenFOAM 13/14: the point field
            // <time>/points0; Vela: <time>/polyMesh/points0).
            const std::string dir = case_.dataDir() + "/" + startTimeName_;
            std::vector<Vec3> p0;
            if (io::fileExists(dir + "/polyMesh/points0")) {
                p0 = io::readPoints(dir + "/polyMesh/points0");
            } else if (io::fileExists(dir + "/points0")) {
                const io::FieldData fd =
                    io::readField(dir + "/points0", nullptr, nullptr, static_cast<long long>(polyMesh_->points.size()),
                                  case_.parseOptions());
                const std::vector<double> v = fd.internalValues(polyMesh_->points.size());
                p0.resize(polyMesh_->points.size());
                for (std::size_t k = 0; k < p0.size(); ++k)
                    p0[k] = Vec3{scalar(v[3 * k]), scalar(v[3 * k + 1]), scalar(v[3 * k + 2])};
            } else if (io::fileExists(dir + "/polyMesh/faces")) {
                io::refuse("dynamicMesh",
                           "restarting a run with a mover and the refiner topology changer needs " + dir + "/points0");
            }
            if (!p0.empty()) {
                if (p0.size() != polyMesh_->points.size())
                    throw std::runtime_error(dir + "/points0: " + std::to_string(p0.size()) + " points, the mesh has " +
                                             std::to_string(polyMesh_->points.size()));
                meshPoints0_ = p0;
                motion_->setPoints0(p0);
            }
        }
        for (const io::Entry* e : dict->entries())
            if (e->keyword() != "topoChanger") io::markAllUsed(*e);
    }
    auto r = std::make_shared<MeshRefinement>();
    if (movingV2412) {
        // The motion solvers read (and check) their own copy.
        const std::function<void(const io::Dictionary&)> touch = [&](const io::Dictionary& d) {
            for (const io::Entry* e : d.entries()) {
                d.findEntry(e->keyword());
                if (e->isDict()) touch(*d.findDict(e->keyword()));
            }
        };
        touch(*dict->findDict("solvers"));
        r->points0 = meshPoints0_;
    }
    const io::Dictionary* sub = moving ? dict->findDict("topoChanger") : dict->findDict("dynamicRefineFvMeshCoeffs");
    if (moving) {
        sub->findEntry("type");
        sub->findEntry("libs");
    }
    const io::Dictionary& d = sub ? *sub : *dict;
    DynamicRefinementControls& c = r->controls;
    c.refineInterval = d.get<label>("refineInterval");
    c.field = d.get<std::string>("field");
    c.lowerRefineLevel = d.get<scalar>("lowerRefineLevel");
    c.upperRefineLevel = d.get<scalar>("upperRefineLevel");
    c.unrefineLevel = d.getOrDefault<scalar>("unrefineLevel", std::numeric_limits<scalar>::max());
    c.nBufferLayers = d.get<label>("nBufferLayers");
    c.maxRefinement = d.get<label>("maxRefinement");
    c.maxCells = d.get<label>("maxCells");
    c.dumpLevel = d.getOrDefault<bool>("dumpLevel", false);
    c.foundation = io::foundationDialect();
    if (c.foundation) d.readIfPresent("cellZone", c.cellZone);
    // OpenFOAM 13/14 refiner: refinementRegions add per-zone field criteria
    // (each with its own field, levels and maxRefinement).
    if (c.foundation && d.findEntry("refinementRegions"))
        io::refuse("dynamicMesh", "refiner refinementRegions (per-zone refinement criteria) is not supported yet");
    if (const io::Entry* e = d.findEntry("correctFluxes")) {
        // ((phi none) (nHatf none) ...)
        const io::TokenList& t = e->stream();
        std::vector<std::string> words;
        for (const auto& tok : t) {
            if (tok.isStringOrWord()) words.push_back(tok.text);
        }
        for (std::size_t i = 0; i + 1 < words.size(); i += 2) c.correctFluxes.emplace_back(words[i], words[i + 1]);
        for (const auto& [phiName, UName] : c.correctFluxes) {
            // OpenFOAM v1912 writes NaN into such a flux at the first
            // refinement (and stops there with FOAM_SIGFPE), so there is no
            // reference to follow.
            if (UName != "none")
                io::refuse("dynamicMesh", "dynamicRefineFvMesh correctFluxes (" + phiName + " " + UName +
                                              "): only 'none' is supported (OpenFOAM v1912 maps NaN into the "
                                              "flux otherwise)");
        }
    }
    if (c.maxRefinement <= 0) throw std::runtime_error("dynamicRefineFvMesh: maxRefinement must be positive");
    const bool distributed = parallel::active();
    const std::string timeMesh = case_.dataDir() + "/" + startTimeName_ + "/polyMesh";
    const bool restart = io::fileExists(timeMesh + "/faces");
    // Each processor refines its own mesh (dynamicRefineFvMesh in parallel,
    // as OpenFOAM's hexRef8); VELA_LOCAL_REFINER=0 refines the whole mesh
    // on every processor instead.
    const bool localEngine = [&] {
        if (!distributed) return false;
        // OpenFOAM 13/14 cases follow the serial run (the new faces inside a
        // refined cell take their master face by the undecomposed mesh's
        // face order, where a processor face is an internal face): each
        // processor keeps its cells' serial labels (processorRefinement).
        // With non-conformal couples or on a restart they still refine the
        // whole mesh on every processor.
        // A restart refines per processor when the run did (it wrote its
        // cells' serial labels, velaCellAddressing, without the whole
        // mesh's face and point order).
        if (io::foundationDialect() && restart &&
            parallel::any(!io::fileExists(timeMesh + "/velaCellAddressing") ||
                          io::fileExists(timeMesh + "/velaFaceAddressing")))
            return false;
        // (OpenFOAM 13/14 movers keep their initial points per processor;
        // a v1912 mover refines the whole mesh)
        if (motion_ && !motion_->refining() && !io::foundationDialect()) return false;
        if (nccDecomposed_) {
            // Non-conformal couples refine per processor following the serial
            // run's face order (their stitch takes it); couples between
            // regions, a restart and the serial-order control refine the
            // whole mesh.
            const char* so = std::getenv("VELA_REFINER_SERIAL_ORDER");
            if (nccDecomposed_->mapped || restart || (so && std::string(so) == "0")) return false;
        }
        const char* v = std::getenv("VELA_LOCAL_REFINER");
        return !(v && std::string(v) == "0");
    }();
    if (restart && moving && !io::foundationDialect())
        io::refuse("dynamicMesh", "restarting a dynamicRefineFvMesh run with mesh motion is not supported yet");
    // The engine starts from constant/polyMesh and replays a restart's
    // refinement onto it, although the case itself reads the mesh of the
    // start time (its faces instance).
    std::optional<PolyMesh> constantStart;
    // A processor directory decomposed from a refined time alone
    // (decomposePar -time) has no starting mesh to replay the refinement on.
    if (restart && distributed && parallel::any(!io::fileExists(case_.dataDir() + "/constant/polyMesh/points")))
        io::refuse("dynamicMesh", "restarting a decomposed dynamicRefineFvMesh run needs each processor's "
                                  "constant/polyMesh (the decomposed initial mesh, with its ProcAddressing): "
                                  "decompose the case from its initial mesh, or reconstruct it and run in serial");
    if (restart && fs::path(case_.meshDir()) != fs::path(case_.dataDir()) / "constant" / "polyMesh")
        constantStart = io::readPolyMesh(case_.dataDir() + "/constant/polyMesh");
    const PolyMesh* startMesh = constantStart ? &*constantStart : polyMesh_;
    for (const Patch& p : startMesh->patches) {
        // A 2-D (empty) or axisymmetric (wedge) mesh is refined in 3-D, as
        // OpenFOAM v1912 does: the empty and wedge patches stay planar, with
        // more faces and cell layers (the prisms on a wedge axis are
        // protected).
        // OpenFOAM v1912 stops with a floating-point exception when it
        // maps the fluxes of a refined cyclicACMI patch, so there is no
        // reference to follow.
        if (p.type == "cyclicACMI")
            io::refuse("dynamicMesh",
                       "dynamicRefineFvMesh with cyclicACMI patches is not supported "
                       "(OpenFOAM v1912 fails mapping their fluxes)");
        if ((p.type == "processor" && !distributed) || p.type == "processorCyclic")
            io::refuse("dynamicMesh", "dynamicRefineFvMesh with " + p.type + " patches is not supported yet");
        if (distributed && p.type.rfind("cyclic", 0) == 0)
            io::refuse("dynamicMesh",
                       "dynamicRefineFvMesh in a decomposed run with " + p.type + " patches is not supported yet");
    }
    // A decomposed run: the engine holds the undecomposed mesh
    // (constant/polyMesh next to the processor directories) and this
    // processor follows its part through decomposePar's addressing.
    std::optional<PolyMesh> globalMesh;
    if (distributed) {
        const std::string gdir = case_.dir() + "/constant/polyMesh";
        const std::string ldir = case_.dataDir() + "/constant/polyMesh";
        if (io::fileExists(gdir + "/cellLevel") || io::fileExists(ldir + "/cellLevel"))
            io::refuse("dynamicMesh",
                       "dynamicRefineFvMesh in a decomposed run starting from a refined mesh is not "
                       "supported yet");
    }
    if (distributed && !localEngine) {
        const std::string gdir = case_.dir() + "/constant/polyMesh";
        const std::string ldir = case_.dataDir() + "/constant/polyMesh";
        for (const char* f : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing"}) {
            if (!io::fileExists(ldir + "/" + f))
                io::refuse("dynamicMesh", std::string("dynamicRefineFvMesh in a decomposed run needs ") + ldir + "/" +
                                              f + " (written by decomposePar)");
        }
        if (!io::fileExists(gdir + "/faces"))
            io::refuse("dynamicMesh", "dynamicRefineFvMesh in a decomposed run needs the undecomposed " + gdir);
        auto d = std::make_unique<MeshRefinement::Distribution>();
        {
            // Its non-conformal couples as the processor meshes read theirs.
            struct StitchScope {
                explicit StitchScope(bool moving) {
                    allowMovingNonConformalStitch(moving);
                    allowDecomposedNonConformalStitch(true);
                }
                ~StitchScope() {
                    allowMovingNonConformalStitch(false);
                    allowDecomposedNonConformalStitch(false);
                }
            } stitchScope(setup_.movingMesh && setup_.stitchMovingCouples);
            globalMesh = io::readPolyMesh(gdir, &d->globalExtras);
        }
        d->cellAddr = io::readSetLabels(ldir + "/cellProcAddressing");
        d->pointAddr = io::readSetLabels(ldir + "/pointProcAddressing");
        for (label v : io::readSetLabels(ldir + "/faceProcAddressing")) {
            // 1-based, negative where the processor sees the face from its
            // neighbour side.
            d->faceAddr.push_back((v < 0 ? -v : v) - 1);
            d->faceFlip.push_back(v < 0 ? 1 : 0);
        }
        bool ok = static_cast<label>(d->cellAddr.size()) == startMesh->nCells &&
                  d->pointAddr.size() == startMesh->points.size() &&
                  static_cast<label>(d->faceAddr.size()) == startMesh->nFaces();
        for (label c : d->cellAddr) ok = ok && c >= 0 && c < globalMesh->nCells;
        for (label f : d->faceAddr) ok = ok && f >= 0 && f < globalMesh->nFaces();
        if (parallel::any(!ok))
            io::refuse("dynamicMesh",
                       "dynamicRefineFvMesh in a decomposed run: the processor addressing does not "
                       "match the processor and undecomposed meshes");
        std::vector<int> counts;
        const std::vector<label> all = parallel::allGathervOf(d->cellAddr, &counts);
        d->cellProc.assign(static_cast<std::size_t>(globalMesh->nCells), -1);
        std::size_t k = 0;
        for (std::size_t rank = 0; rank < counts.size(); ++rank)
            for (int i = 0; i < counts[rank]; ++i)
                d->cellProc[static_cast<std::size_t>(all[k++])] = static_cast<label>(rank);
        if (std::find(d->cellProc.begin(), d->cellProc.end(), label(-1)) != d->cellProc.end())
            io::refuse("dynamicMesh",
                       "dynamicRefineFvMesh in a decomposed run: the processors do not cover the "
                       "undecomposed mesh");
        if (movingV2412) d->points0 = gatherEnginePoints(r->points0, d->pointAddr, globalMesh->points.size());
        r->dist = std::move(d);
    }
    if (restart && !io::fileExists(timeMesh + "/pointLevel"))
        io::refuse("dynamicMesh", "restarting dynamicRefineFvMesh from " + startTimeName_ +
                                      "/polyMesh without its pointLevel is not supported");
    // A refined constant/polyMesh (refineHexMesh, or a refined mesh copied
    // there): OpenFOAM reads its levels and refinementHistory and can undo
    // that refinement too. The engine starts from the level-0 mesh rebuilt
    // from them and replays the refinement onto constant/polyMesh.
    const std::string constMesh = case_.dir() + "/constant/polyMesh";
    std::optional<PolyMesh> baseMesh;
    std::vector<label> constPointLevel;
    // A refined constant/polyMesh without a refinementHistory (snappyHexMesh
    // writes only the levels): every starting cell is a root at its level.
    std::vector<label> rootCellLevel, rootPointLevel;
    const bool levelsOnly =
        io::fileExists(constMesh + "/cellLevel") && !io::fileExists(constMesh + "/refinementHistory");
    if (levelsOnly) {
        if (!io::fileExists(constMesh + "/pointLevel"))
            io::refuse("dynamicMesh",
                       "dynamicRefineFvMesh starting from a refined constant/polyMesh needs its pointLevel");
        if (restart || globalMesh)
            io::refuse("dynamicMesh", std::string("dynamicRefineFvMesh starting from a refined constant/polyMesh "
                                                  "without a refinementHistory: ") +
                                          (restart ? "restarts" : "decomposed runs") + " are not supported yet");
        rootCellLevel = io::readSetLabels(constMesh + "/cellLevel");
        rootPointLevel = io::readSetLabels(constMesh + "/pointLevel");
    } else if (io::fileExists(constMesh + "/cellLevel")) {
        if (!io::fileExists(constMesh + "/pointLevel"))
            io::refuse("dynamicMesh",
                       "dynamicRefineFvMesh starting from a refined constant/polyMesh needs its "
                       "pointLevel and refinementHistory");
        for (const Patch& p : startMesh->patches)
            if (p.type.rfind("cyclic", 0) == 0)
                io::refuse("dynamicMesh",
                           "dynamicRefineFvMesh starting from a refined constant/polyMesh with "
                           "coupled patches is not supported yet");
        try {
            const PolyMesh constant = restart ? io::readPolyMesh(constMesh) : PolyMesh{};
            const PolyMesh& refined = restart ? constant : *startMesh;
            constPointLevel = io::readSetLabels(constMesh + "/pointLevel");
            std::vector<label> splitParent, visibleCells;
            readRefinementHistory(constMesh + "/refinementHistory", splitParent, visibleCells);
            baseMesh = refinedBaseMesh(refined, constPointLevel, splitParent, visibleCells);
        } catch (const std::runtime_error& e) {
            io::refuse("dynamicMesh", std::string("dynamicRefineFvMesh: refined constant/polyMesh: ") + e.what());
        }
    }
    try {
        if (levelsOnly)
            r->engine = std::make_unique<DynamicRefinement>(*startMesh, rootCellLevel, rootPointLevel, c);
        else
            r->engine = std::make_unique<DynamicRefinement>(globalMesh ? *globalMesh
                                                            : baseMesh ? *baseMesh
                                                                       : *startMesh,
                                                            c);
        if (baseMesh && !restart) r->engine->hex().restore(*startMesh, constPointLevel);
        if (localEngine) {
            // VELA_REFINER_SERIAL_ORDER=0 (a gate's control): each processor
            // refines in its own face order instead.
            const char* so = std::getenv("VELA_REFINER_SERIAL_ORDER");
            if (io::foundationDialect() && !(so && std::string(so) == "0")) {
                r->serial = std::make_shared<SerialLabels>();
                // (A restart takes the run's labels after the replay below.)
                if (!restart) {
                    r->serial->cell = io::readSetLabels(case_.dataDir() + "/constant/polyMesh/cellProcAddressing");
                    if (static_cast<label>(r->serial->cell.size()) != startMesh->nCells)
                        io::refuse("dynamicMesh",
                                   "refiner in a decomposed run: cellProcAddressing does not match the "
                                   "processor mesh");
                    r->serial->nCells = parallel::sum(static_cast<long long>(r->serial->cell.size()));
                    if (nccDecomposed_) {
                        // The couples' addressing (decomposePar's) and the
                        // serial mesh's patches.
                        SerialLabels& sl = *r->serial;
                        sl.ncc = true;
                        sl.face = nccDecomposed_->faceAddr;
                        sl.flip = nccDecomposed_->faceFlip;
                        sl.point = nccDecomposed_->pointAddr;
                        sl.patches = nccDecomposed_->global.patches;
                        label top = -1;
                        for (label v : sl.point) top = std::max(top, v);
                        long long highest = -1;
                        for (long long t : parallel::allGather(static_cast<long long>(top))) highest = std::max(highest, t);
                        sl.nextPoint = static_cast<label>(highest + 1);
                    }
                }
            }
            r->engine->setParallel(processorRefinement(*r->engine, *startMesh, case_.meshExtras(), r->serial));
            r->local = true;
            // hexRef8's level-0 edge length is the shortest over all
            // processors (returnReduce minOp).
            const scalar e0 = r->engine->hex().level0Edge();
            const scalar eMin = parallel::min(e0 > 0 ? e0 : std::numeric_limits<scalar>::max());
            if (eMin < std::numeric_limits<scalar>::max()) r->engine->hex().setLevel0Edge(eMin);
        }
        if (io::foundationDialect()) {
            const io::MeshExtras& ex = globalMesh && r->dist ? r->dist->globalExtras : case_.meshExtras();
            const PolyMesh& em = r->engine->hex().mesh();
            bool cyclic = false;
            for (const Patch& p : em.patches) cyclic = cyclic || (p.type == "cyclic" && p.size > 0);
            if (cyclic && ex.patches.size() == em.patches.size()) {
                // hexRef8 syncs the new points of coupled faces and edges;
                // polyTopoChange then orders each cyclic pair.
                r->engine->addBeforeRefine([ex](HexRefinement& hex, const std::vector<char>&, std::vector<Vec3>&) {
                    utilities::setCyclicPositionSync13(hex, ex);
                });
                r->engine->addAfterChange([ex](HexRefinement& hex, HexRefinementMap& map) {
                    orderFoundationCyclics(hex, map, ex);
                });
            }
        }
        if (levelsOnly && io::fileExists(constMesh + "/level0Edge"))
            r->engine->hex().setLevel0Edge(io::readDictionary(constMesh + "/level0Edge").get<scalar>("value"));
    } catch (const std::runtime_error& e) {
        io::refuse("dynamicMesh", std::string("dynamicRefineFvMesh: ") + e.what());
    }
    if (const label np = r->engine->hex().nProtected(); np > 0) {
        // As OpenFOAM: the cells that are not hexahedra are never refined,
        // listed in constant/polyMesh/sets/protectedCells.
        log_ << "Detected " << np
             << " cells that are protected from refinement. Writing these to cellSet protectedCells.\n";
        if (r->dist || r->local) {
            // Each processor writes its own cells.
            std::vector<label> local;
            if (r->local) {
                for (label ci = 0; ci < startMesh->nCells; ++ci)
                    if (r->engine->hex().isProtected(ci)) local.push_back(ci);
            }
            for (std::size_t ci = 0; r->dist && ci < r->dist->cellAddr.size(); ++ci)
                if (r->engine->hex().isProtected(r->dist->cellAddr[ci])) local.push_back(static_cast<label>(ci));
            const std::string dir = case_.dataDir() + "/constant/polyMesh/sets";
            fs::create_directories(dir);
            std::ofstream os(dir + "/protectedCells");
            io::WriteOptions ascii = case_.control().writeOptions();
            ascii.binary = false;
            os << io::fileHeader("cellSet", "constant/polyMesh/sets", "protectedCells", ascii);
            os << local.size() << "\n(\n";
            for (label ci : local) os << ci << "\n";
            os << ")\n" << io::fileFooter();
        } else if (parallel::master()) {
            const std::string dir = case_.dir() + "/constant/polyMesh/sets";
            fs::create_directories(dir);
            std::ofstream os(dir + "/protectedCells");
            io::WriteOptions ascii = case_.control().writeOptions();
            ascii.binary = false;
            os << io::fileHeader("cellSet", "constant/polyMesh/sets", "protectedCells", ascii);
            os << np << "\n(\n";
            for (label ci = 0; ci < startMesh->nCells; ++ci) {
                if (r->engine->hex().isProtected(ci)) os << ci << "\n";
            }
            os << ")\n" << io::fileFooter();
        }
    }
    if (restart) {
        // A restart from a refined mesh: OpenFOAM reads <time>/polyMesh (and
        // its refinement levels) and continues refining and unrefining it.
        // The engine replays the refinement of the starting mesh
        // (constant/polyMesh) and takes over the written mesh's numbering;
        // the solver then runs on the written mesh.
        auto overlay = std::make_shared<io::CaseOverlay>();
        overlay->time = io::TimeDir{startTimeValue_, startTimeName_};
        overlay->mesh = io::readPolyMesh(timeMesh, &overlay->extras);
        overlay->fieldDir = case_.dataDir() + "/" + startTimeName_;
        // An OpenFOAM 13/14 mover: the replay runs on the written mesh at
        // its initial points (constant/polyMesh is at the initial points);
        // the engine takes the current points before each refinement.
        PolyMesh replayMesh;
        const bool atPoints0 = moving && meshPoints0_.size() == overlay->mesh.points.size();
        if (atPoints0) {
            replayMesh = overlay->mesh;
            replayMesh.points = meshPoints0_;
        }
        const PolyMesh& replayFrom = atPoints0 ? replayMesh : overlay->mesh;
        // Points added while the mesh moved sit at their parents' points0
        // only to within the motion's interpolation: the replay matches them
        // with looser tolerances (from a twentieth of the smallest edge).
        if (atPoints0) r->engine->hex().setReplayTolerance(scalar(0.05));
        try {
            const std::vector<label> pointLevel = io::readSetLabels(timeMesh + "/pointLevel");
            if (r->dist) {
                // Decomposed: the processor meshes assembled into one.
                PolyMesh target;
                std::vector<label> targetLevel;
                // (OpenFOAM 13/14: their refiner picks faces by their order
                // in the whole mesh; v1912 refines per processor.)
                const bool foundation = io::foundationDialect();
                if (!foundation || !assembleFromAddressing(replayFrom, overlay->extras, pointLevel, *globalMesh,
                                                           timeMesh, *r->dist, target, targetLevel)) {
                    if (foundation)
                        io::notices().approximated(
                            startTimeName_ + "/polyMesh", "velaFaceAddressing",
                            "the restart rebuilds the whole refined mesh from the processor meshes in its own face "
                            "order (the run's order was not written beside them, or no longer fits them): faces "
                            "the refiner picks by their order may differ at the processor boundaries from an "
                            "uninterrupted run");
                    assembleDecomposed(replayFrom, overlay->extras, pointLevel, *globalMesh, *r->dist, target,
                                       targetLevel);
                }
                r->engine->hex().restore(target, targetLevel);
                assembleZones(overlay->extras, *r->dist);
            } else {
                r->engine->restore(replayFrom, pointLevel);
                if (r->serial) {
                    // The run's serial cell labels, written beside its mesh.
                    r->serial->cell = io::readSetLabels(timeMesh + "/velaCellAddressing");
                    if (parallel::any(static_cast<label>(r->serial->cell.size()) != overlay->mesh.nCells))
                        throw std::runtime_error("velaCellAddressing does not match the processor mesh");
                    r->serial->nCells = parallel::sum(static_cast<long long>(r->serial->cell.size()));
                }
            }
        } catch (const std::runtime_error& e) {
            io::refuse("dynamicMesh",
                       "restarting dynamicRefineFvMesh from " + startTimeName_ + "/polyMesh: " + e.what());
        }
        io::setCaseOverlay(overlay);
        polyMesh_ = &case_.readMesh();
        io::setCaseOverlay(nullptr);
        r->meshWritten = true;
    }
    {
        std::random_device rd;
        const fs::path dir =
            fs::temp_directory_path() / ("vela-refine-" + std::to_string(::getpid()) + "-" + std::to_string(rd()));
        fs::create_directories(dir);
        r->snapshotDir = dir.string();
    }
    r->dict = std::move(dict);
    refinement_ = std::move(r);
}

const fv::volScalarField* IncompressibleSolver::refinementField(const std::string& name) const {
    if (!setup_.passive && name == p_->name()) return p_.get();
    if (const fv::volScalarField* f = findExtraScalarField(name)) return f;
    return turbulence_ ? turbulence_->findField(name) : nullptr;
}

scalar IncompressibleSolver::startValue(const std::string& name, scalar value) {
    if (!refinement_) return value;
    return refinement_->startValues.emplace(name, value).first->second;
}

// ---- the update ---------------------------------------------------------------------

bool IncompressibleSolver::refineMesh() {
    if (!refinement_) return false;
    const DynamicRefinementControls& c = refinement_->controls;
    if (c.refineInterval <= 0) return false;
    if (c.foundation) {
        // OpenFOAM.org refines before the time increment, from the second
        // time step of the run on (the time index of the step before).
        const label index = time_->timeIndex() - 1;
        if (index <= 0 || index % c.refineInterval != 0) return false;
    } else if (time_->timeIndex() % c.refineInterval != 0) {
        return false;
    }
    const fv::volScalarField* field = refinementField(c.field);
    if (!field) throw std::runtime_error("dynamicRefineFvMesh: no field " + c.field);
    mem::synchronize();
    std::vector<scalar> values = field->internal().toHost();
    // Only the cells (a decomposed or coupled mesh keeps ghost values after them).
    values.resize(static_cast<std::size_t>(polyMesh_->nCells));
    MeshRefinement::Distribution* dist = refinement_->dist.get();
    std::vector<char> candidates;
    if (dist) {
        // As v1912's decomposed hexRef8: each processor selects from its own
        // cells (a point value is the mean over this processor's cells), the
        // refinement is then made consistent across the processors.
        const std::vector<char> local = DynamicRefinement::refinementCandidates(*polyMesh_, values, c);
        const std::vector<label> cells = parallel::allGathervOf(dist->cellAddr);
        const std::vector<scalar> v = parallel::allGatherv(values);
        const std::vector<char> f = parallel::allGathervOf(local);
        const std::size_t n = dist->cellProc.size();
        values.assign(n, scalar(0));
        candidates.assign(n, 0);
        for (std::size_t i = 0; i < cells.size(); ++i) {
            values[static_cast<std::size_t>(cells[i])] = v[i];
            candidates[static_cast<std::size_t>(cells[i])] = f[i];
        }
    }

    if (!c.cellZone.empty()) {
        // The engine refines the undecomposed mesh: its zone, kept mapped
        // through every change, in a decomposed run.
        const io::MeshExtras& extras = dist ? dist->globalExtras : case_.meshExtras();
        const label nEngineCells = refinement_->engine->hex().mesh().nCells;
        std::vector<char> zc(static_cast<std::size_t>(nEngineCells), 0);
        bool found = false;
        for (const io::Zone& z : extras.cellZones)
            if (z.name == c.cellZone) {
                found = true;
                for (label ci : z.labels) zc[static_cast<std::size_t>(ci)] = 1;
            }
        if (!found) throw std::runtime_error("refiner: cannot find cellZone " + c.cellZone);
        refinement_->engine->setZoneCells(std::move(zc));
    }
    std::vector<std::unique_ptr<PolyMesh>> meshes;
    std::vector<HexRefinementMap> maps;
    std::vector<std::vector<scalar>> oldVolumes;
    // A decomposed moving mesh: the engine's (undecomposed) point values
    // from this processor's, each engine point from a processor holding it.
    const std::size_t nEnginePoints = refinement_->engine->hex().mesh().points.size();
    const auto globalPoints = [&](const std::vector<Vec3>& local, std::vector<Vec3> all) {
        const std::vector<label> at = parallel::allGathervOf(dist->pointAddr);
        const std::vector<Vec3> v = parallel::allGathervOf(local);
        for (std::size_t k = 0; k < at.size(); ++k) all[static_cast<std::size_t>(at[k])] = v[k];
        return all;
    };
    // Point weights of the undecomposed mesh: one or more lists per point
    // (OpenFOAM 14: one per body and the exterior, back to back).
    const auto globalWeights = [&](const std::vector<double>& local) {
        const std::vector<label> at = parallel::allGathervOf(dist->pointAddr);
        const std::size_t nLocal = dist->pointAddr.size();
        const std::size_t nLists = nLocal == 0 ? 0 : local.size() / nLocal;
        if (nLists * nLocal != local.size()) throw std::logic_error("refineMesh: point weights of the wrong size");
        const std::size_t lists = static_cast<std::size_t>(parallel::max(static_cast<scalar>(nLists)));
        const std::size_t nAll = static_cast<std::size_t>(nEnginePoints);
        std::vector<double> all(lists * nAll, 0.0);
        for (std::size_t j = 0; j < lists; ++j) {
            const std::vector<double> mine(
                local.begin() + static_cast<std::ptrdiff_t>(std::min(j, nLists) * nLocal),
                local.begin() + static_cast<std::ptrdiff_t>(std::min(j + 1, nLists) * nLocal));
            const std::vector<double> v = parallel::allGathervOf(mine);
            for (std::size_t k = 0; k < at.size(); ++k) all[j * nAll + static_cast<std::size_t>(at[k])] = v[k];
        }
        return all;
    };
    // A moving mesh is refined at its current points (v2412's
    // dynamicRefineFvMesh with motion solvers: before the motion of this
    // time step).
    const bool movingV2412 = motion_ && motion_->refining();
    if (movingV2412 && dist)
        refinement_->engine->hex().setPoints(
            gatherEnginePoints(polyMesh_->points, dist->pointAddr, refinement_->engine->hex().mesh().points.size()));
    else if (movingV2412)
        refinement_->engine->hex().setPoints(polyMesh_->points);
    else if (motion_)
        refinement_->engine->hex().setPoints(
            dist ? globalPoints(movedMesh_->points, refinement_->engine->hex().mesh().points) : movedMesh_->points);
    meshes.push_back(std::make_unique<PolyMesh>(refinement_->engine->hex().mesh()));
    // ... and its initial points (the motion's points0).
    const std::vector<Vec3> enginePoints0 =
        motion_ && dist ? globalPoints(meshPoints0_, meshes.front()->points) : std::vector<Vec3>{};
    const std::vector<Vec3>& points0Now = dist ? enginePoints0 : meshPoints0_;
    // OpenFOAM 13 refines the disconnected mesh: the poly geometry.
    // (A decomposed run following the serial run: the serial mesh's
    // geometry of the processor faces and the cells next to them.)
    const auto geometry = [serial = refinement_->serial](const PolyMesh& m, std::vector<Vec3>& cc,
                                                         std::vector<Vec3>& fc) {
        MeshGeometry g = serial ? serialPolyGeometry(m, serial->cell) : computePolyGeometry(m);
        cc = std::move(g.cellCentres);
        fc = std::move(g.faceCentres);
    };
    const bool changed = refinement_->engine->update(
        values, geometry,
        [&](const HexRefinementMap& map) {
            oldVolumes.push_back(computeGeometry(*meshes.back()).cellVolumes);
            maps.push_back(map);
            meshes.push_back(std::make_unique<PolyMesh>(refinement_->engine->hex().mesh()));
        },
        log_, dist ? &candidates : nullptr);
    if (!changed) return false;
    if (dist) warnWholeMeshMemory(*refinement_, refinement_->engine->hex().mesh().nCells, log_);
    if (movingV2412) {
        // points0MotionSolver::updateMesh, per change: a kept point keeps
        // its initial point; a new one is its master's initial point plus
        // its offset from the master, scaled by the bounding-box spans of
        // the initial and current points.
        // (A decomposed run maps the engine's points0: OpenFOAM's bounding
        // boxes are global.)
        std::vector<Vec3> p0 = std::move(dist ? dist->points0 : refinement_->points0);
        for (std::size_t i = 0; i < maps.size(); ++i) {
            const HexRefinementMap& m = maps[i];
            const std::vector<Vec3>& pts = meshes[i + 1]->points;
            const auto span = [&](const std::vector<Vec3>& p) {
                Vec3 lo{std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max(),
                        std::numeric_limits<scalar>::max()};
                Vec3 hi{-lo.x, -lo.y, -lo.z};
                for (const Vec3& x : p) {
                    lo = Vec3{std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                    hi = Vec3{std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
                }
                if (refinement_->local) {  // the global boxes, on each processor's own points
                    lo = Vec3{parallel::min(lo.x), parallel::min(lo.y), parallel::min(lo.z)};
                    hi = Vec3{parallel::max(hi.x), parallel::max(hi.y), parallel::max(hi.z)};
                }
                return hi - lo;
            };
            const Vec3 s0 = span(p0), s1 = span(pts);
            const Vec3 scale{s0.x / s1.x, s0.y / s1.y, s0.z / s1.z};
            std::vector<label> reverse(p0.size(), -1);
            for (std::size_t q = 0; q < m.pointMap.size(); ++q)
                if (m.pointMap[q] >= 0 && reverse[static_cast<std::size_t>(m.pointMap[q])] < 0)
                    reverse[static_cast<std::size_t>(m.pointMap[q])] = static_cast<label>(q);
            std::vector<Vec3> n(pts.size());
            for (std::size_t q = 0; q < n.size(); ++q) {
                if (m.pointMap[q] >= 0) {
                    n[q] = p0[static_cast<std::size_t>(m.pointMap[q])];
                    continue;
                }
                const label old = q < m.pointMaster.size() ? m.pointMaster[q] : label(-1);
                if (old < 0) throw std::runtime_error("dynamicRefineFvMesh: a new point without a master point");
                const Vec3 d = pts[q] - pts[static_cast<std::size_t>(reverse[static_cast<std::size_t>(old)])];
                n[q] = p0[static_cast<std::size_t>(old)] + Vec3{scale.x * d.x, scale.y * d.y, scale.z * d.z};
            }
            p0 = std::move(n);
        }
        if (dist)
            dist->points0 = std::move(p0);
        else
            refinement_->points0 = std::move(p0);
    } else if (motion_ && motion_->bodyMotion()) {
        // OpenFOAM's rigidBodyMeshMotion::topoChange (the body's motion of
        // the previous step), and the body state for the rebuilt solver.
        if (!bodyMotion_) throw std::logic_error("refineMesh: a body motion before its first move");
        std::vector<Vec3> p0 = points0Now;
        std::vector<double> w = carriedBodyWeights_;  // empty: the motion's own
        if (dist) w = globalWeights(w.empty() ? bodyMotion_->pointWeights() : w);
        // The point displacements, mapped as OpenFOAM maps pointDisplacement
        // (a new point copies its master's).
        const std::vector<Vec3>& movedNow = meshes.front()->points;
        std::vector<Vec3> disp(p0.size());
        for (std::size_t k = 0; k < disp.size(); ++k) disp[k] = movedNow[k] - p0[k];
        for (std::size_t i = 0; i < maps.size(); ++i) {
            std::vector<Vec3> q;
            std::vector<double> nw;
            if (!bodyMotion_->topoChangePoints0(*meshes[i + 1], maps[i].pointMap, p0, w, q, nw))
                io::refuse("dynamicMesh", "a mover with the refiner topology changer: " + motion_->solver() +
                                              " with more than one moving body is not supported yet");
            p0 = std::move(q);
            w = std::move(nw);
            std::vector<Vec3> nd(maps[i].pointMap.size());
            for (std::size_t k = 0; k < nd.size(); ++k) {
                const label o = maps[i].pointMap[k] >= 0         ? maps[i].pointMap[k]
                                : k < maps[i].pointMaster.size() ? maps[i].pointMaster[k]
                                                                 : -1;
                if (o < 0) throw std::logic_error("refineMesh: a new point without a master");
                nd[k] = disp[static_cast<std::size_t>(o)];
            }
            disp = std::move(nd);
        }
        refinement_->bodyDisplacement = std::move(disp);
        refinement_->points0 = std::move(p0);
        refinement_->bodyWeights = std::move(w);
        refinement_->bodyState = bodyMotion_->state();
        refinement_->bodyStartTime = bodyStartTime_.empty() ? startTimeName_ : bodyStartTime_;
    } else if (motion_) {
        // OpenFOAM's solidBodyMotionSolver::topoChange: a kept point keeps
        // its initial position, a new one takes the inverse of the last
        // motion's transformation (the previous time's) of its position.
        // With a cellZone only the zone's new points are transformed back,
        // the others keep their position (the zone follows the cells).
        const fv::RigidTransform tr = motion_->transformation(time_->value() - time_->deltaT());
        std::vector<Vec3> p0 = points0Now;
        std::vector<char> zoneCell;
        bool partial = motion_->nMovingPoints() != polyMesh_->points.size();
        if (dist) partial = parallel::any(partial);
        if (partial) {
            const std::string& zone = motion_->cellZone();
            zoneCell.assign(static_cast<std::size_t>(meshes.front()->nCells), 0);
            for (const io::Zone& z : (dist ? dist->globalExtras : case_.meshExtras()).cellZones)
                if (z.name == zone)
                    for (label ci : z.labels) zoneCell[static_cast<std::size_t>(ci)] = 1;
        }
        for (std::size_t i = 0; i < maps.size(); ++i) {
            const PolyMesh& nm = *meshes[i + 1];
            const std::vector<Vec3>& np = nm.points;
            std::vector<char> inSet;
            if (!zoneCell.empty()) {
                std::vector<char> next(maps[i].cellMap.size());
                for (std::size_t c = 0; c < next.size(); ++c) {
                    const label src = maps[i].cellMap[c] >= 0 ? maps[i].cellMap[c] : maps[i].cellSources[c][0];
                    next[c] = zoneCell[static_cast<std::size_t>(src)];
                }
                zoneCell = std::move(next);
                inSet.assign(np.size(), 0);
                for (label f = 0; f < nm.nFaces(); ++f) {
                    if (!zoneCell[static_cast<std::size_t>(nm.owner[f])] &&
                        !(f < nm.nInternalFaces() && zoneCell[static_cast<std::size_t>(nm.neighbour[f])]))
                        continue;
                    const label* v = nm.face(f);
                    for (label k = 0; k < nm.faceSize(f); ++k) inSet[static_cast<std::size_t>(v[k])] = 1;
                }
            }
            std::vector<Vec3> q(np.size());
            for (std::size_t k = 0; k < q.size(); ++k) {
                const label o = maps[i].pointMap[k];
                q[k] = o >= 0                      ? p0[static_cast<std::size_t>(o)]
                       : inSet.empty() || inSet[k] ? tr.invApply(np[k])
                                                   : np[k];
            }
            p0 = std::move(q);
        }
        refinement_->points0 = std::move(p0);
    }
    io::MeshExtras localExtras;
    if (!dist && refinement_->serial && refinement_->serial->ncc) {
        // Non-conformal couples: the rebuilt solver stitches this
        // processor's refined mesh with the serial mesh's numbering.
        const SerialLabels& sl = *refinement_->serial;
        PolyMesh patches;
        patches.patches = sl.patches;
        auto ncc = parallel::makeDecomposedNcc(*meshes.back(), std::move(patches), sl.cell, sl.point, sl.face, sl.flip,
                                               "the refined mesh's");
        ncc->carried = true;
        parallel::setActiveDecomposedNcc(std::move(ncc));
    }
    if (dist) {
        // The zones follow the undecomposed mesh; each processor takes its part.
        mapZones(dist->globalExtras, *meshes.front(), maps);
        distributeChange(*polyMesh_, *dist, meshes, maps, oldVolumes, localExtras);
        // The moving mesh's carried point values: this processor's part.
        const auto part = [&](auto& v) {
            if (v.empty()) return;
            std::remove_reference_t<decltype(v)> mine(dist->pointAddr.size());
            for (std::size_t k = 0; k < mine.size(); ++k) mine[k] = v[static_cast<std::size_t>(dist->pointAddr[k])];
            v = std::move(mine);
        };
        if (movingV2412) {
            // (the engine's points0, mapped above)
            refinement_->points0.resize(dist->pointAddr.size());
            for (std::size_t k = 0; k < dist->pointAddr.size(); ++k)
                refinement_->points0[k] = dist->points0[static_cast<std::size_t>(dist->pointAddr[k])];
        } else {
            part(refinement_->points0);
        }
        {
            // One or more lists of the refined undecomposed mesh's points.
            std::vector<double>& w = refinement_->bodyWeights;
            const std::size_t nAll = refinement_->engine->hex().mesh().points.size(), nMine = dist->pointAddr.size();
            const std::size_t lists = nAll == 0 ? 0 : w.size() / nAll;
            std::vector<double> mine(lists * nMine);
            for (std::size_t j = 0; j < lists; ++j)
                for (std::size_t k = 0; k < nMine; ++k)
                    mine[j * nMine + k] = w[j * nAll + static_cast<std::size_t>(dist->pointAddr[k])];
            w = std::move(mine);
        }
        part(refinement_->bodyDisplacement);
        // Non-conformal couples: the rebuilt solver stitches the refined
        // whole mesh (the engine's), with this processor's new addressing.
        if (nccDecomposed_) {
            auto ncc =
                parallel::makeDecomposedNcc(*meshes.back(), refinement_->engine->hex().mesh(), dist->cellAddr,
                                            dist->pointAddr, dist->faceAddr, dist->faceFlip, "the refined mesh's");
            ncc->carried = true;
            parallel::setActiveDecomposedNcc(std::move(ncc));
        }
    }

    // The fields mapped to the new mesh, written for the rebuilt solver
    // (a body motion's point field: remade by the rebuilt motion).
    std::vector<io::FieldData> data = collectFieldData(true);
    if (motion_)
        data.erase(std::remove_if(data.begin(), data.end(),
                                  [](const io::FieldData& f) { return f.className.rfind("point", 0) == 0; }),
                   data.end());
    // OpenFOAM maps every boundary value and evaluates the conditions only
    // when the solver next corrects them, so the snapshot keeps the current
    // values of conditions that do not write one (zeroGradient), and the
    // rebuilt solver restores the mapped values (resume()).
    for (io::FieldData& f : data) {
        if (const fv::volScalarField* sf = ctx_->registry().scalarField(f.name)) {
            fillBoundaryValues(*sf, f);
        } else if (const fv::volVectorField* vf = ctx_->registry().vectorField(f.name)) {
            fillBoundaryValues(*vf, f);
        }
    }
    std::vector<MeshGeometry> newGeometry;
    for (std::size_t i = 0; i < maps.size(); ++i)
        newGeometry.push_back(c.foundation ? computePolyGeometry(*meshes[i + 1]) : computeGeometry(*meshes[i + 1]));
    auto map = [&](io::FieldData& f) {
        for (std::size_t i = 0; i < maps.size(); ++i) {
            const MeshChange ch{meshes[i].get(), meshes[i + 1].get(), &maps[i]};
            mapField(f, ch, oldVolumes[i], &newGeometry[i]);
        }
    };
    if (c.foundation) {
        for (std::size_t i = 0; i < maps.size(); ++i) {
            const MeshChange ch{meshes[i].get(), meshes[i + 1].get(), &maps[i]};
            for (io::FieldData& f : data) mapField(f, ch, oldVolumes[i], &newGeometry[i], true);
            foundationRemapUf(data, ch, newGeometry[i]);
            foundationRemapUf(data, ch, newGeometry[i], "rhoU", "rhoUf");
            // OpenFOAM 13's refiner: every Uf.<group> from U.<group> (the
            // multiphaseEuler phases' face velocities).
            std::vector<std::string> groups;
            for (const io::FieldData& f : data)
                if (f.className == "surfaceVectorField" && f.name.rfind("Uf.", 0) == 0) groups.push_back(f.name.substr(3));
            for (const std::string& gr : groups)
                foundationRemapUf(data, ch, newGeometry[i], ("U." + gr).c_str(), ("Uf." + gr).c_str());
        }
    } else {
        for (io::FieldData& f : data) map(f);
    }
    const std::string& dir = refinement_->snapshotDir;
    {
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(dir, ec)) fs::remove(e.path(), ec);
    }
    io::WriteOptions wo;
    wo.binary = true;
    for (const io::FieldData& f : data) io::writeField(dir + "/" + f.name, f, time_->timeName(), wo);

    auto overlay = std::make_shared<io::CaseOverlay>();
    overlay->time = io::TimeDir{time_->value(), time_->timeName()};
    overlay->mesh = dist ? *meshes.back() : refinement_->engine->hex().mesh();
    overlay->extras = dist ? std::move(localExtras) : case_.meshExtras();
    if (!dist) mapZones(overlay->extras, *meshes.front(), maps);
    overlay->fieldDir = dir;
    refinement_->meshWritten = false;
    refinement_->changed = true;

    auto st = std::make_unique<ResumeState>();
    st->time = std::move(time_);
    st->refinement = refinement_;
    st->overlay = std::move(overlay);
    st->nIterations = nIterations_;
    st->cumulativeContErr = cumulativeContErr_;
    st->unreadScanned = unreadScanned_;
    st->setupSeconds = setupSeconds_;
    st->writeSeconds = writeSeconds_;
    st->cpu0 = cpu0_;
    st->start = start_;
    st->loopStart = loopStart_;
    st->lastMark = lastMark_;
    carryFunctionObjects(*st, map);
    oldTimeLevelNames(st->oldTimeLevels);
    carryCrankNicolson(*st);
    carryOptionStates(*st);
    resumeOut_ = std::move(st);
    return true;
}

std::unique_ptr<ResumeState> IncompressibleSolver::takeResumeState() {
    if (resumeOut_) {
        io::setCaseOverlay(resumeOut_->overlay);
        carriedRefinement() = resumeOut_->refinement;
        carriedLayers() = resumeOut_->layers;
        carriedMeshToMesh() = resumeOut_->meshToMesh;
        carriedAmi() = resumeOut_->amiTopology;
    } else {
        io::setCaseOverlay(nullptr);
        carriedRefinement().reset();
        carriedLayers().reset();
        carriedMeshToMesh().reset();
        carriedAmi().reset();
    }
    return std::move(resumeOut_);
}

namespace {
// OpenFOAM maps the boundary values with the fields and evaluates them only
// when the field is next corrected: the rebuilt solver's fields take the
// mapped values (a zeroGradient face of a merged cell keeps the mean of
// its parts' values, not the merged cell's value).
template <class T>
void restoreBoundaryValues(fv::VolField<T>& f, const io::FieldData& d, const io::FieldData* d0 = nullptr) {
    std::vector<T> b = f.boundary().toHost();
    bool any = false;
    for (label i = 0; i < f.nPatches() && static_cast<std::size_t>(i) < d.patches.size(); ++i) {
        const fv::PatchField<T>& pf = f.patchField(i);
        if (pf.isEmpty() || pf.coupled() || pf.size() == 0 || !d.patches[i].hasValue) continue;
        const std::vector<double> v = d.patchValues(static_cast<std::size_t>(i), static_cast<std::size_t>(pf.size()));
        // A patch the new mesh's stitch filled (a nonConformalError patch,
        // stored with no faces) keeps the values the stitch gave it, as
        // does a stitched patch of the new stitch: no mapped values.
        if (v.size() != static_cast<std::size_t>(pf.size()) * (std::is_same_v<T, scalar> ? 1u : 3u)) continue;
        for (label k = 0; k < pf.size(); ++k) {
            if constexpr (std::is_same_v<T, scalar>) {
                b[pf.boundaryStart() + k] = static_cast<scalar>(v[k]);
            } else {
                b[pf.boundaryStart() + k] = Vec3{static_cast<scalar>(v[3 * k]), static_cast<scalar>(v[3 * k + 1]),
                                                 static_cast<scalar>(v[3 * k + 2])};
            }
        }
        pf.valueMapped();
        any = true;
        // A contact-angle wall keeps its mapped gradient too: OpenFOAM maps
        // the gradient and recomputes it only at the next interface
        // correction, while the rebuilt solver's set-up corrected it on the
        // new mesh (which the gradient limit and snGrad then see).
        if constexpr (std::is_same_v<T, scalar>) {
            const auto* ca = dynamic_cast<const fv::AlphaContactAnglePatchField*>(&pf);
            if (ca && d.patches[i].dict.found("gradient")) {
                const std::vector<double> g =
                    io::readPatchEntry(d.patches[i].dict, "gradient", 1, static_cast<std::size_t>(pf.size()));
                if (g.size() == static_cast<std::size_t>(pf.size())) {
                    std::vector<scalar> gs(g.begin(), g.end());
                    const_cast<fv::AlphaContactAnglePatchField*>(ca)->restoreGradient(gs);
                }
            }
        }
    }
    if (any) f.boundary().assign(b);
    // A decomposed run: OpenFOAM's processor patches keep their mapped
    // values (the cells across, as written) until the field is next
    // evaluated, so the operators before that (grad(p) in the momentum
    // equation) see them rather than the cells across now: a merged cell
    // across the boundary shows its children's old values.
    const fv::FvContext& ctx = f.context();
    const auto& ghostStart = ctx.mesh().couplings().patchGhostStart;
    bool processor = false;
    for (const Patch& p : ctx.patches()) processor = processor || p.type == "processor";
    // OpenFOAM 13 evaluates the processor patches after the change (its
    // decomposed refiner runs match its serial ones).
    if (!processor || io::foundationDialect()) return;
    std::vector<T> x = f.internalToHost();
    x.resize(static_cast<std::size_t>(ctx.nCellsWithGhosts()));
    {
        Array<T> a;
        a.assign(x);
        ctx.fillGhosts(a.data());
        x = a.toHost();
    }
    bool pin = false;
    label first = ctx.nGhosts(), last = 0;
    for (std::size_t i = 0; i < ctx.patches().size() && i < d.patches.size(); ++i) {
        const Patch& p = ctx.patches()[i];
        if (p.type != "processor" || !d.patches[i].hasValue || p.size == 0) continue;
        const std::vector<double> v = d.patchValues(i, static_cast<std::size_t>(p.size));
        const std::size_t g0 = static_cast<std::size_t>(ctx.nCells() + ghostStart[i]);
        for (label k = 0; k < p.size; ++k) {
            if constexpr (std::is_same_v<T, scalar>) {
                x[g0 + k] = static_cast<scalar>(v[k]);
            } else {
                x[g0 + k] = Vec3{static_cast<scalar>(v[3 * k]), static_cast<scalar>(v[3 * k + 1]),
                                 static_cast<scalar>(v[3 * k + 2])};
            }
        }
        first = std::min(first, ghostStart[i]);
        last = std::max(last, ghostStart[i] + p.size);
        pin = true;
    }
    if (pin) {
        ctx.pinGhosts(f.internal().data(), first,
                      std::vector<T>(x.begin() + ctx.nCells() + first, x.begin() + ctx.nCells() + last));
        f.updateGhosts();
        // The old-time level is the mapped field too: OpenFOAM's
        // interpolate(U.oldTime()) in ddtCorr sees the same mapped
        // processor values.
        // With a backward ddt the snapshot carries the old level too
        // (<field>_0): its own mapped processor values, not the current ones.
        if (f.nOldTimes() >= 1 && f.oldTime().size() == ctx.nCellsWithGhosts()) {
            std::vector<T> o = f.oldTime().toHost();
            std::copy(x.begin() + ctx.nCells() + first, x.begin() + ctx.nCells() + last,
                      o.begin() + ctx.nCells() + first);
            for (std::size_t i = 0; d0 && i < ctx.patches().size() && i < d0->patches.size(); ++i) {
                const Patch& p = ctx.patches()[i];
                if (p.type != "processor" || !d0->patches[i].hasValue || p.size == 0) continue;
                const std::vector<double> v = d0->patchValues(i, static_cast<std::size_t>(p.size));
                const std::size_t g0 = static_cast<std::size_t>(ctx.nCells() + ghostStart[i]);
                for (label k = 0; k < p.size; ++k) {
                    if constexpr (std::is_same_v<T, scalar>) {
                        o[g0 + k] = static_cast<scalar>(v[k]);
                    } else {
                        o[g0 + k] = Vec3{static_cast<scalar>(v[3 * k]), static_cast<scalar>(v[3 * k + 1]),
                                         static_cast<scalar>(v[3 * k + 2])};
                    }
                }
            }
            f.oldTimeRef().assign(o);
        }
    }
}

// A decomposed v2412 run: the pending old level read from <field>_0 (the
// rebuilt solver's restart old time, the old-old level of the next step
// with a backward ddt) keeps the mapped processor values written with it,
// as OpenFOAM's mapped U_0 does until it would be evaluated (never): a
// merged cell across the boundary shows its children's old values. The
// old field made from the file would take the cells across instead.
template <class T>
void pinRestartOldGhosts(fv::VolField<T>& f, const io::FieldData& d0) {
    if (!f.hasRestartOldTime() || io::foundationDialect()) return;
    const fv::FvContext& ctx = f.context();
    if (f.restartOldTime().size() < ctx.nCellsWithGhosts()) return;
    const auto& ghostStart = ctx.mesh().couplings().patchGhostStart;
    std::vector<T> o = f.restartOldTime().toHost();
    bool any = false;
    for (std::size_t i = 0; i < ctx.patches().size() && i < d0.patches.size(); ++i) {
        const Patch& p = ctx.patches()[i];
        if (p.type != "processor" || !d0.patches[i].hasValue || p.size == 0) continue;
        const std::vector<double> v = d0.patchValues(i, static_cast<std::size_t>(p.size));
        const std::size_t g0 = static_cast<std::size_t>(ctx.nCells() + ghostStart[i]);
        for (label k = 0; k < p.size; ++k) {
            if constexpr (std::is_same_v<T, scalar>) {
                o[g0 + k] = static_cast<scalar>(v[k]);
            } else {
                o[g0 + k] = Vec3{static_cast<scalar>(v[3 * k]), static_cast<scalar>(v[3 * k + 1]),
                                 static_cast<scalar>(v[3 * k + 2])};
            }
        }
        any = true;
    }
    if (!any) return;
    Array<T> a;
    a.assign(o);
    f.setRestartOldTime(a, f.restartOldTimeBoundary());
}
}  // namespace

void IncompressibleSolver::carryCrankNicolson(ResumeState& st) const {
    const fv::FieldRegistry& reg = ctx_->registry();
    const auto take = [&](const std::string& name, const auto& cn) {
        if (cn.steps <= 0) return;
        ResumeState::CnCounters c;
        c.coef = cn.coef;
        c.offCentre = cn.offCentre;
        c.index = cn.index;
        c.steps = cn.steps;
        c.evaluated = cn.evaluated;
        c.evaluatedOnce = cn.evaluatedOnce;
        c.restarted = cn.restarted;
        st.cnFields[name] = c;
    };
    for (const auto& [name, f] : reg.scalarFields())
        if (f && f->name() == name) take(name, f->crankNicolsonState());
    for (const auto& [name, f] : reg.vectorFields())
        if (f && f->name() == name) take(name, f->crankNicolsonState());
    st.cnCorrCarried = cnCorrSteps_ > 0;
    st.cnCorrIndex = cnCorrIndex_;
    st.cnCorrSteps = cnCorrSteps_;
    st.cnCorrFirstAdvance = cnCorrFirstAdvance_;
    st.cnCorrEvaluated = cnCorrEvaluated_;
    st.cnCorrRestarted = cnCorrRestarted_;
}

void IncompressibleSolver::carryOptionStates(ResumeState& st) const {
    if (!fvOptions_) return;
    for (const auto& o : fvOptions_->options()) {
        std::vector<double> x = o->carriedState();
        if (!x.empty()) st.optionStates[o->name()] = std::move(x);
    }
}

void IncompressibleSolver::adoptOptionStates(const ResumeState& st) {
    if (!fvOptions_) return;
    for (const auto& o : fvOptions_->options()) {
        const auto it = st.optionStates.find(o->name());
        if (it != st.optionStates.end()) o->adoptState(it->second);
    }
}

void IncompressibleSolver::adoptCrankNicolson(const ResumeState& st) {
    const fv::FieldRegistry& reg = ctx_->registry();
    const auto put = [&](auto& cn, const ResumeState::CnCounters& c) {
        cn.coef = c.coef;
        cn.offCentre = c.offCentre;
        // The rebuilt fields count time indices afresh: the step being
        // started advances ddt0 at its first use, as in the replaced solver.
        cn.index = -1;
        cn.steps = c.steps;
        cn.evaluated = -1;
        cn.evaluatedOnce = c.evaluatedOnce;
        cn.restarted = c.restarted;
    };
    for (const auto& [name, c] : st.cnFields) {
        if (const fv::volScalarField* f = reg.scalarField(name); f && f->crankNicolsonState().ddt0.size() > 0) {
            put(const_cast<fv::volScalarField&>(*f).crankNicolsonState(), c);
        } else if (const fv::volVectorField* v = reg.vectorField(name); v && v->crankNicolsonState().ddt0.size() > 0) {
            put(const_cast<fv::volVectorField&>(*v).crankNicolsonState(), c);
        }
    }
    if (st.cnCorrCarried && cnCorrSteps_ > 0) {
        cnCorrIndex_ = -1;
        cnCorrSteps_ = st.cnCorrSteps;
        cnCorrFirstAdvance_ = st.cnCorrFirstAdvance;
        cnCorrEvaluated_ = -1;
        cnCorrRestarted_ = st.cnCorrRestarted;
    }
}

void IncompressibleSolver::resume(std::unique_ptr<ResumeState> st) {
    time_ = std::move(st->time);
    nIterations_ = st->nIterations;
    cumulativeContErr_ = st->cumulativeContErr;
    unreadScanned_ = st->unreadScanned;
    setupSeconds_ = st->setupSeconds;
    writeSeconds_ = st->writeSeconds;
    cpu0_ = st->cpu0;
    start_ = st->start;
    loopStart_ = st->loopStart;
    lastMark_ = st->lastMark;
    ctx_->registry().setTime(time_->value());
    ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
    adoptFunctionObjects(*st);
    resuming_ = true;
    topoChanged_ = true;
    for (const auto& e : fs::directory_iterator(st->overlay->fieldDir)) {
        const std::string name = e.path().filename().string();
        const fv::FieldRegistry& reg = ctx_->registry();
        if (const fv::volScalarField* f = reg.scalarField(name)) {
            const bool old = case_.hasField(name + "_0", time_->timeName());
            const io::FieldData d0 = old ? case_.readField(name + "_0", time_->timeName()) : io::FieldData();
            restoreBoundaryValues(const_cast<fv::volScalarField&>(*f), case_.readField(name, time_->timeName()),
                                  old ? &d0 : nullptr);
        } else if (const fv::volVectorField* v = reg.vectorField(name)) {
            const bool old = case_.hasField(name + "_0", time_->timeName());
            const io::FieldData d0 = old ? case_.readField(name + "_0", time_->timeName()) : io::FieldData();
            restoreBoundaryValues(const_cast<fv::volVectorField&>(*v), case_.readField(name, time_->timeName()),
                                  old ? &d0 : nullptr);
        }
    }
    restoreMappedWallValues(st->mappedWalls);
    restoreOldTimeLevels(st->oldTimeLevels);
    // The rebuilt solver starts no function objects, so read the mapped
    // old levels (<field>_0 of every field with a backward ddt, the
    // turbulence fields too) and Crank-Nicolson ddt0 values here, as a
    // restart does; then keep the replaced solver's counters.
    readRestartOldTimes();
    for (const auto& e : fs::directory_iterator(st->overlay->fieldDir)) {
        const std::string name = e.path().filename().string();
        if (!case_.hasField(name + "_0", time_->timeName())) continue;
        const fv::FieldRegistry& reg = ctx_->registry();
        if (const fv::volScalarField* f = reg.scalarField(name); f && f->name() == name) {
            pinRestartOldGhosts(const_cast<fv::volScalarField&>(*f), case_.readField(name + "_0", time_->timeName()));
        } else if (const fv::volVectorField* v = reg.vectorField(name); v && v->name() == name) {
            pinRestartOldGhosts(const_cast<fv::volVectorField&>(*v), case_.readField(name + "_0", time_->timeName()));
        }
    }
    adoptCrankNicolson(*st);
    adoptOptionStates(*st);
    restoreSolverState(st->solverState);
    // (A compressible solver made rhoUf from the mapped rhoU.)
    if (st->meshToMesh && !compressible_ && Uf_.size() == ctx_->view().m.nFaces) {
        // OpenFOAM 13's meshToMesh: Uf is the interpolate of the mapped U
        // (its mapped boundary values).
        const fv::FvView v = ctx_->view();
        const auto Ui = fv::fvc::interpolate(*U_);
        const Vec3* ui = Ui.values().data();
        Vec3* uf = Uf_.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { uf[f] = v.active(f) != 0 ? ui[f] : Vec3{}; });
        UfOld_ = Uf_.clone();
    }
    // OpenFOAM 13/14's refiner: the stitcher reconnects the changed mesh
    // (fvMeshStitcher::postUnconformVolFields), so the face velocity of every
    // stitched and error face is the interpolate of the mapped U, not its
    // value before the change. (A moving mesh does this after its move.)
    if (!st->meshToMesh && io::foundationDialect() && Uf_.size() == ctx_->view().m.nFaces &&
        std::getenv("VELA_REFINER_STITCHED_UF") == nullptr) {
        const NonConformalStitchLayout L = nonConformalStitchLayout(*mesh_);
        if (!L.sides.empty() || !L.origs.empty()) stitchedFaceVelocity(L, false);
    }
    if (amiTopo_ && !amiTopo_->V0.empty()) {
        mesh_->presetTopoChangeOldVolumes(std::move(amiTopo_->V0), std::move(amiTopo_->V00));
        amiTopo_->V0.clear();
        amiTopo_->V00.clear();
    }
}

bool IncompressibleSolver::foundationPredictorsFinal(bool correctedPhi) {
    return !correctedPhi || !io::foundationDialect() || std::getenv("VELA_CORRECTPHI_FINAL_PREDICTORS") != nullptr;
}

void IncompressibleSolver::correctPhiTopoChange() {
    const fv::FvView v = ctx_->view();
    const Vec3* uf = Uf_.data();
    scalar* ph = phi_->values().data();
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf[f]) : scalar(0); });
    U_->correctFixedValueBoundaries();
    // OpenFOAM 13/14: correctUphiBCs evaluates U's conditions, and an
    // MRFnoSlip patch then holds the zone's Omega x r (the rebuilt U has
    // not had the zone's wall velocity applied yet).
    if (foundationDynamicMrfMotion()) mrf_->correctBoundaryVelocity(*U_);
    correctPhiAfterMotion();
    // OpenFOAM 13/14 (motionCorrector): then the flux relative to the MRF
    // zones (Uf is the absolute face velocity).
    if (foundationDynamicMrfMotion()) mrf_->makeRelative(*phi_);
}

// ---- output -------------------------------------------------------------------------

namespace {
void writeLabelList(const std::string& path, const std::string& location, const std::string& object,
                    const std::vector<label>& values, const io::WriteOptions& opts) {
    std::ofstream os(path);
    io::WriteOptions ascii = opts;
    ascii.binary = false;
    os << io::fileHeader("labelList", location, object, ascii);
    if (!io::foundationDialect()) {
        // OpenFOAM v1912/v2412: N{v} when uniform, N(...) when short.
        std::string s;
        utilities::appendFoamLabelList(s, values, false);
        os << s << io::fileFooter();
        return;
    }
    os << values.size() << "\n(\n";
    for (label v : values) os << v << "\n";
    os << ")\n" << io::fileFooter();
}
}  // namespace

void IncompressibleSolver::writeRefinedMesh() const {
    if (!refinement_) return;
    const std::string tname = time_->timeName();
    const std::string tdir = case_.dataDir() + "/" + tname;
    const HexRefinement& hex = refinement_->engine->hex();
    const io::WriteOptions opts = case_.control().writeOptions();
    // A decomposed run writes this processor's part (processor<N>/<time>).
    const MeshRefinement::Distribution* dist = refinement_->dist.get();
    auto local = [&](const std::vector<label>& v, const std::vector<label>* addr) {
        if (!dist) return v;
        std::vector<label> out;
        for (label i : *addr) out.push_back(v[static_cast<std::size_t>(i)]);
        return out;
    };
    const std::vector<label> cellLevel = local(hex.cellLevel(), dist ? &dist->cellAddr : nullptr);
    // OpenFOAM (v1912, v2412) writes the whole mesh, its zones and hexRef8
    // data at every write time once the topology has changed in the run.
    const bool esi = !io::foundationDialect();
    if (!refinement_->meshWritten || (esi && refinement_->changed)) {
        // (A moving mesh: at its current points.)
        io::writePolyMesh(dist || motion_ ? *polyMesh_ : hex.mesh(), tdir + "/polyMesh", opts, &case_.meshExtras(),
                          tname + "/polyMesh");
        if (esi) {
            const io::MeshExtras& ex = case_.meshExtras();
            const std::string loc = tname + "/polyMesh";
            if (ex.cellZones.empty())
                io::writeZones({}, tdir + "/polyMesh/cellZones", "regIOobject", "cellLabels", opts, loc, false);
            if (ex.faceZones.empty())
                io::writeZones({}, tdir + "/polyMesh/faceZones", "regIOobject", "faceLabels", opts, loc, false);
            if (ex.pointZones.empty())
                io::writeZones({}, tdir + "/polyMesh/pointZones", "regIOobject", "pointLabels", opts, loc, false);
        }
        writeLabelList(tdir + "/polyMesh/cellLevel", tname + "/polyMesh", "cellLevel", cellLevel, opts);
        writeLabelList(tdir + "/polyMesh/pointLevel", tname + "/polyMesh", "pointLevel",
                       local(hex.pointLevel(), dist ? &dist->pointAddr : nullptr), opts);
        if (!dist && refinement_->serial) {
            // Per processor (processorRefinement): its cells' serial labels,
            // so that a restart keeps refining in the serial order.
            writeLabelList(tdir + "/polyMesh/velaCellAddressing", tname + "/polyMesh", "velaCellAddressing",
                           refinement_->serial->cell, opts);
        }
        if (dist && io::foundationDialect()) {
            // This processor's part of the whole mesh, so that a restart
            // rebuilds the whole mesh in this order (assembleFromAddressing).
            std::vector<label> faces(dist->faceAddr.size());
            for (std::size_t f = 0; f < faces.size(); ++f)
                faces[f] = dist->faceFlip[f] ? -(dist->faceAddr[f] + 1) : dist->faceAddr[f] + 1;
            writeLabelList(tdir + "/polyMesh/velaCellAddressing", tname + "/polyMesh", "velaCellAddressing",
                           dist->cellAddr, opts);
            writeLabelList(tdir + "/polyMesh/velaPointAddressing", tname + "/polyMesh", "velaPointAddressing",
                           dist->pointAddr, opts);
            writeLabelList(tdir + "/polyMesh/velaFaceAddressing", tname + "/polyMesh", "velaFaceAddressing",
                           faces, opts);
        }
        // refinementHistory and level0Edge, so that OpenFOAM can restart
        // from this mesh too.
        {
            std::vector<std::pair<label, std::vector<label>>> splitCells;
            std::vector<label> visible;
            hex.refinementHistory(splitCells, visible, esi);
            std::ostringstream os;
            io::WriteOptions ascii = opts;
            ascii.binary = false;
            os << io::fileHeader("refinementHistory", tname + "/polyMesh", "refinementHistory", ascii);
            if (esi) {
                // OpenFOAM's history of this mesh (a processor's: the clone
                // of the whole mesh's history), compacted as it writes it.
                utilities::RefinementHistory h;
                for (auto& [parent, children] : splitCells) {
                    h.parent.push_back(parent);
                    h.added.push_back(std::move(children));
                }
                h.visible = std::move(visible);
                std::vector<label> cells = dist ? dist->cellAddr : std::vector<label>();
                if (!dist)
                    for (std::size_t c = 0; c < h.visible.size(); ++c) cells.push_back(static_cast<label>(c));
                os << utilities::refinementHistoryText(
                          utilities::cloneRefinementHistory(h, cells, "dynamicRefineFvMesh"), false)
                   << io::fileFooter();
            } else {
                visible = local(visible, dist ? &dist->cellAddr : nullptr);
                os << "// splitCells\n\n" << splitCells.size() << "\n(\n";
                for (const auto& [parent, children] : splitCells) {
                    os << parent << " " << children.size() << "(";
                    for (std::size_t k = 0; k < children.size(); ++k) os << (k ? " " : "") << children[k];
                    os << ")\n";
                }
                os << ")\n\n// visibleCells\n\n" << visible.size() << "\n(\n";
                for (label v : visible) os << v << "\n";
                os << ")\n" << io::fileFooter();
            }
            std::ofstream(tdir + "/polyMesh/refinementHistory") << os.str();
            std::ostringstream ls;
            ls << io::fileHeader(io::level0EdgeClass(), tname + "/polyMesh", "level0Edge", ascii);
            ls.precision(case_.control().writePrecision);  // as OpenFOAM
            ls << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << hex.level0Edge() << ";\n"
               << (esi ? "\n" : "") << io::fileFooter();
            std::ofstream(tdir + "/polyMesh/level0Edge") << ls.str();
            // OpenFOAM 13 keeps level0Edge as a global object: a decomposed
            // run writes it once, in the case's own time directory (OpenFOAM
            // 14's is local to each processor). The processor's copy stays
            // for Vela's restarts.
            if (io::foundationDialect() && io::foundationVersion() < 14 && case_.dir() != case_.dataDir() &&
                parallel::master()) {
                std::filesystem::create_directories(case_.dir() + "/" + tname + "/polyMesh");
                std::ofstream(case_.dir() + "/" + tname + "/polyMesh/level0Edge") << ls.str();
            }
        }
        refinement_->meshWritten = true;
    }
    // The motion's initial points, mapped through the refinements (v2412
    // writes them with the mesh).
    if (!refinement_->points0.empty())
        io::writePoints(refinement_->points0, tdir + "/polyMesh", tname + "/polyMesh", opts, "points0");
    if (refinement_->controls.dumpLevel) {
        // dumpLevel: the refinement level as a cell field.
        fv::volScalarField level(*ctx_, "cellLevel", scalar(0), "calculated");
        std::vector<scalar> lv(cellLevel.begin(), cellLevel.end());
        level.setInternal(lv);
        io::writeField(tdir + "/cellLevel", toFieldData(level, dimensions(0, 0, 0), "calculated"), tname, opts);
    }
}

// ---- layer addition/removal (dynamicMotionSolverTopoFvMesh) ---------------------------

namespace {

// The points of a patch in OpenFOAM's order (first appearance in its faces).
std::vector<label> patchPointList(const PolyMesh& m, const Patch& p) {
    std::vector<label> out;
    std::unordered_map<label, char> seen;
    for (label f = p.start; f < p.start + p.size; ++f)
        for (label k = 0; k < m.faceSize(f); ++k)
            if (seen.emplace(m.face(f)[k], 1).second) out.push_back(m.face(f)[k]);
    return out;
}

// A point field through a layer change: a point takes its source point's
// value (a new layer point: its pair's); non-uniform patch values follow
// their points.
void mapPointField(io::FieldData& f, const PolyMesh& om, const PolyMesh& nm, const std::vector<label>& source) {
    const int n = f.nComponents;
    if (!f.internalUniform) {
        std::vector<double> out(source.size() * static_cast<std::size_t>(n));
        for (std::size_t q = 0; q < source.size(); ++q)
            for (int k = 0; k < n; ++k) out[q * n + k] = f.internal[static_cast<std::size_t>(source[q]) * n + k];
        f.internal = std::move(out);
    }
    for (std::size_t pi = 0; pi < nm.patches.size() && pi < f.patches.size(); ++pi) {
        io::PatchFieldData& pd = f.patches[pi];
        if (!pd.hasValue || pd.valueUniform) continue;
        const std::vector<label> op = patchPointList(om, om.patches[pi]);
        const std::vector<label> np = patchPointList(nm, nm.patches[pi]);
        std::unordered_map<label, std::size_t> at;
        for (std::size_t k = 0; k < op.size(); ++k) at.emplace(op[k], k);
        std::vector<double> v(np.size() * static_cast<std::size_t>(n), 0.0);
        for (std::size_t k = 0; k < np.size(); ++k) {
            const label src = source[static_cast<std::size_t>(np[k])];
            auto it = at.find(src);
            for (int c = 0; c < n; ++c) {
                v[k * n + c] = it != at.end()
                                   ? pd.value[it->second * n + c]
                                   : (f.internalUniform ? 0.0 : f.internal[static_cast<std::size_t>(np[k]) * n + c]);
            }
        }
        pd.value = std::move(v);
    }
}

}  // namespace

void IncompressibleSolver::createLayerTopology() {
    if (io::caseOverlay() && carriedLayers()) {
        layers_ = carriedLayers();
        meshPoints0_ = layers_->points0;
        return;
    }
    if (!setup_.layerChanges) {
        io::refuse("dynamicMesh",
                   "dynamicMotionSolverTopoFvMesh (layer addition/removal) works in pimpleFoam and "
                   "compressibleInterDyMFoam only so far");
    }
    if (motion_->solver() != "displacementLayeredMotion") {
        io::refuse("dynamicMesh", "dynamicMotionSolverTopoFvMesh with the " + motion_->solver() +
                                      " motion solver is not supported yet (displacementLayeredMotion is)");
    }
    std::string file = case_.meshDir() + "/meshModifiers";
    if (!io::fileExists(file)) file = case_.dataDir() + "/constant/polyMesh/meshModifiers";
    auto l = std::make_shared<LayerTopology>();
    if (io::fileExists(file)) {
        l->engine = LayerAdditionRemoval::read(file);
    } else {
        // No modifiers: v1912 then moves the mesh only.
        io::notices().ignored("constant/dynamicMeshDict", "dynamicFvMesh",
                              "dynamicMotionSolverTopoFvMesh without constant/polyMesh/meshModifiers: the mesh "
                              "moves, its topology never changes");
    }
    {
        std::random_device rd;
        const fs::path dir =
            fs::temp_directory_path() / ("vela-layers-" + std::to_string(::getpid()) + "-" + std::to_string(rd()));
        fs::create_directories(dir);
        l->snapshotDir = dir.string();
    }
    // A restart from a changed mesh: its initial points as written.
    const std::string p0 = case_.dataDir() + "/" + startTimeName_ + "/polyMesh/points0";
    if (io::fileExists(p0)) {
        meshPoints0_ = io::readPoints(p0);
        l->changed = true;
        if (meshPoints0_.size() != polyMesh_->points.size())
            throw std::runtime_error(p0 + ": " + std::to_string(meshPoints0_.size()) + " points, the mesh has " +
                                     std::to_string(polyMesh_->points.size()));
    }
    layers_ = std::move(l);
}

bool IncompressibleSolver::changeLayerTopology() {
    if (!layers_ || !layers_->engine) return false;
    std::vector<LayerAdditionRemoval::Change> changes = layers_->engine->update(*movedMesh_, case_.meshExtras(), log_);
    if (changes.empty()) return false;

    // The motion solver's point field as the step starts, re-read by the
    // rebuilt solver: taken before the motion below, which advances state
    // kept in point conditions (a sixDoFRigidBodyDisplacement body moves
    // once per time step, in the rebuilt solver's step).
    std::vector<io::FieldData> pointData;
    for (io::FieldData& f : laplacianMotion_->writeData())
        if (f.className.rfind("point", 0) == 0) pointData.push_back(std::move(f));

    // The motion solver's displacement at the new time on the current mesh
    // (v1912 solves for it to map points0): a new point's initial position
    // is its position less its pair's displacement, so that it stays put in
    // this time step.
    std::vector<Vec3> disp;
    {
        const MotionSolveServices services = motionServices(false);
        const std::vector<Vec3> pNew =
            laplacianMotion_->newPoints(*movedMesh_, time_->value(), time_->deltaT(), schemes_, false, services);
        disp.resize(pNew.size());
        for (std::size_t i = 0; i < pNew.size(); ++i) disp[i] = pNew[i] - meshPoints0_[i];
    }
    std::vector<Vec3> points0 = meshPoints0_;
    for (const LayerAdditionRemoval::Change& ch : changes) {
        std::vector<Vec3> p0(ch.mesh.points.size()), d(ch.mesh.points.size());
        for (std::size_t q = 0; q < p0.size(); ++q) {
            const auto src = static_cast<std::size_t>(ch.pointSource[q]);
            d[q] = disp[src];
            p0[q] = ch.map.pointMap[q] >= 0 ? points0[src] : ch.mesh.points[q] - disp[src];
        }
        points0 = std::move(p0);
        disp = std::move(d);
    }

    std::vector<io::FieldData> data = collectFieldData(true);
    data.insert(data.end(), std::make_move_iterator(pointData.begin()), std::make_move_iterator(pointData.end()));
    for (io::FieldData& f : data) {
        if (const fv::volScalarField* sf = ctx_->registry().scalarField(f.name)) {
            fillBoundaryValues(*sf, f);
        } else if (const fv::volVectorField* vf = ctx_->registry().vectorField(f.name)) {
            fillBoundaryValues(*vf, f);
        }
    }
    std::vector<std::vector<scalar>> oldVolumes;
    std::vector<MeshGeometry> newGeometry;
    for (std::size_t i = 0; i < changes.size(); ++i) {
        oldVolumes.push_back(computeGeometry(i == 0 ? *movedMesh_ : changes[i - 1].mesh).cellVolumes);
        newGeometry.push_back(computeGeometry(changes[i].mesh));
    }
    auto map = [&](io::FieldData& f) {
        for (std::size_t i = 0; i < changes.size(); ++i) {
            const PolyMesh& om = i == 0 ? *movedMesh_ : changes[i - 1].mesh;
            if (f.className.rfind("point", 0) == 0) {
                mapPointField(f, om, changes[i].mesh, changes[i].pointSource);
                continue;
            }
            const MeshChange ch{&om, &changes[i].mesh, &changes[i].map};
            mapField(f, ch, oldVolumes[i], &newGeometry[i]);
        }
    };
    for (io::FieldData& f : data) map(f);
    const std::string& dir = layers_->snapshotDir;
    {
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(dir, ec)) fs::remove(e.path(), ec);
    }
    io::WriteOptions wo;
    wo.binary = true;
    for (const io::FieldData& f : data) io::writeField(dir + "/" + f.name, f, time_->timeName(), wo);

    auto overlay = std::make_shared<io::CaseOverlay>();
    overlay->time = io::TimeDir{time_->value(), time_->timeName()};
    overlay->mesh = changes.back().mesh;
    overlay->extras = changes.back().extras;
    overlay->fieldDir = dir;
    layers_->points0 = std::move(points0);
    layers_->changed = true;

    auto st = std::make_unique<ResumeState>();
    st->time = std::move(time_);
    st->layers = layers_;
    st->overlay = std::move(overlay);
    st->nIterations = nIterations_;
    st->cumulativeContErr = cumulativeContErr_;
    st->unreadScanned = unreadScanned_;
    st->setupSeconds = setupSeconds_;
    st->writeSeconds = writeSeconds_;
    st->cpu0 = cpu0_;
    st->start = start_;
    st->loopStart = loopStart_;
    st->lastMark = lastMark_;
    carryFunctionObjects(*st, map);
    oldTimeLevelNames(st->oldTimeLevels);
    carryCrankNicolson(*st);
    carryOptionStates(*st);
    resumeOut_ = std::move(st);
    return true;
}

void IncompressibleSolver::writeLayerMesh() const {
    if (!layers_ || !layers_->changed) return;
    const std::string tname = time_->timeName();
    const std::string tdir = case_.dataDir() + "/" + tname;
    const io::WriteOptions opts = case_.control().writeOptions();
    io::writePolyMesh(*movedMesh_, tdir + "/polyMesh", opts, &case_.meshExtras(), tname + "/polyMesh");
    io::writePoints(layers_->points0, tdir + "/polyMesh", tname + "/polyMesh", opts, "points0");
    layers_->engine->write(tdir + "/polyMesh", tname + "/polyMesh", opts);
}

// ---- split cyclicAMI faces (v2412 dynamicMotionSolverFvMeshAMI) -------------------------

void IncompressibleSolver::createAmiTopology() {
    if (io::caseOverlay() && carriedAmi()) {
        amiTopo_ = carriedAmi();
        meshPoints0_ = amiTopo_->points0;
        // The motion from the reference points (the overlay mesh is at the
        // current ones).
        PolyMesh ref = *polyMesh_;
        ref.points = amiTopo_->points0;
        motion_ = fv::MeshMotion::New(case_.dir(), ref, case_.meshExtras());
        return;
    }
    if (!setup_.layerChanges) io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI works in pimpleFoam only so far");
    if (!io::v2412Dialect())
        io::refuse("dynamicMesh",
                   "dynamicMotionSolverFvMeshAMI is an OpenFOAM v2412 mesh: give the case a v2412 "
                   "banner (or a v2412 controlDict)");
    if (!motion_->solidBody() || motion_->list() || motion_->multi() || motion_->bodyMotion())
        io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI with the " + motion_->solver() +
                                      " motion solver is not supported yet (solidBody is)");
    for (const io::Zone& z : case_.meshExtras().faceZones)
        if (!z.labels.empty())
            io::refuse("dynamicMesh",
                       "dynamicMotionSolverFvMeshAMI with face zones (" + z.name + ") is not supported yet");
    auto a = std::make_shared<AmiTopology>();
    a->base = *polyMesh_;
    for (label pi = 0; pi < static_cast<label>(a->base.patches.size()); ++pi) {
        const Patch& p = a->base.patches[static_cast<std::size_t>(pi)];
        if (p.type == "cyclicACMI" || p.type == "cyclicPeriodicAMI")
            io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI with " + p.type + " patches is not supported yet");
        if (p.type != "cyclicAMI") continue;
        if (!p.coupling.amiPartner.empty())
            io::refuse("dynamicMesh", "patch " + p.name +
                                          ": a mesh written with createAMIFaces (a restart of a "
                                          "dynamicMotionSolverFvMeshAMI run) is not supported yet");
        if (p.coupling.transform == "rotational" || p.coupling.transform == "translational")
            io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI with a " + p.coupling.transform +
                                          " cyclicAMI is not supported yet");
        if (p.coupling.lowWeightCorrection > 0)
            io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI with lowWeightCorrection is not supported yet");
        label ni = -1;
        for (label q = 0; q < static_cast<label>(a->base.patches.size()); ++q)
            if (a->base.patches[static_cast<std::size_t>(q)].name == p.coupling.neighbourPatch) ni = q;
        if (ni < pi) continue;
        if (a->src >= 0)
            io::refuse("dynamicMesh",
                       "dynamicMotionSolverFvMeshAMI with more than one cyclicAMI pair is not "
                       "supported yet");
        a->src = pi;
        a->tgt = ni;
    }
    if (a->src < 0) {
        // No cyclicAMI: v2412 moves the mesh only.
        return;
    }
    a->points0 = polyMesh_->points;
    if (parallel::active()) {
        const std::string f = case_.dataDir() + "/constant/polyMesh/faceProcAddressing";
        const bool have = io::fileExists(f);
        if (!parallel::any(!have)) {
            const std::vector<label> addr = io::readSetLabels(f);
            const Patch& sp = a->base.patches[static_cast<std::size_t>(a->src)];
            const Patch& tp = a->base.patches[static_cast<std::size_t>(a->tgt)];
            if (static_cast<label>(addr.size()) == a->base.nFaces()) {
                for (label i = 0; i < sp.size; ++i) a->globalSrc.push_back(std::abs(addr[sp.start + i]) - 1);
                for (label i = 0; i < tp.size; ++i) a->globalTgt.push_back(std::abs(addr[tp.start + i]) - 1);
            }
        }
        if (parallel::any(a->globalSrc.size() !=
                              static_cast<std::size_t>(a->base.patches[static_cast<std::size_t>(a->src)].size) ||
                          a->globalTgt.size() !=
                              static_cast<std::size_t>(a->base.patches[static_cast<std::size_t>(a->tgt)].size))) {
            a->globalSrc.clear();
            a->globalTgt.clear();
        }
    }
    {
        std::random_device rd;
        const fs::path dir =
            fs::temp_directory_path() / ("vela-ami-" + std::to_string(::getpid()) + "-" + std::to_string(rd()));
        fs::create_directories(dir);
        a->snapshotDir = dir.string();
    }
    amiTopo_ = std::move(a);
}

bool IncompressibleSolver::changeAmiTopology() {
    if (!amiTopo_) return false;
    AmiTopology& a = *amiTopo_;
    const PolyMesh& om = *movedMesh_;  // the current mesh (split by the last update, or the original)
    // The AMI of the original faces at the new points (cyclicAMIPolyPatch::
    // setTopology: resetAMI(topoChange.points())).
    PolyMesh bNew = a.base;
    bNew.points = motion_->points(time_->value());
    const MeshGeometry gNew = computeGeometry(bNew);
    const bool distributedAmi = parallel::active();
    const Patch& sp = a.base.patches[static_cast<std::size_t>(a.src)];
    const Patch& tp = a.base.patches[static_cast<std::size_t>(a.tgt)];
    label nS = 0, nT = 0;
    std::vector<label> srcMaster, tgtMaster;  // per added face, the original face
    std::vector<label> srcPartner, tgtPartner;
    std::vector<Vec3> srcArea, tgtArea;
    if (!distributedAmi) {
        const AmiAddressing sa = amiAddressing(bNew, gNew, a.src);
        const AmiAddressing ta = amiAddressing(bNew, gNew, a.tgt);
        // The new mesh at the current points: the original faces, then per
        // source face a copy for each target face after its first (and the
        // same on the target side), as polyTopoChange orders them.
        PolyMesh bOld = a.base;
        bOld.points = om.points;
        const MeshGeometry gOld = computeGeometry(bOld);
        nS = sp.size;
        nT = tp.size;
        std::vector<std::vector<label>> srcIds(static_cast<std::size_t>(nS)), tgtIds(static_cast<std::size_t>(nT));
        for (label s = 0; s < nS; ++s) {
            const label n = sa.offsets[s + 1] - sa.offsets[s];
            if (n == 0)
                io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI: face " + std::to_string(s) + " of " + sp.name +
                                              " overlaps nothing (v2412 shrinks it to zero area): not supported yet");
            srcIds[static_cast<std::size_t>(s)].push_back(s);
            for (label k = 1; k < n; ++k) {
                srcIds[static_cast<std::size_t>(s)].push_back(nS + static_cast<label>(srcMaster.size()));
                srcMaster.push_back(s);
            }
        }
        for (label t = 0; t < nT; ++t) {
            const label n = ta.offsets[t + 1] - ta.offsets[t];
            if (n == 0)
                io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI: face " + std::to_string(t) + " of " + tp.name +
                                              " overlaps nothing (v2412 shrinks it to zero area): not supported yet");
            tgtIds[static_cast<std::size_t>(t)].push_back(t);
            for (label k = 1; k < n; ++k) {
                tgtIds[static_cast<std::size_t>(t)].push_back(nT + static_cast<label>(tgtMaster.size()));
                tgtMaster.push_back(t);
            }
        }
        const label nS1 = nS + static_cast<label>(srcMaster.size()), nT1 = nT + static_cast<label>(tgtMaster.size());
        // cyclicAMIPolyPatch::setAMIFaces: each (source, target) overlap pairs
        // a source face with a target face; the source face's area is its
        // original's (at the current points) times the weight, the target's
        // the opposite.
        srcPartner.assign(static_cast<std::size_t>(nS1), -1);
        tgtPartner.assign(static_cast<std::size_t>(nT1), -1);
        srcArea.assign(static_cast<std::size_t>(nS1), Vec3{});
        tgtArea.assign(static_cast<std::size_t>(nT1), Vec3{});
        for (label s = 0; s < nS; ++s) {
            const Vec3 A = gOld.faceAreas[sp.start + s];
            for (label k = 0; k < sa.offsets[s + 1] - sa.offsets[s]; ++k) {
                const label t = sa.faces[sa.offsets[s] + k];
                label kt = -1;
                for (label q = ta.offsets[t]; q < ta.offsets[t + 1]; ++q)
                    if (ta.faces[q] == s) {
                        kt = q - ta.offsets[t];
                        break;
                    }
                if (kt < 0)
                    throw std::runtime_error("dynamicMotionSolverFvMeshAMI: unable to find source face " +
                                             std::to_string(s) + " in the target addressing (OpenFOAM: the same)");
                const label s1 = srcIds[static_cast<std::size_t>(s)][static_cast<std::size_t>(k)];
                const label t1 = tgtIds[static_cast<std::size_t>(t)][static_cast<std::size_t>(kt)];
                srcPartner[static_cast<std::size_t>(s1)] = t1;
                tgtPartner[static_cast<std::size_t>(t1)] = s1;
                srcArea[static_cast<std::size_t>(s1)] = A * sa.weights[sa.offsets[s] + k];
                tgtArea[static_cast<std::size_t>(t1)] = -srcArea[static_cast<std::size_t>(s1)];
            }
        }
        for (label j = 0; j < nT1; ++j)
            if (tgtPartner[static_cast<std::size_t>(j)] < 0)
                io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI: face " + std::to_string(j) + " of " + tp.name +
                                              " has no source face (v2412 shrinks it): not supported yet");

    } else {
        // Decomposed (v2412 distributed AMI): the AMI of the gathered pair;
        // each process splits its own faces (its originals, then a copy per
        // extra overlap of each, in its face order), and a face's partner
        // is numbered in the neighbour half gathered over the processes
        // (process order), as the rebuilt mesh's couplings gather it.
        const parallel::GatheredAmiPair gn = parallel::gatherAmiPair(bNew, gNew, a.src, a.tgt);
        PolyMesh bOld = a.base;
        bOld.points = om.points;
        const MeshGeometry gOld = computeGeometry(bOld);
        const parallel::GatheredAmiPair go = parallel::gatherAmiPair(bOld, gOld, a.src, a.tgt);
        AmiAddressing sa, ta;
        if (a.globalSrc.empty()) {
            sa = amiAddressing(gn.mesh, gn.geometry, 0);
            ta = amiAddressing(gn.mesh, gn.geometry, 1);
        } else {
            // The serial face order (the AMI walk's order of a face's
            // overlaps follows it, and with it which copy meets which face).
            const std::vector<label> gS0 = parallel::allGathervOf(a.globalSrc);
            const std::vector<label> gT0 = parallel::allGathervOf(a.globalTgt);
            const label nA = gn.nA, nB = gn.mesh.nCells - gn.nA;
            std::vector<label> permS(static_cast<std::size_t>(nA)), permT(static_cast<std::size_t>(nB));
            for (label i = 0; i < nA; ++i) permS[static_cast<std::size_t>(i)] = i;
            for (label i = 0; i < nB; ++i) permT[static_cast<std::size_t>(i)] = i;
            std::stable_sort(permS.begin(), permS.end(), [&](label x, label y) {
                return gS0[static_cast<std::size_t>(x)] < gS0[static_cast<std::size_t>(y)];
            });
            std::stable_sort(permT.begin(), permT.end(), [&](label x, label y) {
                return gT0[static_cast<std::size_t>(x)] < gT0[static_cast<std::size_t>(y)];
            });
            // The pair with its faces (and their one-face cells) in that order.
            PolyMesh q;
            MeshGeometry qg;
            q.points = gn.mesh.points;
            q.faceOffsets.push_back(0);
            auto add = [&](label f) {
                const label* v = gn.mesh.face(f);
                q.faceVertices.insert(q.faceVertices.end(), v, v + gn.mesh.faceSize(f));
                q.faceOffsets.push_back(static_cast<label>(q.faceVertices.size()));
                q.owner.push_back(static_cast<label>(q.owner.size()));
                qg.faceAreas.push_back(gn.geometry.faceAreas[f]);
                qg.faceCentres.push_back(gn.geometry.faceCentres[f]);
                qg.cellCentres.push_back(gn.geometry.cellCentres[gn.mesh.owner[f]]);
                qg.cellVolumes.push_back(gn.geometry.cellVolumes[gn.mesh.owner[f]]);
            };
            for (label i : permS) add(i);
            for (label i : permT) add(nA + i);
            q.nCells = nA + nB;
            q.patches = gn.mesh.patches;
            const AmiAddressing qa = amiAddressing(q, qg, 0);
            const AmiAddressing qb = amiAddressing(q, qg, 1);
            // Back to the gathered numbering.
            auto back = [](const AmiAddressing& x, const std::vector<label>& rowPerm,
                           const std::vector<label>& colPerm) {
                const label n = static_cast<label>(rowPerm.size());
                std::vector<label> inv(static_cast<std::size_t>(n));
                for (label i = 0; i < n; ++i) inv[static_cast<std::size_t>(rowPerm[static_cast<std::size_t>(i)])] = i;
                AmiAddressing y;
                y.offsets.push_back(0);
                for (label r = 0; r < n; ++r) {
                    const label i = inv[static_cast<std::size_t>(r)];
                    for (label k = x.offsets[i]; k < x.offsets[i + 1]; ++k) {
                        y.faces.push_back(colPerm[static_cast<std::size_t>(x.faces[k])]);
                        y.weights.push_back(x.weights[k]);
                    }
                    y.offsets.push_back(static_cast<label>(y.faces.size()));
                    if (!x.coverage.empty()) y.coverage.push_back(x.coverage[i]);
                }
                return y;
            };
            sa = back(qa, permS, permT);
            ta = back(qb, permT, permS);
        }
        const int nr = parallel::nRanks(), me = parallel::myRank();
        const label gS = gn.nA, gT = gn.mesh.nCells - gn.nA;
        // Per gathered face its process and local index.
        std::vector<int> rankS(static_cast<std::size_t>(gS)), rankT(static_cast<std::size_t>(gT));
        std::vector<label> localS(static_cast<std::size_t>(gS)), localT(static_cast<std::size_t>(gT));
        for (int r = 0; r < nr; ++r) {
            for (label i = 0; i < gn.facesA[r]; ++i) {
                rankS[static_cast<std::size_t>(gn.globalA[r] + i)] = r;
                localS[static_cast<std::size_t>(gn.globalA[r] + i)] = i;
            }
            for (label i = 0; i < gn.facesB[r]; ++i) {
                rankT[static_cast<std::size_t>(gn.globalB[r] - gS + i)] = r;
                localT[static_cast<std::size_t>(gn.globalB[r] - gS + i)] = i;
            }
        }
        // New (split) numbering: per process, its originals then its copies.
        auto number = [&](label nG, const std::vector<label>& offsets, const std::vector<int>& rk,
                          const std::vector<label>& loc, const std::vector<label>& perRank, const std::string& name,
                          std::vector<std::vector<label>>& ids, std::vector<label>& masterMine) {
            std::vector<label> nNew(perRank.begin(), perRank.end());
            ids.assign(static_cast<std::size_t>(nG), {});
            std::vector<std::vector<label>> extra(static_cast<std::size_t>(nr));
            for (label f = 0; f < nG; ++f) {
                const label n = offsets[f + 1] - offsets[f];
                const int r = rk[static_cast<std::size_t>(f)];
                if (n == 0)
                    io::refuse("dynamicMesh",
                               "dynamicMotionSolverFvMeshAMI: face " +
                                   std::to_string(loc[static_cast<std::size_t>(f)]) + " of " + name + " on processor " +
                                   std::to_string(r) +
                                   " overlaps nothing (v2412 shrinks it to zero area): not supported yet");
                ids[static_cast<std::size_t>(f)].push_back(loc[static_cast<std::size_t>(f)]);
                for (label k = 1; k < n; ++k) {
                    ids[static_cast<std::size_t>(f)].push_back(nNew[static_cast<std::size_t>(r)]++);
                    extra[static_cast<std::size_t>(r)].push_back(loc[static_cast<std::size_t>(f)]);
                }
            }
            std::vector<label> start(static_cast<std::size_t>(nr) + 1, 0);
            for (int r = 0; r < nr; ++r) start[r + 1] = start[r] + nNew[static_cast<std::size_t>(r)];
            for (label f = 0; f < nG; ++f)
                for (label& id : ids[static_cast<std::size_t>(f)]) id += start[rk[static_cast<std::size_t>(f)]];
            masterMine = extra[static_cast<std::size_t>(me)];
            return start;
        };
        std::vector<std::vector<label>> srcIds, tgtIds;
        const std::vector<label> startS = number(gS, sa.offsets, rankS, localS, gn.facesA, sp.name, srcIds, srcMaster);
        const std::vector<label> startT = number(gT, ta.offsets, rankT, localT, gn.facesB, tp.name, tgtIds, tgtMaster);
        nS = sp.size;
        nT = tp.size;
        const label nS1 = startS[me + 1] - startS[me], nT1 = startT[me + 1] - startT[me];
        srcPartner.assign(static_cast<std::size_t>(nS1), -1);
        tgtPartner.assign(static_cast<std::size_t>(nT1), -1);
        srcArea.assign(static_cast<std::size_t>(nS1), Vec3{});
        tgtArea.assign(static_cast<std::size_t>(nT1), Vec3{});
        for (label s = 0; s < gS; ++s) {
            const Vec3 A = go.geometry.faceAreas[s];
            for (label k = 0; k < sa.offsets[s + 1] - sa.offsets[s]; ++k) {
                const label t = sa.faces[sa.offsets[s] + k];
                label kt = -1;
                for (label q = ta.offsets[t]; q < ta.offsets[t + 1]; ++q)
                    if (ta.faces[q] == s) {
                        kt = q - ta.offsets[t];
                        break;
                    }
                if (kt < 0)
                    throw std::runtime_error("dynamicMotionSolverFvMeshAMI: unable to find source face " +
                                             std::to_string(s) + " in the target addressing (OpenFOAM: the same)");
                const label s1 = srcIds[static_cast<std::size_t>(s)][static_cast<std::size_t>(k)];
                const label t1 = tgtIds[static_cast<std::size_t>(t)][static_cast<std::size_t>(kt)];
                const Vec3 area = A * sa.weights[sa.offsets[s] + k];
                if (rankS[static_cast<std::size_t>(s)] == me) {
                    srcPartner[static_cast<std::size_t>(s1 - startS[me])] = t1;
                    srcArea[static_cast<std::size_t>(s1 - startS[me])] = area;
                }
                if (rankT[static_cast<std::size_t>(t)] == me) {
                    tgtPartner[static_cast<std::size_t>(t1 - startT[me])] = s1;
                    tgtArea[static_cast<std::size_t>(t1 - startT[me])] = -area;
                }
            }
        }
        for (label j = 0; j < nT1; ++j)
            if (tgtPartner[static_cast<std::size_t>(j)] < 0)
                io::refuse("dynamicMesh", "dynamicMotionSolverFvMeshAMI: face " + std::to_string(j) + " of " + tp.name +
                                              " has no source face (v2412 shrinks it): not supported yet");
    }
    PolyMesh nm;
    nm.points = om.points;
    nm.nCells = a.base.nCells;
    nm.faceOffsets.push_back(0);
    auto addFace = [&](label f) {
        const label* v = a.base.face(f);
        nm.faceVertices.insert(nm.faceVertices.end(), v, v + a.base.faceSize(f));
        nm.faceOffsets.push_back(static_cast<label>(nm.faceVertices.size()));
        nm.owner.push_back(a.base.owner[f]);
    };
    for (label f = 0; f < a.base.nInternalFaces(); ++f) addFace(f);
    nm.neighbour = a.base.neighbour;
    // The map: every new face copies an old one (internal faces and the
    // original patch faces their own, the added faces their original's).
    HexRefinementMap map;
    map.cellMap.resize(static_cast<std::size_t>(nm.nCells));
    for (label c = 0; c < nm.nCells; ++c) map.cellMap[static_cast<std::size_t>(c)] = c;
    map.cellSources.resize(static_cast<std::size_t>(nm.nCells));
    map.reverseCellMap = map.cellMap;
    map.addedCell.assign(static_cast<std::size_t>(nm.nCells), 0);
    map.pointMap.resize(static_cast<std::size_t>(nm.nPoints()));
    for (label q = 0; q < nm.nPoints(); ++q) map.pointMap[static_cast<std::size_t>(q)] = q;
    for (label f = 0; f < a.base.nInternalFaces(); ++f) map.faceMap.push_back(f);
    for (std::size_t pi = 0; pi < a.base.patches.size(); ++pi) {
        Patch p = a.base.patches[pi];
        const label start = nm.nFaces();
        const label oStart = om.patches[pi].start;
        for (label i = 0; i < p.size; ++i) {
            addFace(p.start + i);
            map.faceMap.push_back(oStart + i);
        }
        const bool isSrc = static_cast<label>(pi) == a.src, isTgt = static_cast<label>(pi) == a.tgt;
        if (isSrc || isTgt) {
            for (const label m : isSrc ? srcMaster : tgtMaster) {
                addFace(p.start + m);
                map.faceMap.push_back(oStart + m);
            }
            p.coupling.amiOriginalSize = p.size;
            p.coupling.amiSrcSize = isSrc ? nS : 0;
            p.coupling.amiTgtSize = isSrc ? nT : 0;
            p.coupling.amiPartner = isSrc ? srcPartner : tgtPartner;
            p.coupling.amiFaceAreas = isSrc ? srcArea : tgtArea;
            p.coupling.amiPartnerGlobal = distributedAmi;
        }
        p.start = start;
        p.size = nm.nFaces() - start;
        nm.patches.push_back(std::move(p));
    }
    map.faceKind.assign(map.faceMap.size(), HexRefinementMap::FaceKind::copy);
    map.faceSources.resize(map.faceMap.size());
    log_ << "AMI: Patch " << sp.name << " additional faces: " << srcMaster.size() << "\n"
         << "AMI: Patch " << tp.name << " additional faces: " << tgtMaster.size() << "\n";

    std::vector<io::FieldData> data = collectFieldData(true);
    for (io::FieldData& f : data) {
        if (const fv::volScalarField* sf = ctx_->registry().scalarField(f.name)) {
            fillBoundaryValues(*sf, f);
        } else if (const fv::volVectorField* vf = ctx_->registry().vectorField(f.name)) {
            fillBoundaryValues(*vf, f);
        }
    }
    const std::vector<scalar> Vold = mesh_->hostGeometry().cellVolumes;
    const MeshGeometry gNewMesh = computeGeometry(nm);
    const MeshChange ch{&om, &nm, &map};
    auto mapOne = [&](io::FieldData& f) {
        if (f.className.rfind("point", 0) == 0) return;  // the points are the same
        mapField(f, ch, Vold, &gNewMesh);
    };
    for (io::FieldData& f : data) mapOne(f);
    const std::string& dir = a.snapshotDir;
    {
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(dir, ec)) fs::remove(e.path(), ec);
    }
    io::WriteOptions wo;
    wo.binary = true;
    for (const io::FieldData& f : data) io::writeField(dir + "/" + f.name, f, time_->timeName(), wo);

    // fvMesh::updateMesh: V0 the volumes before the change (the cells are
    // the same), V00 the previous V0.
    a.V0 = Vold;
    a.V00 = mesh_->moving() ? mesh_->V0().toHost() : Vold;

    auto overlay = std::make_shared<io::CaseOverlay>();
    overlay->time = io::TimeDir{time_->value(), time_->timeName()};
    overlay->mesh = std::move(nm);
    overlay->extras = case_.meshExtras();
    overlay->fieldDir = dir;

    auto st = std::make_unique<ResumeState>();
    st->time = std::move(time_);
    st->amiTopology = amiTopo_;
    st->overlay = std::move(overlay);
    st->nIterations = nIterations_;
    st->cumulativeContErr = cumulativeContErr_;
    st->unreadScanned = unreadScanned_;
    st->setupSeconds = setupSeconds_;
    st->writeSeconds = writeSeconds_;
    st->cpu0 = cpu0_;
    st->start = start_;
    st->loopStart = loopStart_;
    st->lastMark = lastMark_;
    carryFunctionObjects(*st, mapOne);
    oldTimeLevelNames(st->oldTimeLevels);
    carryCrankNicolson(*st);
    carryOptionStates(*st);
    resumeOut_ = std::move(st);
    return true;
}

void IncompressibleSolver::writeAmiMesh() const {
    if (!amiTopo_ || amiTopo_->src < 0) return;
    const std::string tname = time_->timeName();
    const std::string tdir = case_.dataDir() + "/" + tname;
    io::writePolyMesh(*movedMesh_, tdir + "/polyMesh", case_.control().writeOptions(), &case_.meshExtras(),
                      tname + "/polyMesh");
}

}  // namespace vela::solvers
