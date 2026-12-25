// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's meshToMesh topology changer (`topoChanger { type
// meshToMesh; }` with a mover): at the given mesh times the solver swaps
// to the mesh of constant/meshes/<time>/polyMesh, as OpenFOAM 13 does:
//
//  - the mesh time is the time before the step's increment, folded by
//    `repeat` (periodic) or `cycle` (forwards, then backwards); a swap
//    happens when it rounds (to `timeDelta`) to one of `times`, and with
//    adjustableRunTime the time step lands on the next mesh time as on a
//    write time;
//  - volume fields (internal and boundary values) are mapped by cell
//    overlap volumes (cellsToCells intersection) of the poly meshes (not
//    the stitched geometry of non-conformal couples): each new cell takes
//    the overlap-weighted mean of the old cells it overlaps (overlaps of at
//    most 1e-6 of the old cell's volume dropped); a new cell overlapping no
//    old cell takes the cells of the nearest one that does, by the distance
//    to the faces between them (cellsToCellsStabilisation's wave). Patch
//    values are mapped by poly face overlap areas between patches of the
//    same name (empty and wedge patches are evaluated); old time levels are
//    dropped;
//  - couples between regions (nonConformalMappedWall): each value and
//    coefficient is averaged by area over each original face's coupled
//    faces (fvMeshStitcher conforms the fields before the swap), mapped
//    with the original patch and given back to every coupled face of its
//    original face once the new mesh is stitched (unconform), with no
//    evaluation of the conditions;
//  - surface fields are not mapped: Uf becomes the interpolate of the
//    mapped U, and the time step's motion corrector makes phi from it
//    (CorrectPhi);
//  - the motion solver's point velocity restarts from zero (the cell
//    velocity is mapped as a volume field).
// The solver is rebuilt on the new mesh from the mapped fields (served
// through an io::CaseOverlay), as for adaptive refinement.
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/mesh_to_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/solvers/laplacian_motion.hpp"
#include "vela/utilities/create_zones.hpp"

namespace fs = std::filesystem;

namespace vela::solvers {

struct MeshToMeshChanger {
    std::vector<double> times;
    double timeDelta = 0, begin = 0, repeat = 0, cycle = 0;
    std::set<long long> timeIndices;
    std::string snapshotDir;  // the rebuilt solvers' fields
    bool meshWritten = true;  // the current mesh is written

    // The mesh time of time t (OpenFOAM 13's meshTime()).
    double meshTime(double t) const {
        if (repeat > 0) return begin + std::fmod(t - begin, repeat);
        if (cycle > 0)
            return forward(t) ? begin + std::fmod(t - begin, cycle) : begin + cycle - std::fmod(t - begin, cycle);
        return t;
    }
    bool forward(double t) const { return cycle == 0 || static_cast<int>((t - begin) / cycle) % 2 == 0; }
    // The time from t to the next mesh time (huge if none).
    double timeToNextMesh(double t) const {
        if (repeat > 0 || cycle > 0 || t + timeDelta < times.back()) {
            const double mt = meshTime(t);
            if (forward(t)) {
                for (const double ti : times)
                    if (ti > mt + timeDelta) return ti - mt;
            } else {
                for (auto it = times.rbegin(); it != times.rend(); ++it)
                    if (*it < mt - timeDelta) return mt - *it;
            }
        }
        return std::numeric_limits<double>::max();
    }

    MeshToMeshChanger() = default;
    MeshToMeshChanger(const MeshToMeshChanger&) = delete;
    MeshToMeshChanger& operator=(const MeshToMeshChanger&) = delete;
    ~MeshToMeshChanger() {
        if (snapshotDir.empty()) return;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(snapshotDir, ec)) fs::remove(e.path(), ec);
        fs::remove(snapshotDir, ec);
    }
};

// The changer a solver built from an overlay continues with (set by
// takeResumeState).
std::shared_ptr<MeshToMeshChanger>& carriedMeshToMesh() {
    static thread_local std::shared_ptr<MeshToMeshChanger> c;
    return c;
}

namespace {

// Rows per target item of (source item, weight), normalised by the row sum.
using Rows = std::vector<std::vector<std::pair<label, double>>>;

// Transposes overlaps (rows per source item) into rows per target item,
// dropping overlaps of at most 1e-6 of the source item's size.
Rows targetRows(const MeshOverlaps& o, label nTarget, const std::vector<double>& sourceSize) {
    Rows rows(static_cast<std::size_t>(nTarget));
    const label nSource = static_cast<label>(o.offsets.size()) - 1;
    for (label s = 0; s < nSource; ++s)
        for (label k = o.offsets[s]; k < o.offsets[s + 1]; ++k) {
            const double a = o.amounts[k];
            if (!(a / sourceSize[static_cast<std::size_t>(s)] > 1e-6)) continue;
            rows[static_cast<std::size_t>(o.items[k])].emplace_back(s, a);
        }
    return rows;
}

// OpenFOAM 13's cellsToCells intersection walks an advancing front: the
// target cells a source cell overlaps are found through face neighbours of
// cells that overlap it by more than the tolerance. A sliver overlap across
// an edge or a point of the walked cells is never visited. Keeps, per source
// cell, the face-connected group of overlaps with the largest volume.
void keepAdvancingFront(MeshOverlaps& o, const std::vector<double>& sourceSize,
                        const std::vector<std::vector<label>>& targetNeighbours) {
    const label nSource = static_cast<label>(o.offsets.size()) - 1;
    std::vector<label> group;
    std::map<label, label> at;
    for (label s = 0; s < nSource; ++s) {
        const label b = o.offsets[s], e = o.offsets[s + 1];
        at.clear();
        for (label k = b; k < e; ++k)
            if (o.amounts[k] / sourceSize[static_cast<std::size_t>(s)] > 1e-6) at[o.items[k]] = k;
        if (at.size() < 2) continue;
        group.assign(static_cast<std::size_t>(e - b), -1);
        std::vector<double> total;
        for (const auto& [t0, k0] : at) {
            if (group[static_cast<std::size_t>(k0 - b)] >= 0) continue;
            const label g = static_cast<label>(total.size());
            total.push_back(0);
            std::vector<label> stack{t0};
            group[static_cast<std::size_t>(k0 - b)] = g;
            while (!stack.empty()) {
                const label t = stack.back();
                stack.pop_back();
                total[static_cast<std::size_t>(g)] += o.amounts[at[t]];
                for (const label n : targetNeighbours[static_cast<std::size_t>(t)]) {
                    const auto it = at.find(n);
                    if (it == at.end() || group[static_cast<std::size_t>(it->second - b)] >= 0) continue;
                    group[static_cast<std::size_t>(it->second - b)] = g;
                    stack.push_back(n);
                }
            }
        }
        if (total.size() < 2) continue;
        const label keep = static_cast<label>(std::max_element(total.begin(), total.end()) - total.begin());
        for (label k = b; k < e; ++k)
            if (group[static_cast<std::size_t>(k - b)] != keep) o.amounts[k] = 0;
    }
}

// New cells overlapping no old cell take the row of a cell that does, as
// OpenFOAM's cellsToCellsStabilisation: a wave (FaceCellWave of wallPoint
// information, propagation tolerance 0.01) from the faces between cells
// with and without rows, each carrying its covered cell and its own centre;
// a cell keeps the information whose face centre is nearest to its centre
// along the way.
void stabiliseCells(Rows& rows, const PolyMesh& mesh, const MeshGeometry& g) {
    const std::size_t n = rows.size();
    bool any = false;
    for (std::size_t i = 0; i < n && !any; ++i) any = rows[i].empty();
    if (!any) return;
    struct Info {
        Vec3 origin{};
        double d2 = -1;  // < 0: not set
        label cell = -1;
    };
    const label nif = mesh.nInternalFaces();
    std::vector<Info> faceInfo(static_cast<std::size_t>(nif)), cellInfo(n);
    std::vector<std::vector<label>> cellFaces(n);
    // A cell's faces in OpenFOAM's order (primitiveMesh::cells): those it
    // owns, then those it neighbours (the order decides between equally near
    // faces).
    for (label f = 0; f < nif; ++f) cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
    for (label f = 0; f < nif; ++f) cellFaces[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
    // wallPoint::update: take the new information unless it is not nearer by
    // more than the tolerance.
    const auto update = [](Info& mine, const Vec3& at, const Info& other) {
        const Vec3 d = at - other.origin;
        const double dist2 = double(dot(d, d));
        if (mine.d2 >= 0) {
            const double diff = mine.d2 - dist2;
            if (diff < 0) return false;
            constexpr double small = 1e-15, tol = 0.01;
            if (diff < small || (mine.d2 > small && diff / mine.d2 < tol)) return false;
        }
        mine.origin = other.origin;
        mine.d2 = dist2;
        mine.cell = other.cell;
        return true;
    };
    std::vector<label> changedFaces, changedCells;
    for (std::size_t c = 0; c < n; ++c)
        if (!rows[c].empty()) cellInfo[c] = Info{g.cellCentres[c], 0.0, static_cast<label>(c)};
    for (label f = 0; f < nif; ++f) {
        const auto o = static_cast<std::size_t>(mesh.owner[f]), nb = static_cast<std::size_t>(mesh.neighbour[f]);
        if (rows[o].empty() == rows[nb].empty()) continue;
        faceInfo[static_cast<std::size_t>(f)] =
            Info{g.faceCentres[f], 0.0, static_cast<label>(rows[o].empty() ? nb : o)};
        changedFaces.push_back(f);
    }
    std::vector<char> cellChanged(n, 0), faceChanged(static_cast<std::size_t>(nif), 0);
    while (!changedFaces.empty()) {
        for (const label f : changedFaces) {
            faceChanged[static_cast<std::size_t>(f)] = 0;
            for (const label c : {mesh.owner[f], mesh.neighbour[f]}) {
                const auto ci = static_cast<std::size_t>(c);
                if (!rows[ci].empty()) continue;
                if (update(cellInfo[ci], g.cellCentres[ci], faceInfo[static_cast<std::size_t>(f)]) &&
                    !cellChanged[ci]) {
                    cellChanged[ci] = 1;
                    changedCells.push_back(c);
                }
            }
        }
        changedFaces.clear();
        for (const label c : changedCells) {
            const auto ci = static_cast<std::size_t>(c);
            cellChanged[ci] = 0;
            for (const label f : cellFaces[ci]) {
                const auto fi = static_cast<std::size_t>(f);
                if (update(faceInfo[fi], g.faceCentres[f], cellInfo[ci]) && !faceChanged[fi]) {
                    faceChanged[fi] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
        changedCells.clear();
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (!rows[i].empty()) continue;
        if (cellInfo[i].cell < 0)
            throw std::runtime_error("meshToMesh: a region of the new mesh lies outside the old mesh");
        rows[i] = rows[static_cast<std::size_t>(cellInfo[i].cell)];
    }
}

// Items without a row take the row of the nearest item with one (by the
// distance from their centre to where the region with rows is entered, as
// OpenFOAM's stabilisation wave; here by a relaxation over neighbours).
void stabilise(Rows& rows, const std::vector<Vec3>& centres, const std::vector<std::vector<label>>& neighbours) {
    const std::size_t n = rows.size();
    std::vector<label> from(n, -1);
    std::vector<double> d2(n, std::numeric_limits<double>::max());
    bool any = false;
    for (std::size_t i = 0; i < n; ++i) {
        if (!rows[i].empty()) {
            from[i] = static_cast<label>(i);
            d2[i] = 0;
        } else {
            any = true;
        }
    }
    if (!any) return;
    for (bool changed = true; changed;) {
        changed = false;
        for (std::size_t i = 0; i < n; ++i) {
            if (!rows[i].empty()) continue;
            for (const label j : neighbours[i]) {
                const label s = from[static_cast<std::size_t>(j)];
                if (s < 0) continue;
                const Vec3 d = centres[i] - centres[static_cast<std::size_t>(s)];
                const double v = double(dot(d, d));
                if (v < d2[i]) {
                    d2[i] = v;
                    from[i] = s;
                    changed = true;
                }
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (from[i] < 0) throw std::runtime_error("meshToMesh: a region of the new mesh lies outside the old mesh");
        if (rows[i].empty()) rows[i] = rows[static_cast<std::size_t>(from[i])];
    }
}

std::vector<double> mapRows(const Rows& rows, const std::vector<double>& in, int nc) {
    std::vector<double> out(rows.size() * static_cast<std::size_t>(nc), 0.0);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        double sumW = 0;
        for (const auto& e : rows[i]) sumW += e.second;
        for (int k = 0; k < nc; ++k) {
            double s = 0;
            for (const auto& [j, w] : rows[i]) s += w * in[static_cast<std::size_t>(j) * nc + k];
            out[i * nc + k] = s / sumW;
        }
    }
    return out;
}

std::string listText(const std::vector<double>& v, int n) {
    std::ostringstream os;
    os.precision(17);
    const char* type = n == 1 ? "scalar" : n == 3 ? "vector" : n == 6 ? "symmTensor" : "tensor";
    os << "nonuniform List<" << type << "> " << v.size() / static_cast<std::size_t>(n) << "(";
    for (std::size_t i = 0; i < v.size(); i += static_cast<std::size_t>(n)) {
        if (n == 1) {
            os << v[i] << " ";
        } else {
            os << "(";
            for (int k = 0; k < n; ++k) os << v[i + k] << (k + 1 < n ? " " : "");
            os << ") ";
        }
    }
    os << ")";
    return os.str();
}

struct Mapping {
    const PolyMesh* src = nullptr;
    const PolyMesh* tgt = nullptr;
    Rows cells;
    std::vector<label> tgtPatchOfSrc;  // per source patch
    std::vector<label> srcPatchOfTgt;  // per target patch
    std::vector<Rows> faces;           // per target patch (paired, non-empty)
    std::vector<label> tgtFaceCell;    // per target patch face (flattened by patch start)
};

// A patch is mapped unless empty, wedge or processor (OpenFOAM's meshToMesh).
bool mappedPatch(const Patch& p) { return p.type != "empty" && p.type != "wedge" && p.type != "processor"; }

bool constraintPatch(const std::string& t) {
    return t == "empty" || t == "wedge" || t == "symmetry" || t == "symmetryPlane" || t == "cyclic" ||
           t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip" || t == "nonConformalCyclic" || t == "processor";
}

void mapVolField(io::FieldData& f, const Mapping& m) {
    const int nc = f.nComponents;
    const std::vector<double> in = f.internalValues(static_cast<std::size_t>(m.src->nCells));
    f.internal = mapRows(m.cells, in, nc);
    f.internalUniform = false;
    if (f.className.find("::Internal") != std::string::npos) return;
    std::vector<io::PatchFieldData> out(m.tgt->patches.size());
    for (std::size_t r = 0; r < m.tgt->patches.size(); ++r) {
        const Patch& tp = m.tgt->patches[r];
        const label q = m.srcPatchOfTgt[r];
        io::PatchFieldData pd;
        if (q >= 0 && static_cast<std::size_t>(q) < f.patches.size()) {
            pd = f.patches[static_cast<std::size_t>(q)];
        } else if (r < f.patches.size()) {
            pd = f.patches[r];
        }
        pd.name = tp.name;
        const Patch* sp = q >= 0 ? &m.src->patches[static_cast<std::size_t>(q)] : nullptr;
        if (sp && sp->size > 0 && tp.size > 0) {
            const Rows& rows = m.faces[r];
            if (pd.hasValue) {
                const std::vector<double> v =
                    f.patchValues(static_cast<std::size_t>(q), static_cast<std::size_t>(sp->size));
                pd.value = mapRows(rows, v, nc);
                pd.valueUniform = false;
            }
            // Per-face entries other than value (refValue, gradient, ...).
            for (const io::Entry* e : pd.dict.entries()) {
                if (!e->isStream() || e->keyword() == "value") continue;
                const io::TokenList& t = e->stream();
                if (t.empty() || !t[0].isWord("nonuniform") || t.size() < 2 || !t[1].compound) continue;
                const int n = t[1].compound->isLabel ? 0 : t[1].compound->nComponents;
                if (n == 0) continue;
                const std::vector<double> old =
                    io::readPatchEntry(pd.dict, e->keyword(), n, static_cast<std::size_t>(sp->size));
                pd.dict.setText(e->keyword(), listText(mapRows(rows, old, n), n));
            }
        } else if (tp.type == "nonConformalMappedWall") {
            // OpenFOAM 13 couples between regions (no poly faces, stitched
            // again on the new mesh): the mean of the old faces' values on
            // every new face, the condition's own update follows.
            const auto mean = [nc](const std::vector<double>& v, const std::vector<double>& fallback) {
                const std::vector<double>& u = v.empty() ? fallback : v;
                std::vector<double> m(static_cast<std::size_t>(nc), 0.0);
                const std::size_t n = u.size() / static_cast<std::size_t>(nc);
                for (std::size_t i = 0; i < n; ++i)
                    for (int j = 0; j < nc; ++j) m[static_cast<std::size_t>(j)] += u[i * nc + j];
                for (double& x : m) x /= static_cast<double>(std::max<std::size_t>(n, 1));
                return m;
            };
            pd.value = mean(pd.hasValue ? pd.value : std::vector<double>{}, f.internal);
            pd.valueUniform = true;
            pd.hasValue = true;
            for (const io::Entry* e : pd.dict.entries()) {
                if (!e->isStream() || e->keyword() == "value") continue;
                const io::TokenList& t = e->stream();
                if (t.empty() || !t[0].isWord("nonuniform") || t.size() < 2 || !t[1].compound) continue;
                const int n = t[1].compound->isLabel ? 0 : t[1].compound->nComponents;
                if (n == 0) continue;
                const std::vector<double> old = t[1].compound->data;
                std::ostringstream os;
                os.precision(17);
                const std::vector<double> mv = mean(old, std::vector<double>(static_cast<std::size_t>(n), 0.0));
                os << "uniform ";
                if (n == 1) {
                    os << mv[0];
                } else {
                    os << "(";
                    for (int k = 0; k < n; ++k) os << mv[static_cast<std::size_t>(k)] << (k + 1 < n ? " " : "");
                    os << ")";
                }
                pd.dict.setText(e->keyword(), os.str());
            }
        } else if (pd.hasValue) {
            // Unmapped (wedge): the patch-internal values (evaluated below).
            pd.valueUniform = false;
            pd.value.assign(static_cast<std::size_t>(tp.size) * nc, 0.0);
            for (label k = 0; k < tp.size; ++k) {
                const std::size_t c = static_cast<std::size_t>(m.tgt->owner[tp.start + k]);
                for (int j = 0; j < nc; ++j) pd.value[static_cast<std::size_t>(k) * nc + j] = f.internal[c * nc + j];
            }
        }
        // OpenFOAM evaluates the constraint conditions (wedge, symmetry,
        // cyclic, ...) after mapping: the rebuilt field's own values.
        if (pd.type == tp.type && constraintPatch(tp.type)) {
            pd.hasValue = false;
            pd.value.clear();
        }
        out[r] = std::move(pd);
    }
    f.patches = std::move(out);
}

// OpenFOAM 13 meshToMesh swap of a region coupled to others
// (fvMeshStitcher::conform in preChange, the patch mapping, unconform when
// the new mesh is stitched): every value and per-face coefficient of a
// nonConformalMappedWall patch, averaged by area over the coupled faces of
// each original face and mapped with the original patch's faces.
std::vector<ResumeState::MappedWallValues> conformMappedWalls(const NonConformalStitchLayout& L,
                                                              const std::vector<Patch>& patches,
                                                              const std::vector<io::FieldData>& data,
                                                              const Mapping& m) {
    std::vector<ResumeState::MappedWallValues> out;
    for (const auto& s : L.sides) {
        if (!s.mapped || s.orig < 0) continue;
        const auto& o = L.origs[static_cast<std::size_t>(s.orig)];
        const label rO = m.tgtPatchOfSrc[static_cast<std::size_t>(o.patch)];
        if (rO < 0) continue;
        const Rows& rows = m.faces[static_cast<std::size_t>(rO)];
        const std::size_t nA = std::min(s.origFace.size(), s.magSf.size());
        const std::string& name = patches[static_cast<std::size_t>(s.patch)].name;
        const auto carry = [&](const io::FieldData& f, const std::string& entry, const std::vector<double>& v, int n) {
            if (v.size() < nA * static_cast<std::size_t>(n)) return;
            std::vector<double> c(static_cast<std::size_t>(o.size) * n, 0.0), w(static_cast<std::size_t>(o.size), 0.0);
            for (std::size_t k = 0; k < nA; ++k) {
                const auto j = static_cast<std::size_t>(s.origFace[k]);
                const double a = s.magSf[k];
                w[j] += a;
                for (int q = 0; q < n; ++q) c[j * n + q] += a * v[k * n + q];
            }
            ResumeState::MappedWallValues mv;
            mv.field = f.name;
            mv.patch = name;
            mv.entry = entry;
            mv.nComponents = n;
            mv.values.assign(rows.size() * n, 0.0);
            mv.mapped.assign(rows.size(), 0);
            for (std::size_t i = 0; i < rows.size(); ++i) {
                double sw = 0;
                for (const auto& [j, wt] : rows[i]) {
                    const auto jj = static_cast<std::size_t>(j);
                    if (!(w[jj] > 0)) continue;
                    sw += wt;
                    for (int q = 0; q < n; ++q) mv.values[i * n + q] += wt * c[jj * n + q] / w[jj];
                }
                if (!(sw > 0)) continue;
                mv.mapped[i] = 1;
                for (int q = 0; q < n; ++q) mv.values[i * n + q] /= sw;
            }
            out.push_back(std::move(mv));
        };
        for (const io::FieldData& f : data) {
            if (f.className.rfind("vol", 0) != 0 || static_cast<std::size_t>(s.patch) >= f.patches.size()) continue;
            const io::PatchFieldData& pd = f.patches[static_cast<std::size_t>(s.patch)];
            if (pd.hasValue) carry(f, "value", f.patchValues(static_cast<std::size_t>(s.patch), nA), f.nComponents);
            for (const io::Entry* e : pd.dict.entries()) {
                if (!e->isStream() || e->keyword() == "value") continue;
                const io::TokenList& t = e->stream();
                if (t.size() < 2 || !t[0].isWord("nonuniform") || !t[1].compound || t[1].compound->isLabel) continue;
                carry(f, e->keyword(), t[1].compound->data, t[1].compound->nComponents);
            }
        }
    }
    return out;
}

template <class T>
T fromDoubles(const std::vector<double>& v, std::size_t i) {
    if constexpr (std::is_same_v<T, scalar>) {
        return static_cast<scalar>(v[i]);
    } else {
        return T{static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]), static_cast<scalar>(v[3 * i + 2])};
    }
}

template <class T>
void unconformMappedWall(fv::VolField<T>& f, const NonConformalStitchLayout::Side& s,
                         const ResumeState::MappedWallValues& mv) {
    constexpr int nT = std::is_same_v<T, scalar> ? 1 : 3;
    fv::PatchField<T>& pf = f.patchField(s.patch);
    if (pf.coupled() || pf.isEmpty()) return;
    const label n = std::min<label>(pf.size(), static_cast<label>(s.origFace.size()));
    const auto put = [&](auto& a, int nc, std::size_t offset) {
        using V = std::decay_t<decltype(a.toHost()[0])>;
        constexpr int nV = std::is_same_v<V, scalar> ? 1 : 3;
        if (nc != nV) return;
        auto h = a.toHost();
        for (label k = 0; k < n; ++k) {
            const auto j = static_cast<std::size_t>(s.origFace[static_cast<std::size_t>(k)]);
            if (j < mv.mapped.size() && mv.mapped[j])
                h[offset + static_cast<std::size_t>(k)] = fromDoubles<V>(mv.values, j);
        }
        a.assign(h);
    };
    if (mv.entry == "value") {
        if (mv.nComponents != nT) return;
        put(f.boundary(), nT, static_cast<std::size_t>(pf.boundaryStart()));
        f.touch();
        return;
    }
    auto* mx = dynamic_cast<fv::MixedPatchField<T>*>(&pf);
    if (!mx) return;
    using K = typename fv::MixedPatchField<T>::Kind;
    const K kind = mx->kind();
    if (mv.entry == "refValue" && (kind == K::mixed || kind == K::fixedValue) && mx->refValue().size() == pf.size())
        put(mx->refValue(), mv.nComponents, 0);
    else if ((mv.entry == "refGradient" || mv.entry == "gradient") && (kind == K::mixed || kind == K::fixedGradient) &&
             mx->refGrad().size() == pf.size())
        put(mx->refGrad(), mv.nComponents, 0);
    else if (mv.entry == "valueFraction" && kind == K::mixed && mx->valueFraction().size() == pf.size())
        put(mx->valueFraction(), mv.nComponents, 0);
}

template <class T>
void boundaryValuesInto(const fv::VolField<T>& field, io::FieldData& d) {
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

}  // namespace

void IncompressibleSolver::createMeshToMesh() {
    if (io::caseOverlay() && carriedMeshToMesh()) {
        meshToMesh_ = carriedMeshToMesh();
        return;
    }
    if (!setup_.meshToMesh)
        io::refuse("dynamicMesh",
                   "a mover with the meshToMesh topology changer works in incompressibleFluid "
                   "(pimpleFoam), fluid, XiFluid and shockFluid (rhoCentralDyMFoam) only so far");
    if (parallel::active())
        io::refuse("dynamicMesh", "the meshToMesh topology changer in a decomposed run is not supported yet");
    // multiValveEngine: OpenFOAM 13's mapMesh resets every object's scale
    // and its execution count, as a mover built on the new mesh starts.
    if (motion_->solver() != "velocityComponentLaplacian" && motion_->solver() != "velocityLaplacian" &&
        motion_->solver() != "multiValveEngine")
        io::refuse("dynamicMesh", "the meshToMesh topology changer with the " + motion_->solver() +
                                      " motion solver is not supported yet (velocityComponentLaplacian, "
                                      "velocityLaplacian and multiValveEngine are)");
    if (startTimeValue_ != 0)
        io::refuse("dynamicMesh", "restarting a run with the meshToMesh topology changer is not supported yet");
    io::ParseOptions po;
    po.caseDir = case_.dir();
    // #calc results are written at the stream precision: writePrecision
    // once OpenFOAM has read controlDict (`cycle #calc "1.0/300.0";`).
    po.evalPrecision = case_.control().writePrecision;
    const io::Dictionary dict = io::readDynamicMeshDict(case_.constantDir() + "/dynamicMeshDict", po);
    const io::Dictionary* d = dict.findDict("topoChanger");
    if (!d) throw std::logic_error("createMeshToMesh: no topoChanger");
    d->findEntry("type");
    d->findEntry("libs");
    // (foamMultiRun regions name theirs: the meshes of constant/meshes/<time>/<region>)
    if (const io::Entry* e = d->findEntry("region"); e && d->get<std::string>("region") != case_.region())
        throw std::runtime_error(d->path() + "/region: " + d->get<std::string>("region") + " is not this region (" +
                                 (case_.region().empty() ? std::string("none") : case_.region()) + ")");
    io::notices().approximated(*d, "type",
                               "boundary values are mapped by face overlap area; OpenFOAM 13 intersects the "
                               "patches along point normals, which also couples a little of the faces round "
                               "patch corners (about 1e-3 of the flow after a swap that moves a corner)");
    auto c = std::make_shared<MeshToMeshChanger>();
    c->times = d->get<std::vector<double>>("times");
    if (c->times.empty()) throw std::runtime_error(d->path() + "/times: no times");
    c->timeDelta = d->get<double>("timeDelta");
    if (!(c->timeDelta > 0)) throw std::runtime_error(d->path() + "/timeDelta: must be positive");
    c->begin = d->getOrDefault<double>("begin", startTimeValue_);
    c->repeat = d->getOrDefault<double>("repeat", 0.0);
    c->cycle = d->getOrDefault<double>("cycle", 0.0);
    if (c->repeat > 0 && c->cycle > 0)
        throw std::runtime_error(d->path() + ": both 'repeat' and 'cycle' options specified");
    for (const double t : c->times)
        c->timeIndices.insert(static_cast<long long>((t + c->timeDelta / 2.0) / c->timeDelta));
    {
        std::random_device rd;
        const fs::path dir =
            fs::temp_directory_path() / ("vela-meshes-" + std::to_string(::getpid()) + "-" + std::to_string(rd()));
        fs::create_directories(dir);
        c->snapshotDir = dir.string();
    }
    // OpenFOAM 13 adds a function object whose next action is the next
    // mesh time.
    // The mesh times are user times (crank-angle degrees with an engine user
    // time); the solver's times are seconds.
    const double us = case_.userTimeScale();
    time_->setNextActionFunction([c, us](double t) {
        const double d = c->timeToNextMesh(t * us);
        return d == std::numeric_limits<double>::max() ? d : d / us;
    });
    meshToMesh_ = std::move(c);
}

bool IncompressibleSolver::changeMeshToMesh() {
    if (!meshToMesh_) return false;
    const MeshToMeshChanger& c = *meshToMesh_;
    // OpenFOAM 13 swaps before the time increment: the time of the step before.
    double meshTime = c.meshTime((time_->value() - time_->deltaT()) * case_.userTimeScale());
    const long long index = static_cast<long long>((meshTime + c.timeDelta / 2) / c.timeDelta);
    if (c.timeIndices.count(index) == 0) return false;
    meshTime = static_cast<double>(index) * c.timeDelta;
    const std::string meshTimeName = io::timeName(meshTime, case_.control());
    log_ << "Mapping to mesh time " << meshTimeName << "\n";
    // (foamMultiRun regions: constant/meshes/<time>/<region>/polyMesh)
    const std::string regionDir = case_.region().empty() ? "" : "/" + case_.region();
    const std::string dir = case_.dataDir() + "/constant/meshes/" + meshTimeName + regionDir + "/polyMesh";
    if (!io::fileExists(dir + "/faces")) throw std::runtime_error("meshToMesh: no mesh " + dir);
    io::MeshExtras extras;
    // Read as the start mesh is: non-conformal couples stitched again at
    // every move where the solver does that.
    PolyMesh tgt = [&] {
        struct StitchScope {
            explicit StitchScope(bool allow) { allowMovingNonConformalStitch(allow); }
            ~StitchScope() { allowMovingNonConformalStitch(false); }
        } scope(setup_.movingMesh && setup_.stitchMovingCouples);
        return io::readPolyMesh(dir, &extras);
    }();
    // OpenFOAM 13 zonesGenerator::mapMesh generates the constant/zonesGenerator
    // zones again on the new mesh.
    if (io::foundationDialect()) {
        fs::path zg = fs::path(case_.dataDir()) / "constant";
        if (!case_.region().empty()) zg /= case_.region();
        zg /= "zonesGenerator";
        if (fs::exists(zg)) {
            io::ParseOptions zpo;
            zpo.caseDir = case_.dataDir();
            utilities::applyZoneGenerators(tgt, extras, io::readDictionary(zg.string(), zpo), case_.dataDir(),
                                           zg.string());
        }
    }
    const PolyMesh& src = *movedMesh_;

    Mapping m;
    m.src = &src;
    m.tgt = &tgt;
    const MeshGeometry gs = computeGeometry(src), gt = computeGeometry(tgt);
    // OpenFOAM 13 intersects the cells and the patch faces of the poly
    // meshes: the faces keep their own geometry, not the stitched one of the
    // couples (an original face's remainder).
    const MeshGeometry ps = computePolyGeometry(src), pt = computePolyGeometry(tgt);
    {
        MeshOverlaps co = cellOverlapVolumes(src, ps, tgt, pt);
        std::vector<double> vol(gs.cellVolumes.begin(), gs.cellVolumes.end());
        std::vector<std::vector<label>> nb(static_cast<std::size_t>(tgt.nCells));
        for (label f = 0; f < tgt.nInternalFaces(); ++f) {
            nb[static_cast<std::size_t>(tgt.owner[f])].push_back(tgt.neighbour[f]);
            nb[static_cast<std::size_t>(tgt.neighbour[f])].push_back(tgt.owner[f]);
        }
        keepAdvancingFront(co, vol, nb);
        m.cells = targetRows(co, tgt.nCells, vol);
        stabiliseCells(m.cells, tgt, pt);
    }
    m.tgtPatchOfSrc.assign(src.patches.size(), -1);
    m.srcPatchOfTgt.assign(tgt.patches.size(), -1);
    m.faces.resize(tgt.patches.size());
    for (std::size_t q = 0; q < src.patches.size(); ++q) {
        const Patch& sp = src.patches[q];
        if (!mappedPatch(sp)) continue;
        label r = -1;
        for (std::size_t k = 0; k < tgt.patches.size(); ++k)
            if (tgt.patches[k].name == sp.name) r = static_cast<label>(k);
        if (r < 0) throw std::runtime_error("meshToMesh: source patch " + sp.name + " not found in target mesh " + dir);
        m.tgtPatchOfSrc[q] = r;
        m.srcPatchOfTgt[static_cast<std::size_t>(r)] = static_cast<label>(q);
        const Patch& tp = tgt.patches[static_cast<std::size_t>(r)];
        if (sp.size == 0 || tp.size == 0) continue;
        MeshOverlaps po = patchOverlapAreas(src, ps, sp, tgt, pt, tp, true);
        // The overlaps are areas projected onto the source face's plane: a
        // target face across an edge of the patch (a corner) can project
        // onto it. Faces facing apart do not overlap.
        for (label i = 0; i < sp.size; ++i)
            for (label k = po.offsets[i]; k < po.offsets[i + 1]; ++k)
                if (!(dot(ps.faceAreas[sp.start + i], pt.faceAreas[tp.start + po.items[k]]) > 0)) po.amounts[k] = 0;
        std::vector<double> area(static_cast<std::size_t>(sp.size));
        for (label i = 0; i < sp.size; ++i) area[static_cast<std::size_t>(i)] = double(mag(ps.faceAreas[sp.start + i]));
        Rows rows = targetRows(po, tp.size, area);
        std::vector<Vec3> fc(static_cast<std::size_t>(tp.size));
        std::vector<std::vector<label>> nb(static_cast<std::size_t>(tp.size));
        for (label i = 0; i < tp.size; ++i) fc[static_cast<std::size_t>(i)] = pt.faceCentres[tp.start + i];
        {
            // Faces sharing a point are neighbours.
            std::map<label, std::vector<label>> byPoint;
            for (label i = 0; i < tp.size; ++i)
                for (label k = 0; k < tgt.faceSize(tp.start + i); ++k) byPoint[tgt.face(tp.start + i)[k]].push_back(i);
            for (const auto& e : byPoint)
                for (const label a : e.second)
                    for (const label b : e.second)
                        if (a != b) nb[static_cast<std::size_t>(a)].push_back(b);
        }
        stabilise(rows, fc, nb);
        m.faces[static_cast<std::size_t>(r)] = std::move(rows);
    }

    // The fields: volume fields mapped, surface fields dropped (Uf is made
    // from the mapped U), the motion's point velocity zero.
    std::vector<io::FieldData> all = collectFieldData(true);
    std::vector<io::FieldData> data;
    for (io::FieldData& f : all) {
        if (f.className.rfind("vol", 0) != 0) continue;
        if (f.name == "V0") continue;
        if (const fv::volScalarField* sf = ctx_->registry().scalarField(f.name)) {
            boundaryValuesInto(*sf, f);
        } else if (const fv::volVectorField* vf = ctx_->registry().vectorField(f.name)) {
            boundaryValuesInto(*vf, f);
        }
        data.push_back(std::move(f));
    }
    std::vector<ResumeState::MappedWallValues> mappedWalls =
        conformMappedWalls(nonConformalStitchLayout(*mesh_), ctx_->patches(), data, m);
    auto map = [&](io::FieldData& f) {
        if (f.className.rfind("vol", 0) == 0) mapVolField(f, m);
    };
    for (io::FieldData& f : data) map(f);
    if (laplacianMotion_) {
        for (io::FieldData& f : laplacianMotion_->writeData()) {
            if (f.className.rfind("point", 0) != 0) continue;
            f.internalUniform = true;
            f.internal.assign(static_cast<std::size_t>(f.nComponents), 0.0);
            for (io::PatchFieldData& pd : f.patches) {
                // (a fixedValue on a patch without points is written with no value)
                if (!pd.hasValue && pd.type != "fixedValue") continue;
                pd.hasValue = true;
                pd.valueUniform = true;
                pd.value.assign(static_cast<std::size_t>(f.nComponents), 0.0);
            }
            // The point patches of the new mesh (names as before).
            std::vector<io::PatchFieldData> out(tgt.patches.size());
            for (std::size_t r = 0; r < tgt.patches.size(); ++r) {
                const label q = m.srcPatchOfTgt[r];
                for (const io::PatchFieldData& pd : f.patches)
                    if (pd.name == tgt.patches[r].name) out[r] = pd;
                if (out[r].name.empty() && q < 0 && r < f.patches.size()) out[r] = f.patches[r];
                out[r].name = tgt.patches[r].name;
            }
            f.patches = std::move(out);
            data.push_back(std::move(f));
        }
    }
    const std::string& sdir = meshToMesh_->snapshotDir;
    {
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(sdir, ec)) fs::remove(e.path(), ec);
    }
    io::WriteOptions wo;
    wo.binary = true;
    for (const io::FieldData& f : data) io::writeField(sdir + "/" + f.name, f, time_->timeName(), wo);

    auto overlay = std::make_shared<io::CaseOverlay>();
    overlay->time = io::TimeDir{time_->value(), time_->timeName()};
    overlay->mesh = std::move(tgt);
    overlay->extras = std::move(extras);
    overlay->fieldDir = sdir;
    meshToMesh_->meshWritten = false;

    auto st = std::make_unique<ResumeState>();
    st->time = std::move(time_);
    st->meshToMesh = meshToMesh_;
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
    st->mappedWalls = std::move(mappedWalls);
    carryFunctionObjects(*st, map);
    // OpenFOAM 13 clears the old time levels of the mapped fields.
    resumeOut_ = std::move(st);
    return true;
}

void IncompressibleSolver::restoreMappedWallValues(const std::vector<ResumeState::MappedWallValues>& values) {
    if (values.empty()) return;
    const NonConformalStitchLayout L = nonConformalStitchLayout(*mesh_);
    const fv::FieldRegistry& reg = ctx_->registry();
    for (const auto& s : L.sides) {
        if (!s.mapped) continue;
        const std::string& name = ctx_->patches()[static_cast<std::size_t>(s.patch)].name;
        for (const auto& mv : values) {
            if (mv.patch != name) continue;
            // (the registry holds the solver's own, non-const fields)
            if (const fv::volScalarField* f = reg.scalarField(mv.field))
                unconformMappedWall(const_cast<fv::volScalarField&>(*f), s, mv);
            else if (const fv::volVectorField* v = reg.vectorField(mv.field))
                unconformMappedWall(const_cast<fv::volVectorField&>(*v), s, mv);
        }
    }
}

void IncompressibleSolver::writeMeshToMeshMesh() const {
    if (!meshToMesh_ || meshToMesh_->meshWritten) return;
    const std::string tname = time_->timeName();
    const std::string rel = tname + (case_.region().empty() ? "" : "/" + case_.region()) + "/polyMesh";
    io::writePolyMesh(*movedMesh_, case_.dataDir() + "/" + rel, case_.control().writeOptions(), &case_.meshExtras(),
                      rel);
    meshToMesh_->meshWritten = true;
}

}  // namespace vela::solvers
