// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's internal-face mesh flux correction on moving non-conformal
// couples (PIMPLE `correctMeshPhi yes`), see vela/mesh/ncc_remap.hpp.
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>

#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/ncc_remap.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela {

namespace {

using Lists = std::vector<std::vector<scalar>>;

constexpr scalar kVSmall = std::numeric_limits<scalar>::min();  // OpenFOAM 13 vSmall
constexpr label kNoLayer = -std::numeric_limits<label>::max();

std::uint64_t edgeKey(label a, label b) {
    const auto lo = static_cast<std::uint64_t>(std::min(a, b)), hi = static_cast<std::uint64_t>(std::max(a, b));
    return (lo << 32) | hi;
}

bool isProcessorType(const std::string& t) {
    return t == "processor" || t == "processorCyclic" || t == "nonConformalProcessorCyclic";
}

bool decomposed() { return parallel::nRanks() > 1; }

label findPatch(const std::vector<Patch>& patches, const std::string& name) {
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (patches[i].name == name) return static_cast<label>(i);
    return -1;
}
scalar gSum(scalar x) { return decomposed() ? parallel::sum(x) : x; }
long long gSum(long long x) { return decomposed() ? parallel::sum(x) : x; }

// The values `send` holds for the faces of each processor patch of `m`
// (patch indices `procPatches`) swapped with the neighbour processor's: the
// two sides list their faces in the same order. One patch per neighbour.
template <class T>
std::vector<std::vector<T>> swapProcessorFaces(const PolyMesh& m, const std::vector<label>& procPatches,
                                               const std::vector<std::vector<T>>& send, int tag) {
    std::vector<std::vector<T>> recv(procPatches.size());
    parallel::Exchange ex;
    for (std::size_t i = 0; i < procPatches.size(); ++i) {
        const Patch& p = m.patches[static_cast<std::size_t>(procPatches[i])];
        recv[i].resize(static_cast<std::size_t>(p.size));
        ex.receive(p.coupling.neighbProcNo, tag, recv[i].data(), recv[i].size() * sizeof(T));
        ex.send(p.coupling.neighbProcNo, tag, send[i].data(), send[i].size() * sizeof(T));
    }
    ex.waitAll();
    return recv;
}

// The patches of type processor (in patch order), checked to have one per
// neighbour processor.
std::vector<label> processorPatches(const PolyMesh& m) {
    std::vector<label> list;
    std::vector<int> seen;
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
        const Patch& p = m.patches[pi];
        if (p.type == "processorCyclic" && p.size > 0)
            throw std::runtime_error("correctMeshPhi: processorCyclic patch " + p.name + " is not supported yet");
        if (p.type != "processor") continue;
        if (std::find(seen.begin(), seen.end(), p.coupling.neighbProcNo) != seen.end())
            throw std::runtime_error("correctMeshPhi: two processor patches to processor " +
                                     std::to_string(p.coupling.neighbProcNo) + " are not supported yet");
        seen.push_back(p.coupling.neighbProcNo);
        list.push_back(static_cast<label>(pi));
    }
    return list;
}

// The cells of an OpenFOAM polyMesh in primitiveMesh::calcCells order: per
// cell the faces it owns (ascending), then those it neighbours (ascending).
struct CellFaces {
    std::vector<label> offsets, faces;
    CellFaces(label nCells, const std::vector<label>& owner, const std::vector<label>& neighbour) {
        std::vector<label> n(static_cast<std::size_t>(nCells) + 1, 0);
        for (label c : owner) ++n[static_cast<std::size_t>(c) + 1];
        for (label c : neighbour) ++n[static_cast<std::size_t>(c) + 1];
        for (std::size_t i = 1; i < n.size(); ++i) n[i] += n[i - 1];
        offsets = n;
        faces.resize(static_cast<std::size_t>(n.back()));
        std::vector<label> fill(n.begin(), n.end() - 1);
        for (std::size_t f = 0; f < owner.size(); ++f)
            faces[static_cast<std::size_t>(fill[static_cast<std::size_t>(owner[f])]++)] = static_cast<label>(f);
        for (std::size_t f = 0; f < neighbour.size(); ++f)
            faces[static_cast<std::size_t>(fill[static_cast<std::size_t>(neighbour[f])]++)] = static_cast<label>(f);
    }
    label begin(label c) const { return offsets[static_cast<std::size_t>(c)]; }
    label end(label c) const { return offsets[static_cast<std::size_t>(c) + 1]; }
    label at(label k) const { return faces[static_cast<std::size_t>(k)]; }
};

// fvMeshSubset::setLargeCellSubset of the cells in `inSet` (syncPar): the
// sub-mesh, its cells' face lists (the base mesh's lists renumbered) and
// the maps back. `nbrUsing`, per boundary face of a processor patch,
// whether the neighbour processor's cell of the face is in its set (-1
// elsewhere): a processor face whose other side is not becomes an exposed
// face. The exposed faces' patch goes before the first processor patch
// (last in a serial run).
struct SubMesh {
    PolyMesh mesh;
    std::vector<label> cellMap, faceMap;
    std::vector<int> flip;  // exposed faces turned round
    std::vector<label> cellFaceOffsets, cellFaceList;
    label exposedPatch = -1;
    std::vector<label> patchMap;  // sub patch -> base patch (-1: exposed)
};

SubMesh subsetMesh(const PolyMesh& base, const CellFaces& baseCells, const std::vector<char>& inSet,
                   const std::vector<int>& nbrUsing) {
    SubMesh S;
    const label nF = base.nFaces(), nIF = base.nInternalFaces();
    std::vector<label> cellRenum(static_cast<std::size_t>(base.nCells), -1);
    for (label c = 0; c < base.nCells; ++c)
        if (inSet[static_cast<std::size_t>(c)]) {
            cellRenum[static_cast<std::size_t>(c)] = static_cast<label>(S.cellMap.size());
            S.cellMap.push_back(c);
        }
    std::vector<int> nUsing(static_cast<std::size_t>(nF), 0);
    for (label f = 0; f < nF; ++f) {
        if (inSet[static_cast<std::size_t>(base.owner[static_cast<std::size_t>(f)])])
            ++nUsing[static_cast<std::size_t>(f)];
        if (f < nIF && inSet[static_cast<std::size_t>(base.neighbour[static_cast<std::size_t>(f)])])
            ++nUsing[static_cast<std::size_t>(f)];
    }
    // doCoupledPatches: a face whose neighbour is no longer there is 3.
    for (label f = nIF; f < nF; ++f)
        if (nUsing[static_cast<std::size_t>(f)] == 1 && nbrUsing[static_cast<std::size_t>(f - nIF)] == 0)
            nUsing[static_cast<std::size_t>(f)] = 3;
    std::vector<label> faceRenum(static_cast<std::size_t>(nF), -1);
    auto take = [&](label f) {
        faceRenum[static_cast<std::size_t>(f)] = static_cast<label>(S.faceMap.size());
        S.faceMap.push_back(f);
    };
    for (label f = 0; f < nIF; ++f)
        if (nUsing[static_cast<std::size_t>(f)] == 2) take(f);
    const label nSubIF = static_cast<label>(S.faceMap.size());
    const std::size_t nOld = base.patches.size();
    std::size_t firstProc = nOld;
    for (std::size_t pi = 0; pi < nOld; ++pi)
        if (isProcessorType(base.patches[pi].type)) {
            firstProc = pi;
            break;
        }
    // sizes[pi] of base patch pi; sizes[nOld] of the exposed faces.
    std::vector<label> sizes(nOld + 1, 0);
    auto takePatches = [&](std::size_t from, std::size_t to) {
        for (std::size_t pi = from; pi < to; ++pi) {
            const Patch& p = base.patches[pi];
            for (label f = p.start; f < p.start + p.size; ++f)
                if (nUsing[static_cast<std::size_t>(f)] == 1) {
                    take(f);
                    ++sizes[pi];
                }
        }
    };
    takePatches(0, firstProc);
    for (label f = 0; f < nIF; ++f)
        if (nUsing[static_cast<std::size_t>(f)] == 1) {
            take(f);
            ++sizes[nOld];
        }
    for (label f = nIF; f < nF; ++f)
        if (nUsing[static_cast<std::size_t>(f)] == 3) {
            take(f);
            ++sizes[nOld];
        }
    takePatches(firstProc, nOld);
    // Points in base order.
    std::vector<label> pointRenum(static_cast<std::size_t>(base.nPoints()), -1);
    for (label f : S.faceMap)
        for (label k = 0; k < base.faceSize(f); ++k) pointRenum[static_cast<std::size_t>(base.face(f)[k])] = 0;
    for (label p = 0; p < base.nPoints(); ++p)
        if (pointRenum[static_cast<std::size_t>(p)] == 0) {
            pointRenum[static_cast<std::size_t>(p)] = static_cast<label>(S.mesh.points.size());
            S.mesh.points.push_back(base.points[static_cast<std::size_t>(p)]);
        }
    PolyMesh& m = S.mesh;
    m.nCells = static_cast<label>(S.cellMap.size());
    m.faceOffsets.push_back(0);
    S.flip.assign(S.faceMap.size(), 0);
    for (std::size_t sf = 0; sf < S.faceMap.size(); ++sf) {
        const label f = S.faceMap[sf];
        const label n = base.faceSize(f);
        const label* v = base.face(f);
        const label own = base.owner[static_cast<std::size_t>(f)];
        const bool reverse = static_cast<label>(sf) >= nSubIF && f < nIF && !inSet[static_cast<std::size_t>(own)];
        if (reverse) {
            // face::reverseFace: the first point stays, the rest turn round.
            S.flip[sf] = 1;
            m.faceVertices.push_back(pointRenum[static_cast<std::size_t>(v[0])]);
            for (label k = n - 1; k >= 1; --k) m.faceVertices.push_back(pointRenum[static_cast<std::size_t>(v[k])]);
        } else {
            for (label k = 0; k < n; ++k) m.faceVertices.push_back(pointRenum[static_cast<std::size_t>(v[k])]);
        }
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        const label nei = f < nIF ? base.neighbour[static_cast<std::size_t>(f)] : -1;
        if (static_cast<label>(sf) < nSubIF) {
            m.owner.push_back(cellRenum[static_cast<std::size_t>(own)]);
            m.neighbour.push_back(cellRenum[static_cast<std::size_t>(nei)]);
        } else {
            m.owner.push_back(reverse ? cellRenum[static_cast<std::size_t>(nei)]
                                      : cellRenum[static_cast<std::size_t>(own)]);
        }
    }
    label start = nSubIF;
    std::vector<std::size_t> order;
    for (std::size_t pi = 0; pi < firstProc; ++pi) order.push_back(pi);
    order.push_back(nOld);
    for (std::size_t pi = firstProc; pi < nOld; ++pi) order.push_back(pi);
    for (const std::size_t pi : order) {
        Patch p;
        if (pi < nOld) {
            p.name = base.patches[pi].name;
            // No stitching of the sub-mesh: it is conformal (fvMeshSubset).
            p.type = base.patches[pi].type.rfind("nonConformal", 0) == 0 ? "patch" : base.patches[pi].type;
            if (p.type == "processor") p.coupling.neighbProcNo = base.patches[pi].coupling.neighbProcNo;
        } else {
            p.name = "oldInternalFaces";
            p.type = "internal";
            S.exposedPatch = static_cast<label>(m.patches.size());
        }
        p.start = start;
        p.size = sizes[pi];
        start += p.size;
        m.patches.push_back(p);
        S.patchMap.push_back(pi < nOld ? static_cast<label>(pi) : -1);
    }
    // The cells' face lists: the base mesh's, renumbered.
    S.cellFaceOffsets.push_back(0);
    for (label c : S.cellMap) {
        for (label k = baseCells.begin(c); k < baseCells.end(c); ++k)
            S.cellFaceList.push_back(faceRenum[static_cast<std::size_t>(baseCells.at(k))]);
        S.cellFaceOffsets.push_back(static_cast<label>(S.cellFaceList.size()));
    }
    return S;
}

// OpenFOAM's lduMatrix on the sub-mesh (symmetric), with the processor
// faces as interfaces: per interface face its cell and interfaceBouCoeffs,
// and `nbr` giving the neighbour processor's values of a cell field there.
struct SubMatrix {
    const std::vector<label>& l;
    const std::vector<label>& u;
    std::vector<scalar> diag, upper;
    std::vector<label> ownerStart;
    std::vector<label> ifCell;
    std::vector<scalar> ifBou;
    std::function<std::vector<scalar>(const std::vector<scalar>&)> nbr;
    std::vector<scalar> neighbours(const std::vector<scalar>& x) const { return nbr ? nbr(x) : std::vector<scalar>(); }
    std::vector<scalar> Amul(const std::vector<scalar>& x) const {
        std::vector<scalar> y(diag.size());
        for (std::size_t c = 0; c < diag.size(); ++c) y[c] = diag[c] * x[c];
        for (std::size_t f = 0; f < upper.size(); ++f) {
            y[static_cast<std::size_t>(u[f])] += upper[f] * x[static_cast<std::size_t>(l[f])];
            y[static_cast<std::size_t>(l[f])] += upper[f] * x[static_cast<std::size_t>(u[f])];
        }
        const std::vector<scalar> pN = neighbours(x);
        for (std::size_t k = 0; k < ifCell.size(); ++k) y[static_cast<std::size_t>(ifCell[k])] -= ifBou[k] * pN[k];
        return y;
    }
    std::vector<scalar> sumA() const {
        std::vector<scalar> s = diag;
        for (std::size_t f = 0; f < upper.size(); ++f) {
            s[static_cast<std::size_t>(u[f])] += upper[f];
            s[static_cast<std::size_t>(l[f])] += upper[f];
        }
        for (std::size_t k = 0; k < ifCell.size(); ++k) s[static_cast<std::size_t>(ifCell[k])] -= ifBou[k];
        return s;
    }
    std::vector<scalar> residual(const std::vector<scalar>& x, const std::vector<scalar>& b) const {
        std::vector<scalar> r(diag.size());
        for (std::size_t c = 0; c < diag.size(); ++c) r[c] = b[c] - diag[c] * x[c];
        for (std::size_t f = 0; f < upper.size(); ++f) {
            r[static_cast<std::size_t>(u[f])] -= upper[f] * x[static_cast<std::size_t>(l[f])];
            r[static_cast<std::size_t>(l[f])] -= upper[f] * x[static_cast<std::size_t>(u[f])];
        }
        const std::vector<scalar> pN = neighbours(x);
        for (std::size_t k = 0; k < ifCell.size(); ++k) r[static_cast<std::size_t>(ifCell[k])] -= -ifBou[k] * pN[k];
        return r;
    }
    // OpenFOAM's GaussSeidel / symGaussSeidel sweep (bPrime carried from
    // the forward into the backward pass; the interfaces from x before the
    // sweep, with the sign turned round).
    void sweep(std::vector<scalar>& x, const std::vector<scalar>& b, bool symmetric) const {
        std::vector<scalar> bp = b;
        {
            const std::vector<scalar> pN = neighbours(x);
            for (std::size_t k = 0; k < ifCell.size(); ++k)
                bp[static_cast<std::size_t>(ifCell[k])] -= -ifBou[k] * pN[k];
        }
        const label n = static_cast<label>(diag.size());
        auto cell = [&](label c) {
            const label f0 = ownerStart[static_cast<std::size_t>(c)], f1 = ownerStart[static_cast<std::size_t>(c) + 1];
            scalar xi = bp[static_cast<std::size_t>(c)];
            for (label f = f0; f < f1; ++f)
                xi -= upper[static_cast<std::size_t>(f)] * x[static_cast<std::size_t>(u[static_cast<std::size_t>(f)])];
            xi /= diag[static_cast<std::size_t>(c)];
            for (label f = f0; f < f1; ++f)
                bp[static_cast<std::size_t>(u[static_cast<std::size_t>(f)])] -= upper[static_cast<std::size_t>(f)] * xi;
            x[static_cast<std::size_t>(c)] = xi;
        };
        for (label c = 0; c < n; ++c) cell(c);
        if (symmetric)
            for (label c = n - 1; c >= 0; --c) cell(c);
    }
};

scalar sumMag(const std::vector<scalar>& v) {
    scalar s = 0;
    for (scalar x : v) s += std::abs(x);
    return gSum(s);
}

// OpenFOAM 13 smoothSolver with a GaussSeidel or symGaussSeidel smoother.
linalg::SolverPerformance smoothSolve(const SubMatrix& A, std::vector<scalar>& x, const std::vector<scalar>& b,
                                      const linalg::SolverControls& c) {
    const bool sym = c.smoother == "symGaussSeidel";
    if (c.solver != "smoothSolver" || (!sym && c.smoother != "GaussSeidel"))
        throw std::runtime_error(
            "correctMeshPhi: solvers/MeshPhi must be smoothSolver with smoother GaussSeidel or "
            "symGaussSeidel (" +
            c.solver + " " + c.smoother + " is not supported yet)");
    if (c.nSweeps < 1) throw std::runtime_error("correctMeshPhi: solvers/MeshPhi nSweeps must be positive");
    linalg::SolverPerformance perf;
    perf.solverName = "smoothSolver";
    perf.fieldName = "MeshPhi";
    const std::vector<scalar> Ax = A.Amul(x);
    std::vector<scalar> t = A.sumA();
    scalar avg = 0;
    for (scalar v : x) avg += v;
    avg = gSum(avg);
    const long long n = gSum(static_cast<long long>(x.size()));
    avg = n > 0 ? avg / static_cast<scalar>(n) : scalar(0);
    for (scalar& v : t) v *= avg;
    scalar nf = 0;
    for (std::size_t i = 0; i < x.size(); ++i) nf += std::abs(Ax[i] - t[i]) + std::abs(b[i] - t[i]);
    nf = gSum(nf);
    nf += scalar(1e-20);
    {
        std::vector<scalar> r(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) r[i] = b[i] - Ax[i];
        perf.initialResidual = sumMag(r) / nf;
    }
    perf.finalResidual = perf.initialResidual;
    const scalar small = std::numeric_limits<scalar>::epsilon();
    auto converged = [&] {
        return perf.finalResidual < c.tolerance ||
               (c.relTol > small && perf.finalResidual < c.relTol * perf.initialResidual);
    };
    if (c.minIter > 0 || !converged()) {
        do {
            for (label s = 0; s < c.nSweeps; ++s) A.sweep(x, b, sym);
            perf.finalResidual = sumMag(A.residual(x, b)) / nf;
        } while (((perf.nIterations += c.nSweeps) < c.maxIter && !converged()) || perf.nIterations < c.minIter);
    }
    perf.converged = converged();
    return perf;
}

// The sub-mesh's surface integral of a face field (fvc::surfaceIntegrate).
std::vector<scalar> surfaceIntegrate(const PolyMesh& m, const std::vector<scalar>& phi, const std::vector<scalar>& V) {
    std::vector<scalar> s(static_cast<std::size_t>(m.nCells), scalar(0));
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        s[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])] += phi[static_cast<std::size_t>(f)];
        s[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])] -= phi[static_cast<std::size_t>(f)];
    }
    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f)
        s[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])] += phi[static_cast<std::size_t>(f)];
    for (std::size_t c = 0; c < s.size(); ++c) s[c] /= V[c];
    return s;
}

// FvFaceCellWave on the (conformal) sub-mesh: faces by sub-mesh face index,
// internal faces then the patches' faces, as OpenFOAM's (patch, face) pairs
// order them. In a decomposed run the changed faces of the processor
// patches go to the neighbour processor at the start and after each
// cellToFace (handleProcPatches), and the counts are over all processors.
template <class Info, class Rules>
struct FaceCellWave {
    const SubMesh& S;
    std::vector<Info>& faceInfo;
    std::vector<Info>& cellInfo;
    Rules& rules;
    std::vector<char> faceChanged, cellChanged;
    std::vector<label> changedFaces, changedCells;
    std::vector<label> procPatches;
    int tag = 0;
    FaceCellWave(const SubMesh& s, std::vector<Info>& fi, std::vector<Info>& ci, Rules& r, std::vector<label> pp = {},
                 int t = 0)
        : S(s),
          faceInfo(fi),
          cellInfo(ci),
          rules(r),
          faceChanged(fi.size(), 0),
          cellChanged(ci.size(), 0),
          procPatches(std::move(pp)),
          tag(t) {}
    struct Sent {
        char changed;
        Info info;
    };
    void handleProcPatches() {
        if (!decomposed()) return;
        const PolyMesh& m = S.mesh;
        std::vector<std::vector<Sent>> send(procPatches.size());
        for (std::size_t i = 0; i < procPatches.size(); ++i) {
            const Patch& p = m.patches[static_cast<std::size_t>(procPatches[i])];
            for (label f = p.start; f < p.start + p.size; ++f)
                send[i].push_back(
                    Sent{faceChanged[static_cast<std::size_t>(f)], faceInfo[static_cast<std::size_t>(f)]});
        }
        const std::vector<std::vector<Sent>> recv = swapProcessorFaces(m, procPatches, send, tag);
        for (std::size_t i = 0; i < procPatches.size(); ++i) {
            const Patch& p = m.patches[static_cast<std::size_t>(procPatches[i])];
            for (label k = 0; k < p.size; ++k) {
                const Sent& r = recv[i][static_cast<std::size_t>(k)];
                if (!r.changed) continue;
                const label f = p.start + k;
                Info& me = faceInfo[static_cast<std::size_t>(f)];
                if (me == r.info) continue;
                if (rules.mergeFace(f, r.info, me) && !faceChanged[static_cast<std::size_t>(f)]) {
                    faceChanged[static_cast<std::size_t>(f)] = 1;
                    changedFaces.push_back(f);
                }
            }
        }
    }
    static label total(std::size_t n) { return static_cast<label>(gSum(static_cast<long long>(n))); }
    void setFaceInfo(const std::vector<label>& faces, const std::vector<Info>& infos) {
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const label f = faces[i];
            faceInfo[static_cast<std::size_t>(f)] = infos[i];
            faceChanged[static_cast<std::size_t>(f)] = 1;
            changedFaces.push_back(f);
        }
    }
    void toCell(label c, label f) {
        Info& ci = cellInfo[static_cast<std::size_t>(c)];
        const Info& fi = faceInfo[static_cast<std::size_t>(f)];
        if (ci == fi) return;
        if (rules.updateCell(c, f, fi, ci) && !cellChanged[static_cast<std::size_t>(c)]) {
            cellChanged[static_cast<std::size_t>(c)] = 1;
            changedCells.push_back(c);
        }
    }
    label faceToCell() {
        const PolyMesh& m = S.mesh;
        for (label f : changedFaces) {
            toCell(m.owner[static_cast<std::size_t>(f)], f);
            if (f < m.nInternalFaces()) toCell(m.neighbour[static_cast<std::size_t>(f)], f);
            faceChanged[static_cast<std::size_t>(f)] = 0;
        }
        changedFaces.clear();
        return total(changedCells.size());
    }
    label cellToFace() {
        for (label c : changedCells) {
            const Info& ci = cellInfo[static_cast<std::size_t>(c)];
            for (label k = S.cellFaceOffsets[static_cast<std::size_t>(c)];
                 k < S.cellFaceOffsets[static_cast<std::size_t>(c) + 1]; ++k) {
                const label f = S.cellFaceList[static_cast<std::size_t>(k)];
                Info& fi = faceInfo[static_cast<std::size_t>(f)];
                if (fi == ci) continue;
                if (rules.updateFace(f, c, ci, fi) && !faceChanged[static_cast<std::size_t>(f)]) {
                    faceChanged[static_cast<std::size_t>(f)] = 1;
                    changedFaces.push_back(f);
                }
            }
            cellChanged[static_cast<std::size_t>(c)] = 0;
        }
        changedCells.clear();
        handleProcPatches();
        return total(changedFaces.size());
    }
    label iterate(label maxIter) {
        handleProcPatches();
        label iter = 0;
        while (iter < maxIter) {
            if (faceToCell() == 0) break;
            if (cellToFace() == 0) break;
            ++iter;
        }
        return iter;
    }
};

// meshPhiPreCorrectInfo: the layer from the couples and the coupled area
// carried through it.
struct PreInfo {
    label layer = kNoLayer;
    scalar weight = std::numeric_limits<scalar>::quiet_NaN();
    bool valid() const { return layer != kNoLayer; }
    bool operator==(const PreInfo& o) const { return layer == o.layer && weight == o.weight; }
};
struct PreRules {
    bool updateCell(label, label, const PreInfo& nb, PreInfo& me) {
        if (!me.valid()) {
            me.layer = nb.layer + 1;
            me.weight = 0;
        }
        if (me.layer > nb.layer) {
            me.weight += nb.weight;
            return true;
        }
        return false;
    }
    bool updateFace(label, label, const PreInfo& nb, PreInfo& me) {
        if (!me.valid()) me.layer = nb.layer + 1;
        if (me.layer > nb.layer) {
            me.weight = nb.weight;
            return true;
        }
        return false;
    }
    // From the other side of a processor face.
    bool mergeFace(label, const PreInfo& nb, PreInfo& me) {
        if (me.layer < nb.layer) {
            me.layer = nb.layer;
            me.weight = nb.weight;
        }
        return true;
    }
};

// meshPhiCorrectInfo: a face's flux correction or a cell's change of its
// volume error.
struct CorrInfo {
    enum class Shape { invalid, face, cell } shape = Shape::invalid;
    scalar delta = std::numeric_limits<scalar>::quiet_NaN();
    bool valid() const { return shape != Shape::invalid; }
    bool operator==(const CorrInfo& o) const { return shape == o.shape && delta == o.delta; }
    static CorrInfo face() {
        CorrInfo i;
        i.shape = Shape::face;
        i.delta = 0;
        return i;
    }
    scalar deltaPhi() const {
        if (shape != Shape::face) throw std::logic_error("correctMeshPhi: face data requested from a non-face");
        return delta;
    }
    scalar deltaDVdtError() const {
        if (shape != Shape::cell) throw std::logic_error("correctMeshPhi: cell data requested from a non-cell");
        return delta;
    }
};
struct CorrRules {
    const PolyMesh& m;
    const std::vector<PreInfo>& facePci;
    const std::vector<PreInfo>& cellPci;
    const std::vector<scalar>& dVdtError;
    label sign(label f, label c) const {
        return f < m.nInternalFaces() ? (m.owner[static_cast<std::size_t>(f)] == c ? 1 : -1) : 1;
    }
    bool updateCell(label c, label f, const CorrInfo& nb, CorrInfo& me) {
        const PreInfo& mine = cellPci[static_cast<std::size_t>(c)];
        const PreInfo& theirs = facePci[static_cast<std::size_t>(f)];
        if (!me.valid()) {
            me.shape = CorrInfo::Shape::cell;
            me.delta = 0;
        }
        if (mine.layer < theirs.layer) {
            me.delta -= static_cast<scalar>(sign(f, c)) * nb.deltaPhi();
            return true;
        }
        return false;
    }
    bool updateFace(label f, label c, const CorrInfo& nb, CorrInfo& me) {
        const PreInfo& mine = facePci[static_cast<std::size_t>(f)];
        const PreInfo& theirs = cellPci[static_cast<std::size_t>(c)];
        if (!me.valid()) {
            me.shape = CorrInfo::Shape::face;
            me.delta = 0;
        }
        if (mine.layer < theirs.layer) {
            me.delta = static_cast<scalar>(sign(f, c)) * mine.weight / theirs.weight *
                       (dVdtError[static_cast<std::size_t>(c)] + nb.deltaDVdtError());
            return true;
        }
        return false;
    }
    bool mergeFace(label, const CorrInfo& nb, CorrInfo& me) {
        if (!me.valid()) {
            me.shape = CorrInfo::Shape::face;
            me.delta = 0;
        }
        me.delta = -nb.deltaPhi();
        return true;
    }
};

}  // namespace

void correctNonConformalMeshPhi(const NonConformalMeshPhiCorrection& C, const NonConformalStitchLayout& L, Lists& side,
                                const Lists& remote, Lists& orig, Lists& error, Array<scalar>& meshFlux) {
    const PolyMesh& pm = *C.poly;
    const FvMesh& mesh = *C.mesh;
    const std::vector<Patch>& fvPatches = mesh.patches();
    if (fvPatches.size() != pm.patches.size())
        throw std::logic_error("correctMeshPhi: the FvMesh and PolyMesh patches differ");
    const label nIF = pm.nInternalFaces(), nF = pm.nFaces(), nB = nF - nIF;
    const scalar dt = static_cast<scalar>(C.deltaT);
    std::vector<scalar> m = meshFlux.toHost();
    const std::vector<scalar> V = mesh.hostCellVolumes();  // only the volumes: no whole host geometry per move
    const std::vector<scalar> V0 = mesh.V0().toHost();
    std::vector<label> bFacePatch(static_cast<std::size_t>(nB), -1);
    for (std::size_t pi = 0; pi < pm.patches.size(); ++pi)
        for (label f = pm.patches[pi].start; f < pm.patches[pi].start + pm.patches[pi].size; ++f)
            bFacePatch[static_cast<std::size_t>(f - nIF)] = static_cast<label>(pi);
    // The FvMesh face of a (non-stitched) poly boundary face: on a coupled
    // (processor) patch the coupled internal face that holds its flux.
    auto fvFace = [&](label f) {
        const label pi = bFacePatch[static_cast<std::size_t>(f - nIF)];
        const label k = f - pm.patches[static_cast<std::size_t>(pi)].start;
        if (mesh.coupledPatch(pi)) return mesh.coupledFace(pi, k);
        return fvPatches[static_cast<std::size_t>(pi)].start + k;
    };
    auto origPolyFace = [&](const NonConformalStitchLayout::Orig& o, label k) {
        return pm.patches[static_cast<std::size_t>(o.patch)].start + k;
    };
    // A nonConformalProcessorCyclic side owns as its couple patch does.
    std::vector<char> ownerSide(L.sides.size(), 0);
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        const auto& s = L.sides[i];
        if (s.nbrProc >= 0) {
            const Patch& p = pm.patches[static_cast<std::size_t>(s.patch)];
            const label ri = findPatch(pm.patches, p.coupling.referPatch);
            const label ni =
                ri < 0 ? -1 : findPatch(pm.patches, pm.patches[static_cast<std::size_t>(ri)].coupling.neighbourPatch);
            if (ri < 0 || ni < 0) throw std::runtime_error("correctMeshPhi: no couple patch for " + p.name);
            ownerSide[i] = ri < ni;
        } else {
            ownerSide[i] = s.nbr >= 0 && static_cast<label>(i) < s.nbr;
        }
    }
    auto isOwner = [&](std::size_t i) { return ownerSide[i] != 0; };
    // The other side's values of a stitched face.
    auto other = [&](std::size_t i) -> const std::vector<scalar>& {
        const auto& s = L.sides[i];
        const std::vector<scalar>& o = s.nbrProc >= 0 ? remote[i] : side[static_cast<std::size_t>(s.nbr)];
        if (o.size() != side[i].size())
            throw std::logic_error("correctMeshPhi: the two sides have different stitched faces");
        return o;
    };

    // Step 1: the owner original faces with stitched parts and their
    // stitched area.
    std::vector<char> bOwnerOrig(static_cast<std::size_t>(nB), 0);
    std::vector<scalar> bNccMagSf(static_cast<std::size_t>(nB), scalar(0));
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        if (!isOwner(i)) continue;
        const auto& s = L.sides[i];
        const auto& o = L.origs[static_cast<std::size_t>(s.orig)];
        for (label k = 0; k < s.nActive; ++k) {
            const label b = origPolyFace(o, s.origFace[static_cast<std::size_t>(k)]) - nIF;
            bOwnerOrig[static_cast<std::size_t>(b)] = 1;
            bNccMagSf[static_cast<std::size_t>(b)] += s.magSf[static_cast<std::size_t>(k)];
        }
    }
    // Step 2: the cells around the edges between two coupled owner
    // original faces.
    std::unordered_map<std::uint64_t, int> edgeCount;  // edges of the owner original patches
    std::vector<char> ownerOrigPatch(pm.patches.size(), 0);
    for (std::size_t i = 0; i < L.sides.size(); ++i)
        if (isOwner(i))
            ownerOrigPatch[static_cast<std::size_t>(L.origs[static_cast<std::size_t>(L.sides[i].orig)].patch)] = 1;
    std::vector<char> onOrig(static_cast<std::size_t>(pm.nPoints()), 0);
    for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
        if (!ownerOrigPatch[pi]) continue;
        for (label f = pm.patches[pi].start; f < pm.patches[pi].start + pm.patches[pi].size; ++f) {
            const label n = pm.faceSize(f);
            const label* v = pm.face(f);
            for (label k = 0; k < n; ++k) {
                edgeCount.emplace(edgeKey(v[k], v[(k + 1) % n]), 0);
                onOrig[static_cast<std::size_t>(v[k])] = 1;
            }
        }
    }
    // (decomposed: as OpenFOAM's nonConformalBoundary, also the edges of this
    // processor's processor faces that are edges of another processor's
    // owner original faces, which none of its own may touch)
    if (decomposed()) {
        if (!C.pointAddr || C.pointAddr->size() != static_cast<std::size_t>(pm.nPoints()))
            throw std::logic_error("correctMeshPhi: a decomposed run needs the global point numbers");
        const std::vector<label>& gp = *C.pointAddr;
        auto globalKey = [&](std::uint64_t e) {
            return edgeKey(gp[static_cast<std::size_t>(e >> 32)], gp[static_cast<std::size_t>(e & 0xffffffffu)]);
        };
        std::vector<std::uint64_t> mine;
        mine.reserve(edgeCount.size());
        for (const auto& en : edgeCount) mine.push_back(globalKey(en.first));
        const std::vector<std::uint64_t> all = parallel::allGathervOf(mine);
        const std::unordered_set<std::uint64_t> origEdges(all.begin(), all.end());
        for (const label pi : processorPatches(pm)) {
            const Patch& p = pm.patches[static_cast<std::size_t>(pi)];
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label n = pm.faceSize(f);
                const label* v = pm.face(f);
                for (label k = 0; k < n; ++k) {
                    const label a = v[k], b = v[(k + 1) % n];
                    const std::uint64_t e = edgeKey(a, b);
                    if (edgeCount.count(e) || !origEdges.count(globalKey(e))) continue;
                    edgeCount.emplace(e, 0);
                    onOrig[static_cast<std::size_t>(a)] = onOrig[static_cast<std::size_t>(b)] = 1;
                }
            }
        }
    }
    std::unordered_map<std::uint64_t, std::vector<label>> edgeFaces;
    for (label f = 0; f < nF; ++f) {
        const label n = pm.faceSize(f);
        const label* v = pm.face(f);
        for (label k = 0; k < n; ++k) {
            const label a = v[k], b = v[(k + 1) % n];
            if (!onOrig[static_cast<std::size_t>(a)] || !onOrig[static_cast<std::size_t>(b)]) continue;
            const auto it = edgeCount.find(edgeKey(a, b));
            if (it == edgeCount.end()) continue;
            edgeFaces[it->first].push_back(f);
            if (f >= nIF && bOwnerOrig[static_cast<std::size_t>(f - nIF)]) ++it->second;
        }
    }
    // syncEdgeList (plusEqOp) of the counts over the processors that share
    // an edge (by the edge's global points).
    const std::vector<label> baseProc = processorPatches(pm);
    if (decomposed()) {
        if (!C.pointAddr || C.pointAddr->size() != static_cast<std::size_t>(pm.nPoints()))
            throw std::logic_error("correctMeshPhi: a decomposed run needs the global point numbers");
        const std::vector<label>& gp = *C.pointAddr;
        std::vector<char> onProc(static_cast<std::size_t>(pm.nPoints()), 0);
        for (const label pi : baseProc) {
            const Patch& p = pm.patches[static_cast<std::size_t>(pi)];
            for (label f = p.start; f < p.start + p.size; ++f)
                for (label k = 0; k < pm.faceSize(f); ++k) onProc[static_cast<std::size_t>(pm.face(f)[k])] = 1;
        }
        struct EdgeCount {
            std::uint64_t key;
            long long n;
        };
        std::vector<EdgeCount> shared;
        std::unordered_map<std::uint64_t, std::uint64_t> globalKey;
        for (const auto& [e, n] : edgeCount) {
            const label a = static_cast<label>(e >> 32), b = static_cast<label>(e & 0xffffffffu);
            if (!onProc[static_cast<std::size_t>(a)] || !onProc[static_cast<std::size_t>(b)]) continue;
            const std::uint64_t g = edgeKey(gp[static_cast<std::size_t>(a)], gp[static_cast<std::size_t>(b)]);
            globalKey[e] = g;
            shared.push_back(EdgeCount{g, n});
        }
        const std::vector<EdgeCount> all = parallel::allGathervOf(shared);
        std::unordered_map<std::uint64_t, long long> sum;
        for (const EdgeCount& c : all) sum[c.key] += c.n;
        for (auto& [e, n] : edgeCount) {
            const auto it = globalKey.find(e);
            if (it != globalKey.end()) n = static_cast<int>(sum[it->second]);
        }
    }
    std::vector<char> inSet(static_cast<std::size_t>(pm.nCells), 0);
    for (const auto& [e, n] : edgeCount) {
        if (n < 2) continue;
        for (label f : edgeFaces[e]) {
            inSet[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])] = 1;
            if (f < nIF) inSet[static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)])] = 1;
        }
    }
    // Whether the other side's cell of each processor face is in its set.
    std::vector<int> nbrUsing(static_cast<std::size_t>(nB), -1);
    if (decomposed()) {
        std::vector<std::vector<int>> send(baseProc.size());
        for (std::size_t i = 0; i < baseProc.size(); ++i) {
            const Patch& p = pm.patches[static_cast<std::size_t>(baseProc[i])];
            for (label f = p.start; f < p.start + p.size; ++f)
                send[i].push_back(inSet[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])] ? 1 : 0);
        }
        const auto recv = swapProcessorFaces(pm, baseProc, send, 7361);
        for (std::size_t i = 0; i < baseProc.size(); ++i) {
            const Patch& p = pm.patches[static_cast<std::size_t>(baseProc[i])];
            for (label k = 0; k < p.size; ++k)
                nbrUsing[static_cast<std::size_t>(p.start + k - nIF)] = recv[i][static_cast<std::size_t>(k)];
        }
    }
    const CellFaces baseCells(pm.nCells, pm.owner, pm.neighbour);
    const SubMesh S = subsetMesh(pm, baseCells, inSet, nbrUsing);
    const PolyMesh& sm = S.mesh;
    const label sNC = sm.nCells, sNF = sm.nFaces(), sNIF = sm.nInternalFaces();
    for (std::size_t pi = 0; pi < sm.patches.size(); ++pi) {
        const std::string& t = sm.patches[pi].type;
        if (sm.patches[pi].size > 0 && (t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip"))
            throw std::runtime_error("correctMeshPhi: coupled patch " + sm.patches[pi].name +
                                     " next to the non-conformal couples is not supported yet");
    }
    const MeshGeometry sg = computeGeometry(sm);
    std::vector<label> subOfBFace(static_cast<std::size_t>(nB), -1);
    for (label sf = sNIF; sf < sNF; ++sf) {
        const label f = S.faceMap[static_cast<std::size_t>(sf)];
        if (f >= nIF) subOfBFace[static_cast<std::size_t>(f - nIF)] = sf;
    }
    // Regions of the sub-mesh (regionSplit) and a reference cell each.
    std::vector<label> region(static_cast<std::size_t>(sNC), -1);
    std::vector<label> refCells;
    {
        std::vector<std::vector<label>> nbrs(static_cast<std::size_t>(sNC));
        for (label f = 0; f < sNIF; ++f) {
            nbrs[static_cast<std::size_t>(sm.owner[static_cast<std::size_t>(f)])].push_back(
                sm.neighbour[static_cast<std::size_t>(f)]);
            nbrs[static_cast<std::size_t>(sm.neighbour[static_cast<std::size_t>(f)])].push_back(
                sm.owner[static_cast<std::size_t>(f)]);
        }
        for (label c = 0; c < sNC; ++c) {
            if (region[static_cast<std::size_t>(c)] >= 0) continue;
            const label r = static_cast<label>(refCells.size());
            refCells.push_back(c);
            std::vector<label> stack{c};
            region[static_cast<std::size_t>(c)] = r;
            while (!stack.empty()) {
                const label x = stack.back();
                stack.pop_back();
                for (label y : nbrs[static_cast<std::size_t>(x)])
                    if (region[static_cast<std::size_t>(y)] < 0) {
                        region[static_cast<std::size_t>(y)] = r;
                        stack.push_back(y);
                    }
            }
        }
    }
    // regionSplit over all processors: each local region starts with its
    // global number (processor offset + local number) and takes the least
    // number met across the processor faces until none changes. A region's
    // reference cell is its first cell on the lowest processor holding it,
    // the one whose number it ends with.
    const std::vector<label> subProc = processorPatches(sm);
    std::size_t nRegions = refCells.size();
    if (decomposed()) {
        const std::vector<long long> counts = parallel::allGather(static_cast<long long>(refCells.size()));
        long long offset = 0, nGlobal = 0;
        for (int r = 0; r < static_cast<int>(counts.size()); ++r) {
            if (r < parallel::myRank()) offset += counts[static_cast<std::size_t>(r)];
            nGlobal += counts[static_cast<std::size_t>(r)];
        }
        std::vector<long long> number(refCells.size());
        for (std::size_t r = 0; r < number.size(); ++r) number[r] = offset + static_cast<long long>(r);
        for (;;) {
            std::vector<std::vector<long long>> send(subProc.size());
            for (std::size_t i = 0; i < subProc.size(); ++i) {
                const Patch& p = sm.patches[static_cast<std::size_t>(subProc[i])];
                for (label f = p.start; f < p.start + p.size; ++f)
                    send[i].push_back(number[static_cast<std::size_t>(
                        region[static_cast<std::size_t>(sm.owner[static_cast<std::size_t>(f)])])]);
            }
            const auto recv = swapProcessorFaces(sm, subProc, send, 7362);
            bool changed = false;
            for (std::size_t i = 0; i < subProc.size(); ++i) {
                const Patch& p = sm.patches[static_cast<std::size_t>(subProc[i])];
                for (label k = 0; k < p.size; ++k) {
                    const std::size_t r = static_cast<std::size_t>(
                        region[static_cast<std::size_t>(sm.owner[static_cast<std::size_t>(p.start + k)])]);
                    if (recv[i][static_cast<std::size_t>(k)] < number[r]) {
                        number[r] = recv[i][static_cast<std::size_t>(k)];
                        changed = true;
                    }
                }
            }
            if (!parallel::any(changed)) break;
        }
        // Renumber: region = global number; keep the reference cells this
        // processor holds.
        std::vector<label> refs(static_cast<std::size_t>(nGlobal), -1);
        for (std::size_t r = 0; r < number.size(); ++r)
            if (number[r] == offset + static_cast<long long>(r))
                refs[static_cast<std::size_t>(number[r])] = refCells[r];
        for (label c = 0; c < sNC; ++c)
            region[static_cast<std::size_t>(c)] =
                static_cast<label>(number[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])]);
        refCells.clear();
        for (const label rc : refs)
            if (rc >= 0) refCells.push_back(rc);
        nRegions = static_cast<std::size_t>(nGlobal);
    }
    auto regionOfOrigFace = [&](label polyFace) {
        const label sf = subOfBFace[static_cast<std::size_t>(polyFace - nIF)];
        if (sf < 0)
            throw std::runtime_error("correctMeshPhi: a coupled original face lies outside the corrected cells");
        return region[static_cast<std::size_t>(sm.owner[static_cast<std::size_t>(sf)])];
    };

    // Step 3: the owner sides take the neighbour sides' fluxes, offset to
    // keep each region's total.
    std::vector<scalar> regionError(nRegions, scalar(0)), regionMagSf(nRegions, kVSmall);
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        if (!isOwner(i)) continue;
        const auto& s = L.sides[i];
        const auto& o = L.origs[static_cast<std::size_t>(s.orig)];
        const auto& nbr = other(i);
        for (label k = 0; k < s.nActive; ++k) {
            const std::size_t kk = static_cast<std::size_t>(k);
            const std::size_t r = static_cast<std::size_t>(regionOfOrigFace(origPolyFace(o, s.origFace[kk])));
            regionError[r] += -nbr[kk] - side[i][kk];
            regionMagSf[r] += s.magSf[kk];
        }
    }
    if (decomposed() && nRegions > 0) {
        parallel::sum(regionError.data(), static_cast<int>(nRegions));
        parallel::sum(regionMagSf.data(), static_cast<int>(nRegions));
    }
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        if (!isOwner(i)) continue;
        const auto& s = L.sides[i];
        const auto& o = L.origs[static_cast<std::size_t>(s.orig)];
        const std::vector<scalar> nbr = other(i);
        for (label k = 0; k < s.nActive; ++k) {
            const std::size_t kk = static_cast<std::size_t>(k);
            const std::size_t r = static_cast<std::size_t>(regionOfOrigFace(origPolyFace(o, s.origFace[kk])));
            side[i][kk] = -nbr[kk] - s.magSf[kk] / regionMagSf[r] * regionError[r];
        }
    }

    // Step 4: the volume conservation error of the sub-mesh's cells and the
    // flux potential that corrects it.
    std::vector<scalar> subV(static_cast<std::size_t>(sNC)), subV0(static_cast<std::size_t>(sNC));
    for (label c = 0; c < sNC; ++c) {
        subV[static_cast<std::size_t>(c)] = V[static_cast<std::size_t>(S.cellMap[static_cast<std::size_t>(c)])];
        subV0[static_cast<std::size_t>(c)] = V0[static_cast<std::size_t>(S.cellMap[static_cast<std::size_t>(c)])];
    }
    // The parts of each poly boundary face, in patch order: an original
    // face's own part, its stitched parts, its error faces.
    std::unordered_map<label, std::size_t> origOfPatch;
    for (std::size_t j = 0; j < L.origs.size(); ++j) origOfPatch[L.origs[j].patch] = j;
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> sideParts(L.origs.size());  // per orig: (side, k)
    std::vector<std::vector<std::vector<label>>> partsOfFace(L.origs.size());
    for (std::size_t j = 0; j < L.origs.size(); ++j) partsOfFace[j].resize(static_cast<std::size_t>(L.origs[j].size));
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        const auto& s = L.sides[i];
        for (label k = 0; k < s.nActive; ++k) {
            auto& list = partsOfFace[static_cast<std::size_t>(s.orig)]
                                    [static_cast<std::size_t>(s.origFace[static_cast<std::size_t>(k)])];
            list.push_back(static_cast<label>(sideParts[static_cast<std::size_t>(s.orig)].size()));
            sideParts[static_cast<std::size_t>(s.orig)].emplace_back(i, static_cast<std::size_t>(k));
        }
    }
    auto boundaryFlux = [&](label f) -> scalar {
        const label pi = bFacePatch[static_cast<std::size_t>(f - nIF)];
        const auto it = origOfPatch.find(pi);
        if (it == origOfPatch.end()) return m[static_cast<std::size_t>(fvFace(f))];
        const std::size_t j = it->second;
        const std::size_t k = static_cast<std::size_t>(f - pm.patches[static_cast<std::size_t>(pi)].start);
        scalar s = 0;
        s += orig[j][k];
        for (label q : partsOfFace[j][k]) {
            const auto [si, sk] = sideParts[j][static_cast<std::size_t>(q)];
            s += side[si][sk];
        }
        s += error[j][2 * k];
        s += error[j][2 * k + 1];
        return s;
    };
    std::vector<scalar> subPhi(static_cast<std::size_t>(sNF), scalar(0));
    for (label sf = 0; sf < sNF; ++sf) {
        const label f = S.faceMap[static_cast<std::size_t>(sf)];
        if (sf < sNIF) {
            subPhi[static_cast<std::size_t>(sf)] = m[static_cast<std::size_t>(f)];
        } else if (f < nIF) {
            // An exposed face: the flux with the face's sign (faceFlipMap).
            subPhi[static_cast<std::size_t>(sf)] =
                (S.flip[static_cast<std::size_t>(sf)] ? scalar(-1) : scalar(1)) * m[static_cast<std::size_t>(f)];
        } else {
            subPhi[static_cast<std::size_t>(sf)] = boundaryFlux(f);
        }
    }
    std::vector<scalar> phiDt(subPhi.size());
    for (std::size_t f = 0; f < subPhi.size(); ++f) phiDt[f] = subPhi[f] * dt;
    std::vector<scalar> vce = surfaceIntegrate(sm, phiDt, sg.cellVolumes);
    for (label c = 0; c < sNC; ++c) {
        const std::size_t cc = static_cast<std::size_t>(c);
        vce[cc] -= (subV[cc] - subV0[cc]) / subV[cc];
    }
    // fvm::laplacian(MeshPhi) + vce, zeroGradient (closed) boundaries; the
    // explicit non-orthogonal correction of the zero start is zero.
    SubMatrix A{sm.owner, sm.neighbour, {}, {}, {}, {}, {}, {}};
    A.diag.assign(static_cast<std::size_t>(sNC), scalar(0));
    A.upper.resize(static_cast<std::size_t>(sNIF));
    for (label f = 0; f < sNIF; ++f) {
        const std::size_t ff = static_cast<std::size_t>(f);
        const Vec3& Sf = sg.faceAreas[ff];
        const scalar magSf = mag(Sf);
        const Vec3 d = sg.cellCentres[static_cast<std::size_t>(sm.neighbour[ff])] -
                       sg.cellCentres[static_cast<std::size_t>(sm.owner[ff])];
        const scalar nonOrth = scalar(1) / std::max(dot(Sf / magSf, d), scalar(0.05) * mag(d));
        A.upper[ff] = nonOrth * magSf;
    }
    for (label f = 0; f < sNIF; ++f) {
        const std::size_t ff = static_cast<std::size_t>(f);
        A.diag[static_cast<std::size_t>(sm.owner[ff])] -= A.upper[ff];
        A.diag[static_cast<std::size_t>(sm.neighbour[ff])] -= A.upper[ff];
    }
    A.ownerStart.assign(static_cast<std::size_t>(sNC) + 1, 0);
    for (label f = 0; f < sNIF; ++f)
        ++A.ownerStart[static_cast<std::size_t>(sm.owner[static_cast<std::size_t>(f)]) + 1];
    for (std::size_t c = 1; c < A.ownerStart.size(); ++c) A.ownerStart[c] += A.ownerStart[c - 1];
    std::vector<scalar> source(static_cast<std::size_t>(sNC));
    for (label c = 0; c < sNC; ++c) {
        const std::size_t cc = static_cast<std::size_t>(c);
        source[cc] = -(sg.cellVolumes[cc] * vce[cc]);
    }
    for (label rc : refCells) {
        const std::size_t cc = static_cast<std::size_t>(rc);
        source[cc] += A.diag[cc] * scalar(0);
        A.diag[cc] += A.diag[cc];
    }
    // The processor faces (coupled): delta = (Cf - C) - (the neighbour's
    // Cf - C), internalCoeffs = boundaryCoeffs = -|Sf| deltaCoeffs, the
    // internal ones added to the diagonal in solve (after setReference).
    std::vector<scalar> procCoeff;  // per interface face: internalCoeffs
    if (decomposed()) {
        struct Centres {
            Vec3 cf, cc;
        };
        std::vector<std::vector<Centres>> send(subProc.size());
        for (std::size_t i = 0; i < subProc.size(); ++i) {
            const Patch& p = sm.patches[static_cast<std::size_t>(subProc[i])];
            for (label f = p.start; f < p.start + p.size; ++f)
                send[i].push_back(
                    Centres{sg.faceCentres[static_cast<std::size_t>(f)],
                            sg.cellCentres[static_cast<std::size_t>(sm.owner[static_cast<std::size_t>(f)])]});
        }
        const auto recv = swapProcessorFaces(sm, subProc, send, 7363);
        for (std::size_t i = 0; i < subProc.size(); ++i) {
            const Patch& p = sm.patches[static_cast<std::size_t>(subProc[i])];
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                const std::size_t ff = static_cast<std::size_t>(f);
                const label c = sm.owner[ff];
                const Vec3& Sf = sg.faceAreas[ff];
                const scalar magSf = mag(Sf);
                const Centres& n = recv[i][static_cast<std::size_t>(k)];
                const Vec3 delta = (sg.faceCentres[ff] - sg.cellCentres[static_cast<std::size_t>(c)]) - (n.cf - n.cc);
                const scalar dc = scalar(1) / std::max(dot(Sf / magSf, delta), scalar(0.05) * mag(delta));
                const scalar coeff = magSf * -dc;
                A.ifCell.push_back(c);
                A.ifBou.push_back(coeff);
                procCoeff.push_back(coeff);
            }
        }
        for (std::size_t k = 0; k < A.ifCell.size(); ++k) A.diag[static_cast<std::size_t>(A.ifCell[k])] += procCoeff[k];
        A.nbr = [&](const std::vector<scalar>& x) {
            std::vector<std::vector<scalar>> out(subProc.size());
            for (std::size_t i = 0; i < subProc.size(); ++i) {
                const Patch& p = sm.patches[static_cast<std::size_t>(subProc[i])];
                for (label f = p.start; f < p.start + p.size; ++f)
                    out[i].push_back(x[static_cast<std::size_t>(sm.owner[static_cast<std::size_t>(f)])]);
            }
            const auto in = swapProcessorFaces(sm, subProc, out, 7364);
            std::vector<scalar> flat;
            for (const auto& v : in) flat.insert(flat.end(), v.begin(), v.end());
            return flat;
        };
    }
    std::vector<scalar> psi(static_cast<std::size_t>(sNC), scalar(0));
    const linalg::SolverPerformance perf = smoothSolve(A, psi, source, C.controls);
    if (C.report) C.report(perf);
    std::vector<scalar> subDeltaPhi(static_cast<std::size_t>(sNF), scalar(0));
    for (label f = 0; f < sNIF; ++f) {
        const std::size_t ff = static_cast<std::size_t>(f);
        const scalar flux = A.upper[ff] * psi[static_cast<std::size_t>(sm.neighbour[ff])] -
                            A.upper[ff] * psi[static_cast<std::size_t>(sm.owner[ff])];
        subDeltaPhi[ff] = flux / dt;
    }
    if (!A.ifCell.empty() || A.nbr) {
        const std::vector<scalar> pN = A.neighbours(psi);
        std::size_t k = 0;
        for (const label pi : subProc) {
            const Patch& p = sm.patches[static_cast<std::size_t>(pi)];
            for (label f = p.start; f < p.start + p.size; ++f, ++k) {
                // internalCoeffs psi - boundaryCoeffs psi_neighbour
                const scalar flux = procCoeff[k] * psi[static_cast<std::size_t>(A.ifCell[k])] - A.ifBou[k] * pN[k];
                subDeltaPhi[static_cast<std::size_t>(f)] = flux / dt;
            }
        }
    }

    // Step 5: the remaining error swept back to the couples by layers.
    std::vector<PreInfo> facePci(static_cast<std::size_t>(sNF)), cellPci(static_cast<std::size_t>(sNC));
    label nLayers = 0;
    {
        std::vector<label> seeds;
        std::vector<PreInfo> infos;
        for (label sf = sNIF; sf < sNF; ++sf) {
            const label f = S.faceMap[static_cast<std::size_t>(sf)];
            if (f >= nIF && bOwnerOrig[static_cast<std::size_t>(f - nIF)]) {
                seeds.push_back(sf);
                infos.push_back(PreInfo{0, bNccMagSf[static_cast<std::size_t>(f - nIF)]});
            }
        }
        PreRules rules;
        FaceCellWave<PreInfo, PreRules> wave(S, facePci, cellPci, rules, subProc, 7365);
        wave.setFaceInfo(seeds, infos);
        nLayers = wave.iterate(static_cast<label>(gSum(static_cast<long long>(sNC))) + 1);
    }
    std::vector<scalar> dVdtError(static_cast<std::size_t>(sNC));
    {
        std::vector<scalar> sum(subPhi.size());
        for (std::size_t f = 0; f < sum.size(); ++f) sum[f] = subPhi[f] + subDeltaPhi[f];
        const std::vector<scalar> si = surfaceIntegrate(sm, sum, sg.cellVolumes);
        for (label c = 0; c < sNC; ++c) {
            const std::size_t cc = static_cast<std::size_t>(c);
            dVdtError[cc] = (subV[cc] - subV0[cc]) / dt - si[cc] * subV[cc];
        }
    }
    std::vector<CorrInfo> faceCi(static_cast<std::size_t>(sNF)), cellCi(static_cast<std::size_t>(sNC));
    CorrRules corr{sm, facePci, cellPci, dVdtError};
    for (label layer = nLayers - 1; layer >= 0; --layer) {
        const label faceLayer = (layer + 1) * 2;
        std::vector<label> seeds;
        std::vector<CorrInfo> infos;
        for (label sf = 0; sf < sNF; ++sf) {
            if (facePci[static_cast<std::size_t>(sf)].layer != faceLayer) continue;
            seeds.push_back(sf);
            infos.push_back(faceCi[static_cast<std::size_t>(sf)].valid() ? faceCi[static_cast<std::size_t>(sf)]
                                                                         : CorrInfo::face());
        }
        FaceCellWave<CorrInfo, CorrRules> wave(S, faceCi, cellCi, corr, subProc, 7366);
        wave.setFaceInfo(seeds, infos);
        wave.iterate(1);
    }
    for (label sf = 0; sf < sNF; ++sf)
        subDeltaPhi[static_cast<std::size_t>(sf)] += faceCi[static_cast<std::size_t>(sf)].deltaPhi();

    // Step 6: the corrections applied.
    for (label sf = 0; sf < sNIF; ++sf)
        m[static_cast<std::size_t>(S.faceMap[static_cast<std::size_t>(sf)])] =
            subPhi[static_cast<std::size_t>(sf)] + subDeltaPhi[static_cast<std::size_t>(sf)];
    std::vector<scalar> deltaB(static_cast<std::size_t>(nB), scalar(0));  // per poly boundary face
    for (std::size_t spi = 0; spi < sm.patches.size(); ++spi) {
        if (S.patchMap[spi] < 0) continue;
        const Patch& sp = sm.patches[spi];
        const bool coupled = sp.type == "processor";
        for (label sf = sp.start; sf < sp.start + sp.size; ++sf) {
            const label f = S.faceMap[static_cast<std::size_t>(sf)];
            const std::size_t ss = static_cast<std::size_t>(sf);
            deltaB[static_cast<std::size_t>(f - nIF)] =
                coupled ? subPhi[ss] + subDeltaPhi[ss] - m[static_cast<std::size_t>(fvFace(f))] : subDeltaPhi[ss];
        }
    }
    Lists sideDelta(L.sides.size());
    for (std::size_t i = 0; i < L.sides.size(); ++i) sideDelta[i].assign(side[i].size(), scalar(0));
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        if (!isOwner(i)) continue;
        const auto& s = L.sides[i];
        const auto& o = L.origs[static_cast<std::size_t>(s.orig)];
        for (label k = 0; k < s.nActive; ++k) {
            const std::size_t kk = static_cast<std::size_t>(k);
            const std::size_t b = static_cast<std::size_t>(origPolyFace(o, s.origFace[kk]) - nIF);
            sideDelta[i][kk] = s.magSf[kk] / bNccMagSf[b] * deltaB[b];
        }
    }
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        if (!isOwner(i)) continue;
        const auto& s = L.sides[i];
        const auto& o = L.origs[static_cast<std::size_t>(s.orig)];
        for (label k = 0; k < s.nActive; ++k)
            deltaB[static_cast<std::size_t>(origPolyFace(o, s.origFace[static_cast<std::size_t>(k)]) - nIF)] = 0;
    }
    for (std::size_t i = 0; i < L.sides.size(); ++i)
        for (std::size_t k = 0; k < side[i].size(); ++k) side[i][k] += sideDelta[i][k];
    for (label b = 0; b < nB; ++b) {
        const label f = nIF + b;
        const label pi = bFacePatch[static_cast<std::size_t>(b)];
        const auto it = origOfPatch.find(pi);
        if (it != origOfPatch.end()) {
            orig[it->second][static_cast<std::size_t>(f - pm.patches[static_cast<std::size_t>(pi)].start)] +=
                deltaB[static_cast<std::size_t>(b)];
        } else if (deltaB[static_cast<std::size_t>(b)] != 0) {
            m[static_cast<std::size_t>(fvFace(f))] += deltaB[static_cast<std::size_t>(b)];
        }
    }
    meshFlux.assign(m);
}

}  // namespace vela
