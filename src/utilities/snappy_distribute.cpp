// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// snappyHexMesh -parallel's final balancing: the decomposition of the
// current processor meshes (decompositionMethod::decompose with unit cell
// weights) and the redistribution of the cells over the ranks the way
// OpenFOAM's fvMeshDistribute numbers them. Every rank holds only its own
// part: it sends the cells others get and builds its new mesh from what
// it keeps and receives.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "snappy_parallel.hpp"
#include "topo_change.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::utilities::snappy_par {

namespace {

constexpr const char* kTool = "snappyHexMesh";

// ------------------------------------------------------------ decomposition

// hierarchGeomDecomp::findLower.
label findLower(const std::vector<double>& list, double val, label first, label last) {
    label low = first, high = last;
    if (high <= low) return low;
    while (high - low > 1) {
        const label mid = (low + high) / 2;
        if (list[static_cast<std::size_t>(mid)] < val)
            low = mid;
        else
            high = mid;
    }
    return list[static_cast<std::size_t>(high - 1)] < val ? high : low;
}

// hierarchGeomDecomp::findBinary (weighted, parallel): with unit weights the
// cumulative sizes are the indices themselves; the bin's size is summed over
// the ranks.
bool findBinaryPar(label sizeTol, const std::vector<double>& sizes, const std::vector<double>& values, label minIndex,
                   double minValue, double maxValue, double wantedSize, label& mid, double& midValue) {
    label low = minIndex;
    double lowValue = minValue, highValue = maxValue;
    label high = static_cast<label>(values.size());
    double prev = 1e300;  // VGREAT
    while (true) {
        const double weightedSize =
            sumD(sizes[static_cast<std::size_t>(mid)] - sizes[static_cast<std::size_t>(minIndex)]);
        if (wantedSize < weightedSize - static_cast<double>(sizeTol)) {
            high = mid;
            highValue = midValue;
        } else if (wantedSize > weightedSize + static_cast<double>(sizeTol)) {
            low = mid;
            lowValue = midValue;
        } else {
            break;
        }
        midValue = 0.5 * (lowValue + highValue);
        mid = findLower(values, midValue, low, high);
        if (!any(!(std::abs(midValue - prev) < 1e-15))) return false;  // (returnReduceAnd)
        prev = midValue;
    }
    return true;
}

// hierarchGeomDecomp::sortComponent (weighted overload), every rank on its
// own points with global reductions.
label sortComponentPar(label sizeTol, const std::vector<double>& weights, const std::vector<std::array<double, 3>>& pts,
                       const std::array<label, 3>& n, const std::string& order, const std::vector<label>& current,
                       int componentIndex, label mult, std::vector<label>& finalDecomp) {
    const int a = order[static_cast<std::size_t>(componentIndex)] - 'x';
    label nWarnings = 0;
    std::vector<label> idx(current.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&](label i, label j) {
        return pts[static_cast<std::size_t>(current[static_cast<std::size_t>(i)])][a] <
               pts[static_cast<std::size_t>(current[static_cast<std::size_t>(j)])][a];
    });
    std::vector<double> sorted(current.size());
    for (std::size_t i = 0; i < idx.size(); ++i)
        sorted[i] = pts[static_cast<std::size_t>(current[static_cast<std::size_t>(idx[i])])][a];
    const label nLocal = static_cast<label>(current.size());
    const label globalCurrentSize = static_cast<label>(sum(nLocal));
    // calculateSortedWeightedSizes: cumulative weights in sorted order,
    // normalised by the global sum and scaled to the global size.
    std::vector<double> sizes(current.size() + 1, 0.0);
    for (std::size_t i = 0; i < idx.size(); ++i)
        sizes[i + 1] = sizes[i] + weights[static_cast<std::size_t>(current[static_cast<std::size_t>(idx[i])])];
    {
        const double ratio = static_cast<double>(globalCurrentSize) / sumD(sizes.back());
        for (double& x : sizes) x *= ratio;
    }
    const double great = 1e15;  // GREAT
    const double minCoord = minD(nLocal ? sorted.front() : great);
    const double maxCoord = maxD(nLocal ? sorted.back() : -great);
    label leftIndex = 0;
    double leftCoord = minCoord;
    const label nBins = n[static_cast<std::size_t>(a)];
    for (label bin = 0; bin < nBins; ++bin) {
        label localSize = -1;
        double rightCoord = -great;
        if (bin == nBins - 1) {
            localSize = nLocal - leftIndex;
            rightCoord = maxCoord;
        } else {
            label rightIndex = nLocal;
            rightCoord = maxCoord;
            const bool ok = findBinaryPar(sizeTol, sizes, sorted, leftIndex, leftCoord, maxCoord,
                                          static_cast<double>(globalCurrentSize / nBins), rightIndex, rightCoord);
            localSize = rightIndex - leftIndex;
            if (!ok) ++nWarnings;
        }
        std::vector<label> slice(static_cast<std::size_t>(localSize));
        for (label i = 0; i < localSize; ++i) {
            const label pointi = current[static_cast<std::size_t>(idx[static_cast<std::size_t>(leftIndex + i)])];
            finalDecomp[static_cast<std::size_t>(pointi)] += bin * mult;
            slice[static_cast<std::size_t>(i)] = pointi;
        }
        if (componentIndex < 2)
            nWarnings +=
                sortComponentPar(sizeTol, weights, pts, n, order, slice, componentIndex + 1, mult * nBins, finalDecomp);
        leftIndex += localSize;
        leftCoord = rightCoord;
    }
    return nWarnings;
}

// ------------------------------------------------------------ mesh pieces

// The part of a rank's mesh one destination gets, as fvMeshSubset (other
// destinations) or removeCells (the rank's own part) leaves it, with
// fvMeshDistribute's coupling data and the carried data.
struct Piece {
    bool set = false;
    label nCells = 0, nInt = 0;
    std::vector<double> pts;              // 3 per point
    std::vector<label> fOff{0}, fv;       // faces
    std::vector<label> own, nei;          // nei: internal faces
    std::vector<label> patchSize;         // the non-processor patches
    std::vector<label> sF, sP, sPa, sNN;  // per boundary face: sourceFace/Proc/Patch/NewNbrProc
    std::vector<label> pm;                // per point: sourcePointMaster
    std::vector<label> cellD, pointD, faceD;
    std::vector<label> flip;  // per face: seen from the other side than in the original mesh
    label nPoints() const { return static_cast<label>(pts.size() / 3); }
    label nFaces() const { return static_cast<label>(own.size()); }
    label faceSize(label f) const { return fOff[static_cast<std::size_t>(f) + 1] - fOff[static_cast<std::size_t>(f)]; }
    const label* face(label f) const { return fv.data() + fOff[static_cast<std::size_t>(f)]; }
};

void pack(const Piece& p, int kc, int kp, int kf, std::vector<label>& I, std::vector<double>& D) {
    I = {p.nCells,
         p.nInt,
         p.nPoints(),
         p.nFaces(),
         static_cast<label>(p.patchSize.size()),
         kc,
         kp,
         kf,
         static_cast<label>(p.fv.size())};
    auto put = [&](const std::vector<label>& v) { I.insert(I.end(), v.begin(), v.end()); };
    put(p.patchSize);
    put(p.fOff);
    put(p.fv);
    put(p.own);
    put(p.nei);
    put(p.sF);
    put(p.sP);
    put(p.sPa);
    put(p.sNN);
    put(p.pm);
    put(p.cellD);
    put(p.pointD);
    put(p.faceD);
    put(p.flip);
    D = p.pts;
}

Piece unpack(const std::vector<label>& I, const std::vector<double>& D) {
    Piece p;
    p.set = true;
    std::size_t at = 0;
    auto get = [&](std::size_t n) {
        if (at + n > I.size()) throw std::runtime_error("snappyHexMesh -parallel: a received mesh is incomplete");
        std::vector<label> v(I.begin() + static_cast<std::ptrdiff_t>(at),
                             I.begin() + static_cast<std::ptrdiff_t>(at + n));
        at += n;
        return v;
    };
    const std::vector<label> h = get(9);
    p.nCells = h[0];
    p.nInt = h[1];
    const auto nP = static_cast<std::size_t>(h[2]), nF = static_cast<std::size_t>(h[3]),
               nPa = static_cast<std::size_t>(h[4]);
    const auto kc = static_cast<std::size_t>(h[5]), kp = static_cast<std::size_t>(h[6]),
               kf = static_cast<std::size_t>(h[7]), nV = static_cast<std::size_t>(h[8]);
    const std::size_t nB = nF - static_cast<std::size_t>(p.nInt);
    p.patchSize = get(nPa);
    p.fOff = get(nF + 1);
    p.fv = get(nV);
    p.own = get(nF);
    p.nei = get(static_cast<std::size_t>(p.nInt));
    p.sF = get(nB);
    p.sP = get(nB);
    p.sPa = get(nB);
    p.sNN = get(nB);
    p.pm = get(nP);
    p.cellD = get(kc * static_cast<std::size_t>(p.nCells));
    p.pointD = get(kp * nP);
    p.faceD = get(kf * nF);
    p.flip = get(nF);
    p.pts = D;
    if (at != I.size() || D.size() != 3 * nP)
        throw std::runtime_error("snappyHexMesh -parallel: a received mesh is malformed");
    return p;
}

// face::reverseFace: the same first point, the others reversed.
void appendFace(std::vector<label>& out, const label* v, label n, bool reverse, const std::vector<label>& map) {
    if (!reverse) {
        for (label k = 0; k < n; ++k) out.push_back(map[static_cast<std::size_t>(v[k])]);
        return;
    }
    out.push_back(map[static_cast<std::size_t>(v[0])]);
    for (label k = n - 1; k >= 1; --k) out.push_back(map[static_cast<std::size_t>(v[k])]);
}

}  // namespace

// ---------------------------------------------------------------- decompose

std::vector<int> decomposeCells(const std::vector<Vec3>& centres, const std::vector<double>& weights, label& warnings,
                                const PolyMesh* mesh, const std::vector<label>* agglom) {
    namespace fs = std::filesystem;
    const State& s = state();
    io::ParseOptions popts;
    popts.caseDir = fs::path(s.decomposeDict).parent_path().parent_path().string();
    const io::Dictionary dict = io::readDictionary(s.decomposeDict, popts);
    if (dict.get<label>("numberOfSubdomains") != s.nProcs)
        io::refuse(kTool, "-parallel: a decomposeParDict whose numberOfSubdomains is not the number of processors");
    for (const char* k :
         {"constraints", "preservePatches", "preserveFaceZones", "preserveBaffles", "singleProcessorFaceSets"})
        if (dict.found(k) && !(s.refinementHistoryConstraint && std::string(k) == "constraints"))
            io::refuse(kTool, std::string("-parallel: decomposition constraints (") + k + ")");
    const std::size_t n = centres.size();
    if (weights.size() != n) throw std::runtime_error("internal: cell weights");
    std::vector<int> out(n, 0);
    warnings = 0;
    if (s.method == "ptscotch") {
        static bool told = false;
        if (!told)
            io::notices().approximated(dict, "method",
                                       "ptscotch: snappyHexMesh -parallel balances with Scotch run on the whole cell "
                                       "graph on the master processor (OpenFOAM's scotch in parallel); OpenFOAM's "
                                       "PT-Scotch splits the cells differently, so the processor meshes differ "
                                       "(each is valid and balanced)");
        told = true;
    }
    if (s.method == "scotch" || s.method == "ptscotch") {
        // metisLikeDecomp::decomposeGeneral in parallel: the whole graph
        // (globalMeshData::calcCellCells, global numbering) and the weights
        // gathered on the master, scotchDecomp::decomposeSerial there, the
        // parts sent back.
        if (!mesh) throw std::runtime_error("internal: scotch needs the mesh");
        const PolyMesh& m = *mesh;
        auto ag = [&](label c) { return agglom ? (*agglom)[static_cast<std::size_t>(c)] : c; };
        const std::vector<long long> counts = parallel::allGather(static_cast<long long>(n));
        long long offset = 0;
        for (int r = 0; r < s.rank; ++r) offset += counts[static_cast<std::size_t>(r)];
        const label nInt = m.nInternalFaces(), nF = m.nFaces();
        std::vector<long long> gNbr(static_cast<std::size_t>(nF - nInt));
        for (label f = nInt; f < nF; ++f) {
            const label a = ag(m.owner[static_cast<std::size_t>(f)]);
            gNbr[static_cast<std::size_t>(f - nInt)] = a >= 0 ? a + offset : a;
        }
        swapBoundaryFaceList(m, gNbr);
        std::vector<std::vector<long long>> nbr(n);
        for (label f = 0; f < nInt; ++f) {
            const label o = ag(m.owner[static_cast<std::size_t>(f)]), q = ag(m.neighbour[static_cast<std::size_t>(f)]);
            if (o < 0 || q < 0) continue;
            nbr[static_cast<std::size_t>(o)].push_back(q + offset);
            nbr[static_cast<std::size_t>(q)].push_back(o + offset);
        }
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            const Patch& pt = m.patches[p];
            if (pt.type == "cyclic" || pt.type == "cyclicSlip" || pt.type == "cyclicAMI" ||
                pt.type == "processorCyclic")
                io::refuse(kTool, "-parallel scotch balancing with " + pt.type + " patches");
            if (patchNeighbour(m, p) < 0) continue;
            for (label f = pt.start; f < pt.start + pt.size; ++f) {
                const label o = ag(m.owner[static_cast<std::size_t>(f)]);
                const long long q = gNbr[static_cast<std::size_t>(f - nInt)];
                if (o < 0 || q < 0) continue;
                if (q != o + offset) nbr[static_cast<std::size_t>(o)].push_back(q);
            }
        }
        std::vector<long long> head;  // per coarse cell: its count, then its neighbours
        for (std::size_t c = 0; c < n; ++c) {
            // (self links and repeats dropped, the first kept: a short list)
            const std::size_t at = head.size();
            head.push_back(0);
            const long long self = static_cast<long long>(c) + offset;
            for (long long q : nbr[c])
                if (q != self &&
                    std::find(head.begin() + static_cast<std::ptrdiff_t>(at + 1), head.end(), q) == head.end())
                    head.push_back(q);
            head[at] = static_cast<long long>(head.size() - at - 1);
            nbr[c].clear();
            nbr[c].shrink_to_fit();
        }
        // (to the master only: its graph and weights, then each its part)
        const std::vector<long long> hs = parallel::allGather(static_cast<long long>(head.size()));
        if (s.rank == 0) {
            std::vector<std::vector<long long>> rh(static_cast<std::size_t>(s.nProcs));
            std::vector<std::vector<double>> rw(static_cast<std::size_t>(s.nProcs));
            {
                parallel::Exchange ex;
                for (int r = 1; r < s.nProcs; ++r) {
                    rh[static_cast<std::size_t>(r)].resize(static_cast<std::size_t>(hs[static_cast<std::size_t>(r)]));
                    rw[static_cast<std::size_t>(r)].resize(
                        static_cast<std::size_t>(counts[static_cast<std::size_t>(r)]));
                    ex.receive(r, 9402, rh[static_cast<std::size_t>(r)].data(),
                               rh[static_cast<std::size_t>(r)].size() * sizeof(long long));
                    ex.receive(r, 9403, rw[static_cast<std::size_t>(r)].data(),
                               rw[static_cast<std::size_t>(r)].size() * sizeof(double));
                }
                ex.waitAll();
            }
            rh[0] = std::move(head);
            rw[0] = weights;
            std::vector<long long> xadj(1, 0), adj;
            std::vector<double> allW;
            for (int r = 0; r < s.nProcs; ++r) {
                const std::vector<long long>& h = rh[static_cast<std::size_t>(r)];
                for (std::size_t at = 0; at < h.size();) {
                    const std::size_t k = static_cast<std::size_t>(h[at]);
                    adj.insert(adj.end(), h.begin() + static_cast<std::ptrdiff_t>(at + 1),
                               h.begin() + static_cast<std::ptrdiff_t>(at + 1 + k));
                    xadj.push_back(static_cast<long long>(adj.size()));
                    at += 1 + k;
                }
                rh[static_cast<std::size_t>(r)] = {};
                allW.insert(allW.end(), rw[static_cast<std::size_t>(r)].begin(), rw[static_cast<std::size_t>(r)].end());
                rw[static_cast<std::size_t>(r)] = {};
            }
            const std::vector<label> part = scotchGraphMap(dict, s.nProcs, std::move(xadj), std::move(adj), allW);
            std::size_t at = 0;
            std::vector<std::vector<label>> parts(static_cast<std::size_t>(s.nProcs));
            for (int r = 0; r < s.nProcs; ++r) {
                const auto k = static_cast<std::size_t>(counts[static_cast<std::size_t>(r)]);
                parts[static_cast<std::size_t>(r)].assign(part.begin() + static_cast<std::ptrdiff_t>(at),
                                                          part.begin() + static_cast<std::ptrdiff_t>(at + k));
                at += k;
            }
            {
                parallel::Exchange ex;
                for (int r = 1; r < s.nProcs; ++r)
                    ex.send(r, 9404, parts[static_cast<std::size_t>(r)].data(),
                            parts[static_cast<std::size_t>(r)].size() * sizeof(label));
                ex.waitAll();
            }
            for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<int>(parts[0][i]);
        } else {
            std::vector<label> part(n);
            parallel::Exchange ex;
            ex.send(0, 9402, head.data(), head.size() * sizeof(long long));
            ex.send(0, 9403, weights.data(), weights.size() * sizeof(double));
            ex.receive(0, 9404, part.data(), part.size() * sizeof(label));
            ex.waitAll();
            for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<int>(part[i]);
        }
        return out;
    }
    const GeomSetup g = geomSetup(dict, s.method, centres, s.nProcs);
    if (s.method == "hierarchical") {
        const label allSize = static_cast<label>(sum(static_cast<long long>(n)));
        const label sizeTol = std::max<label>(1, static_cast<label>(1e-3 * allSize / s.nProcs));
        std::vector<label> slice(n), decomp(n, 0);
        std::iota(slice.begin(), slice.end(), 0);
        warnings = sortComponentPar(sizeTol, weights, g.points, g.n, g.order, slice, 0, 1, decomp);
        for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<int>(decomp[i]);
        return out;
    }
    // simpleGeomDecomp: the points (in rank order) split on the master.
    const std::vector<long long> c = parallel::allGather(static_cast<long long>(n));
    const int me = s.rank;
    std::vector<double> mine(4 * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (int k = 0; k < 3; ++k)
            mine[4 * i + static_cast<std::size_t>(k)] = g.points[i][static_cast<std::size_t>(k)];
        mine[4 * i + 3] = weights[i];
    }
    if (me == 0) {
        std::vector<std::vector<double>> recv(static_cast<std::size_t>(s.nProcs));
        {
            parallel::Exchange ex;
            for (int r = 1; r < s.nProcs; ++r) {
                recv[static_cast<std::size_t>(r)].resize(4 * static_cast<std::size_t>(c[static_cast<std::size_t>(r)]));
                ex.receive(r, 9400, recv[static_cast<std::size_t>(r)].data(),
                           recv[static_cast<std::size_t>(r)].size() * sizeof(double));
            }
            ex.waitAll();
        }
        recv[0] = mine;
        std::vector<std::array<double, 3>> all;
        std::vector<double> allW;
        for (const auto& v : recv)
            for (std::size_t i = 0; i + 3 < v.size(); i += 4) {
                all.push_back({v[i], v[i + 1], v[i + 2]});
                allW.push_back(v[i + 3]);
            }
        const std::vector<label> d = simpleWeightedSplit(all, allW, g.n);
        std::size_t at = 0;
        std::vector<std::vector<label>> parts(static_cast<std::size_t>(s.nProcs));
        for (int r = 0; r < s.nProcs; ++r) {
            const auto m = static_cast<std::size_t>(c[static_cast<std::size_t>(r)]);
            parts[static_cast<std::size_t>(r)].assign(d.begin() + static_cast<std::ptrdiff_t>(at),
                                                      d.begin() + static_cast<std::ptrdiff_t>(at + m));
            at += m;
        }
        {
            parallel::Exchange ex;
            for (int r = 1; r < s.nProcs; ++r)
                ex.send(r, 9401, parts[static_cast<std::size_t>(r)].data(),
                        parts[static_cast<std::size_t>(r)].size() * sizeof(label));
            ex.waitAll();
        }
        for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<int>(parts[0][i]);
    } else {
        std::vector<label> part(n);
        parallel::Exchange ex;
        ex.send(0, 9400, mine.data(), mine.size() * sizeof(double));
        ex.receive(0, 9401, part.data(), part.size() * sizeof(label));
        ex.waitAll();
        for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<int>(part[i]);
    }
    return out;
}

// --------------------------------------------------------------- distribute

void distribute(PolyMesh& m, std::vector<io::PatchInfo>& info, const std::vector<int>& dist, CarriedData& data,
                std::vector<char>& flipped) {
    State& st = state();
    const int me = st.rank, N = st.nProcs;
    const label nInt = m.nInternalFaces(), nF = m.nFaces(), nB = nF - nInt;
    const auto ui = [](label i) { return static_cast<std::size_t>(i); };
    if (static_cast<label>(dist.size()) != m.nCells) throw std::runtime_error("internal: distribution size");
    for (const auto* v : data.cell)
        if (static_cast<label>(v->size()) != m.nCells) throw std::runtime_error("internal: carried cell data");
    for (const auto* v : data.point)
        if (v->size() != m.points.size()) throw std::runtime_error("internal: carried point data");
    for (const auto* v : data.face)
        if (static_cast<label>(v->size()) != nF) throw std::runtime_error("internal: carried face data");
    const int kc = static_cast<int>(data.cell.size()), kp = static_cast<int>(data.point.size()),
              kf = static_cast<int>(data.face.size());

    // The non-processor patches come first.
    std::size_t P = 0;
    while (P < m.patches.size() && patchNeighbour(m, P) < 0) ++P;
    for (std::size_t q = P; q < m.patches.size(); ++q)
        if (patchNeighbour(m, q) < 0) io::refuse(kTool, "-parallel: patches after the processor patches");
    for (std::size_t q = 0; q < P; ++q) {
        const std::string& t = m.patches[q].type;
        if (t != "patch" && t != "wall" && t != "empty" && t != "symmetry" && t != "symmetryPlane" && t != "wedge" &&
            t != "overset")
            io::refuse(kTool, "-parallel: balancing a mesh with " + t + " patches (" + m.patches[q].name + ")");
    }
    // fvMeshDistribute::findNonEmptyPatch: the last patch that is neither
    // empty nor coupled takes the exposed faces.
    label q0 = -1;
    for (label q = static_cast<label>(P) - 1; q >= 0 && q0 < 0; --q)
        if (m.patches[ui(q)].type != "empty") q0 = q;
    if (q0 < 0) io::refuse(kTool, "-parallel: balancing without a patch for the processor faces");

    // ---- getCouplingData
    std::vector<label> nbrFaces(ui(nB), -1), nbrNewNbrProc(ui(nB), -1);
    for (std::size_t q = P; q < m.patches.size(); ++q) {
        const Patch& pt = m.patches[q];
        for (label i = 0; i < pt.size; ++i) {
            const label f = pt.start + i;
            nbrFaces[ui(f - nInt)] = f;
            nbrNewNbrProc[ui(f - nInt)] = dist[ui(m.owner[ui(f)])];
        }
    }
    swapBoundaryFaceList(m, nbrFaces);
    swapBoundaryFaceList(m, nbrNewNbrProc);
    std::vector<label> sF(ui(nB), -1), sP(ui(nB), -1), sPa(ui(nB), -1), sNN(ui(nB), -1);
    for (std::size_t q = 0; q < m.patches.size(); ++q) {
        const Patch& pt = m.patches[q];
        const int nb = patchNeighbour(m, q);
        for (label i = 0; i < pt.size; ++i) {
            const label b = pt.start + i - nInt;
            if (nb >= 0) {
                if (me < nb) {
                    sF[ui(b)] = pt.start + i;
                    sP[ui(b)] = me;
                } else {
                    sF[ui(b)] = nbrFaces[ui(b)];
                    sP[ui(b)] = nb;
                }
                sPa[ui(b)] = -1;
                sNN[ui(b)] = nbrNewNbrProc[ui(b)];
            } else {
                sPa[ui(b)] = static_cast<label>(q);
            }
        }
    }
    // Collocated points across the processor patches: one label per set
    // (only which points share a label matters).
    std::vector<label> pmLocal(m.points.size(), -1);
    {
        const std::vector<long long> nPts = parallel::allGather(static_cast<long long>(m.points.size()));
        long long off = 0;
        for (int r = 0; r < me; ++r) off += nPts[static_cast<std::size_t>(r)];
        std::vector<char> onProc(m.points.size(), 0);
        std::vector<label> v(m.points.size(), -1);
        for (std::size_t q = P; q < m.patches.size(); ++q) {
            const Patch& pt = m.patches[q];
            for (label f = pt.start; f < pt.start + pt.size; ++f)
                for (label k = 0; k < m.faceSize(f); ++k) {
                    const label p = m.face(f)[k];
                    onProc[ui(p)] = 1;
                    v[ui(p)] = static_cast<label>(-(off + p) - 1);
                }
        }
        syncPointMax(m, v);
        for (std::size_t p = 0; p < v.size(); ++p)
            if (onProc[p]) pmLocal[p] = -v[p] - 1;
    }

    // ---- deleteProcPatches: the processor faces join patch q0, after its
    // own faces. dB: boundary faces in that order (faces of m); dStart/dSize
    // per non-processor patch.
    std::vector<label> dB;
    std::vector<label> dStart(P), dSize(P);
    for (std::size_t q = 0; q < P; ++q) {
        dStart[q] = static_cast<label>(dB.size());
        const Patch& pt = m.patches[q];
        for (label i = 0; i < pt.size; ++i) dB.push_back(pt.start + i);
        if (static_cast<label>(q) == q0)
            for (std::size_t r = P; r < m.patches.size(); ++r)
                for (label i = 0; i < m.patches[r].size; ++i) dB.push_back(m.patches[r].start + i);
        dSize[q] = static_cast<label>(dB.size()) - dStart[q];
    }

    // ---- the pieces
    std::vector<label> nSend(ui(N), 0);
    for (int d : dist) {
        if (d < 0 || d >= N) throw std::runtime_error("internal: distribution out of range");
        ++nSend[ui(d)];
    }
    auto makePiece = [&](int d) {
        Piece pc;
        pc.set = true;
        const bool self = d == me;
        std::vector<label> newCell(ui(m.nCells), -1);
        std::vector<label> cellMap;
        for (label c = 0; c < m.nCells; ++c)
            if (dist[ui(c)] == d) {
                newCell[ui(c)] = static_cast<label>(cellMap.size());
                cellMap.push_back(c);
            }
        pc.nCells = static_cast<label>(cellMap.size());
        struct F {
            label f;     // face of m
            label dIdx;  // index in dB (boundary faces), -1 exposed/internal
            bool rev;
        };
        std::vector<F> faces, exposed;
        for (label f = 0; f < nInt; ++f) {
            const bool a = dist[ui(m.owner[ui(f)])] == d, b = dist[ui(m.neighbour[ui(f)])] == d;
            if (a && b)
                faces.push_back({f, -1, false});
            else if (a || b)
                exposed.push_back({f, -1, !a});
        }
        pc.nInt = static_cast<label>(faces.size());
        pc.patchSize.assign(P, 0);
        for (std::size_t q = 0; q < P; ++q) {
            const std::size_t before = faces.size();
            if (self && static_cast<label>(q) == q0) faces.insert(faces.end(), exposed.begin(), exposed.end());
            for (label j = dStart[q]; j < dStart[q] + dSize[q]; ++j) {
                const label f = dB[ui(j)];
                if (dist[ui(m.owner[ui(f)])] == d) faces.push_back({f, j, false});
            }
            if (!self && static_cast<label>(q) == q0) faces.insert(faces.end(), exposed.begin(), exposed.end());
            pc.patchSize[q] = static_cast<label>(faces.size() - before);
        }
        // Points: those of the faces kept, in their order.
        std::vector<label> newPoint(m.points.size(), -1), pointMap;
        for (const F& x : faces)
            for (label k = 0; k < m.faceSize(x.f); ++k) newPoint[ui(m.face(x.f)[k])] = 0;
        for (std::size_t p = 0; p < newPoint.size(); ++p)
            if (newPoint[p] == 0) {
                newPoint[p] = static_cast<label>(pointMap.size());
                pointMap.push_back(static_cast<label>(p));
            }
        for (label p : pointMap) {
            const Vec3& x = m.points[ui(p)];
            pc.pts.insert(pc.pts.end(), {x.x, x.y, x.z});
            pc.pm.push_back(pmLocal[ui(p)]);
        }
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const F& x = faces[i];
            appendFace(pc.fv, m.face(x.f), m.faceSize(x.f), x.rev, newPoint);
            pc.fOff.push_back(static_cast<label>(pc.fv.size()));
            if (static_cast<label>(i) < pc.nInt) {
                pc.own.push_back(newCell[ui(m.owner[ui(x.f)])]);
                pc.nei.push_back(newCell[ui(m.neighbour[ui(x.f)])]);
            } else if (x.f < nInt) {
                const label kept = x.rev ? m.neighbour[ui(x.f)] : m.owner[ui(x.f)];
                const label other = x.rev ? m.owner[ui(x.f)] : m.neighbour[ui(x.f)];
                pc.own.push_back(newCell[ui(kept)]);
                pc.sF.push_back(x.f);
                pc.sP.push_back(me);
                pc.sPa.push_back(-1);
                pc.sNN.push_back(dist[ui(other)]);
            } else {
                const label b = x.f - nInt;
                pc.own.push_back(newCell[ui(m.owner[ui(x.f)])]);
                pc.sF.push_back(sF[ui(b)]);
                pc.sP.push_back(sP[ui(b)]);
                pc.sPa.push_back(sPa[ui(b)]);
                pc.sNN.push_back(sNN[ui(b)]);
            }
            pc.flip.push_back(x.rev ? 1 : 0);
        }
        for (const auto* v : data.cell)
            for (label c : cellMap) pc.cellD.push_back((*v)[ui(c)]);
        for (const auto* v : data.point)
            for (label p : pointMap) pc.pointD.push_back((*v)[ui(p)]);
        for (const auto* v : data.face)
            for (const F& x : faces) pc.faceD.push_back((*v)[ui(x.f)]);
        return pc;
    };

    std::vector<Piece> pieces(ui(N));
    {
        // Sizes first, then the pieces.
        std::vector<std::vector<label>> sendI(ui(N));
        std::vector<std::vector<double>> sendD(ui(N));
        std::vector<long long> sendSz(2 * ui(N), 0), recvSz(2 * ui(N), 0);
        for (int d = 0; d < N; ++d) {
            if (d == me || nSend[ui(d)] == 0) continue;
            pack(makePiece(d), kc, kp, kf, sendI[ui(d)], sendD[ui(d)]);
            sendSz[2 * ui(d)] = static_cast<long long>(sendI[ui(d)].size());
            sendSz[2 * ui(d) + 1] = static_cast<long long>(sendD[ui(d)].size());
        }
        {
            parallel::Exchange ex;
            for (int r = 0; r < N; ++r) {
                if (r == me) continue;
                ex.receive(r, 9410, &recvSz[2 * ui(r)], 2 * sizeof(long long));
                ex.send(r, 9410, &sendSz[2 * ui(r)], 2 * sizeof(long long));
            }
            ex.waitAll();
        }
        std::vector<std::vector<label>> recvI(ui(N));
        std::vector<std::vector<double>> recvD(ui(N));
        {
            parallel::Exchange ex;
            for (int r = 0; r < N; ++r) {
                if (r == me) continue;
                if (recvSz[2 * ui(r)] > 0) {
                    recvI[ui(r)].resize(static_cast<std::size_t>(recvSz[2 * ui(r)]));
                    recvD[ui(r)].resize(static_cast<std::size_t>(recvSz[2 * ui(r) + 1]));
                    ex.receive(r, 9411, recvI[ui(r)].data(), recvI[ui(r)].size() * sizeof(label));
                    ex.receive(r, 9412, recvD[ui(r)].data(), recvD[ui(r)].size() * sizeof(double));
                }
                if (sendSz[2 * ui(r)] > 0) {
                    ex.send(r, 9411, sendI[ui(r)].data(), sendI[ui(r)].size() * sizeof(label));
                    ex.send(r, 9412, sendD[ui(r)].data(), sendD[ui(r)].size() * sizeof(double));
                }
            }
            ex.waitAll();
        }
        sendI.clear();
        sendD.clear();
        pieces[ui(me)] = makePiece(me);
        for (int r = 0; r < N; ++r)
            if (r != me && !recvI[ui(r)].empty()) {
                pieces[ui(r)] = unpack(recvI[ui(r)], recvD[ui(r)]);
                recvI[ui(r)].clear();
                recvI[ui(r)].shrink_to_fit();
                recvD[ui(r)].clear();
                recvD[ui(r)].shrink_to_fit();
            }
    }
    // The old mesh is no longer needed.
    const std::vector<Patch> oldPatches(m.patches.begin(), m.patches.begin() + static_cast<std::ptrdiff_t>(P));
    m = PolyMesh{};

    // ---- findCouples (processor order)
    std::vector<std::vector<label>> lbf(ui(N)), rfp(ui(N)), rbf(ui(N));
    {
        std::map<std::pair<label, label>, std::pair<label, label>> seen;
        for (int s = 0; s < N; ++s) {
            const Piece& pc = pieces[ui(s)];
            if (!pc.set) continue;
            for (std::size_t b = 0; b < pc.sF.size(); ++b) {
                if (pc.sP[b] == -1 || pc.sPa[b] != -1) continue;
                const std::pair<label, label> key(pc.sP[b], pc.sF[b]);
                auto it = seen.find(key);
                if (it == seen.end()) {
                    seen.emplace(key, std::make_pair(static_cast<label>(s), static_cast<label>(b)));
                } else {
                    const label ms = it->second.first, mb = it->second.second;
                    lbf[ui(s)].push_back(static_cast<label>(b));
                    rfp[ui(s)].push_back(ms);
                    rbf[ui(s)].push_back(mb);
                    lbf[ui(ms)].push_back(mb);
                    rfp[ui(ms)].push_back(s);
                    rbf[ui(ms)].push_back(static_cast<label>(b));
                }
            }
        }
    }

    // ---- fvMeshAdder::add: own part first (swapped with the first).
    std::vector<int> ord(ui(N));
    std::iota(ord.begin(), ord.end(), 0);
    std::swap(ord[0], ord[ui(me)]);
    std::vector<int> posOf(ui(N));
    for (int i = 0; i < N; ++i) posOf[ui(ord[ui(i)])] = i;
    // polyMeshAdder::compactPoints: the lowest global point of each set of
    // points joined through matched faces (face points walked in opposite
    // directions from point 0).
    std::vector<std::vector<label>> pAddr(ui(N));
    std::vector<label> offsets(ui(N) + 1, 0);
    for (int i = 0; i < N; ++i) {
        const Piece& pc = pieces[ui(ord[ui(i)])];
        const label np = pc.set ? pc.nPoints() : 0;
        pAddr[ui(i)].resize(ui(np));
        std::iota(pAddr[ui(i)].begin(), pAddr[ui(i)].end(), offsets[ui(i)]);
        offsets[ui(i) + 1] = offsets[ui(i)] + np;
    }
    for (;;) {
        label nChanged = 0;
        for (int i = 0; i < N; ++i) {
            const int s = ord[ui(i)];
            const Piece& pc = pieces[ui(s)];
            if (!pc.set) continue;
            for (std::size_t k = 0; k < lbf[ui(s)].size(); ++k) {
                const label f = pc.nInt + lbf[ui(s)][k];
                const int ns = static_cast<int>(rfp[ui(s)][k]);
                const Piece& npc = pieces[ui(ns)];
                const label nf = npc.nInt + rbf[ui(s)][k];
                std::vector<label>& na = pAddr[ui(posOf[ui(ns)])];
                std::vector<label>& pa = pAddr[ui(i)];
                const label n = pc.faceSize(f), nn = npc.faceSize(nf);
                label nbrFp = 0;
                for (label fp = 0; fp < n; ++fp) {
                    label& a = pa[ui(pc.face(f)[fp])];
                    label& b = na[ui(npc.face(nf)[nbrFp])];
                    if (a < b) {
                        b = a;
                        ++nChanged;
                    } else if (b < a) {
                        a = b;
                        ++nChanged;
                    }
                    nbrFp = nbrFp == 0 ? nn - 1 : nbrFp - 1;
                }
            }
        }
        if (nChanged == 0) break;
    }
    std::vector<label> globalToCompact(ui(offsets[ui(N)]), -1);
    PolyMesh base;
    std::vector<std::pair<int, label>> pointOrigin;  // (position, point)
    for (int i = 0; i < N; ++i) {
        const Piece& pc = pieces[ui(ord[ui(i)])];
        if (!pc.set) continue;
        for (label p = 0; p < pc.nPoints(); ++p)
            if (pAddr[ui(i)][ui(p)] == offsets[ui(i)] + p) {
                globalToCompact[ui(offsets[ui(i)] + p)] = static_cast<label>(base.points.size());
                base.points.push_back({static_cast<scalar>(pc.pts[3 * ui(p)]),
                                       static_cast<scalar>(pc.pts[3 * ui(p) + 1]),
                                       static_cast<scalar>(pc.pts[3 * ui(p) + 2])});
                pointOrigin.emplace_back(i, p);
            }
    }
    for (auto& v : pAddr)
        for (label& x : v) x = globalToCompact[ui(x)];
    globalToCompact.clear();
    globalToCompact.shrink_to_fit();
    std::vector<label> cellStart(ui(N) + 1, 0);
    for (int i = 0; i < N; ++i) {
        const Piece& pc = pieces[ui(ord[ui(i)])];
        cellStart[ui(i) + 1] = cellStart[ui(i)] + (pc.set ? pc.nCells : 0);
    }
    base.nCells = cellStart[ui(N)];
    base.patches = oldPatches;
    // The faces in polyMeshAdder::add's order.
    struct Origin {
        int pos;
        label f;
        bool rev;
    };
    std::vector<TopoFace> tf;
    std::vector<Origin> origin;
    std::vector<std::vector<label>> fpa(ui(N));  // per position: piece face -> tf index
    for (int i = 0; i < N; ++i) {
        const Piece& pc = pieces[ui(ord[ui(i)])];
        if (pc.set) fpa[ui(i)].assign(ui(pc.nFaces()), -1);
    }
    for (int i = 0; i < N; ++i) {
        const int s = ord[ui(i)];
        const Piece& pc = pieces[ui(s)];
        if (!pc.set) continue;
        const std::vector<label>& pa = pAddr[ui(i)];
        auto faceVerts = [&](const Piece& p, const std::vector<label>& a, label f, bool rev) {
            std::vector<label> v;
            appendFace(v, p.face(f), p.faceSize(f), rev, a);
            return v;
        };
        for (label f = 0; f < pc.nInt; ++f) {
            TopoFace t;
            t.own = cellStart[ui(i)] + pc.own[ui(f)];
            t.nei = cellStart[ui(i)] + pc.nei[ui(f)];
            bool rev = false;
            if (t.nei < t.own) {
                std::swap(t.own, t.nei);
                rev = true;
            }
            t.v = faceVerts(pc, pa, f, rev);
            t.master = static_cast<label>(origin.size());
            fpa[ui(i)][ui(f)] = static_cast<label>(tf.size());
            origin.push_back({i, f, rev});
            tf.push_back(std::move(t));
        }
        for (std::size_t k = 0; k < lbf[ui(s)].size(); ++k) {
            const label f = pc.nInt + lbf[ui(s)][k];
            const int nsPos = posOf[ui(rfp[ui(s)][k])];
            const Piece& npc = pieces[ui(rfp[ui(s)][k])];
            const label nf = npc.nInt + rbf[ui(s)][k];
            const label newOwn = cellStart[ui(i)] + pc.own[ui(f)];
            const label newNei = cellStart[ui(nsPos)] + npc.own[ui(nf)];
            if (newOwn < newNei) {
                TopoFace t;
                t.own = newOwn;
                t.nei = newNei;
                t.v = faceVerts(pc, pa, f, false);
                t.master = static_cast<label>(origin.size());
                fpa[ui(i)][ui(f)] = static_cast<label>(tf.size());
                fpa[ui(nsPos)][ui(nf)] = static_cast<label>(tf.size());
                origin.push_back({i, f, false});
                tf.push_back(std::move(t));
            }
        }
        label start = pc.nInt;
        for (std::size_t q = 0; q < P; ++q) {
            for (label j = 0; j < pc.patchSize[q]; ++j) {
                const label f = start + j;
                if (fpa[ui(i)][ui(f)] != -1) continue;
                TopoFace t;
                t.own = cellStart[ui(i)] + pc.own[ui(f)];
                t.patch = static_cast<label>(q);
                t.v = faceVerts(pc, pa, f, false);
                t.master = static_cast<label>(origin.size());
                fpa[ui(i)][ui(f)] = static_cast<label>(tf.size());
                origin.push_back({i, f, false});
                tf.push_back(std::move(t));
            }
            start += pc.patchSize[q];
        }
    }
    TopoResult r =
        changeMesh(base, tf, std::vector<char>(ui(base.nCells), 0), std::vector<char>(base.points.size(), 0));
    tf.clear();
    tf.shrink_to_fit();
    PolyMesh nm = std::move(r.mesh);
    const label nIntN = nm.nInternalFaces(), nFN = nm.nFaces(), nBN = nFN - nIntN;
    // Coupling data of the new boundary faces and points (processor order).
    std::vector<label> bNN(ui(nBN), -1), bPa(ui(nBN), -1);
    std::vector<label> pm(nm.points.size(), -1);
    for (int s = 0; s < N; ++s) {
        const Piece& pc = pieces[ui(s)];
        if (!pc.set) continue;
        const int i = posOf[ui(s)];
        for (label p = 0; p < pc.nPoints(); ++p) pm[ui(pAddr[ui(i)][ui(p)])] = pc.pm[ui(p)];

        for (std::size_t b = 0; b < pc.sF.size(); ++b) {
            const label nf = r.reverseFaceMap[ui(fpa[ui(i)][ui(pc.nInt + static_cast<label>(b))])];
            if (nf >= nIntN) {
                bNN[ui(nf - nIntN)] = pc.sNN[b];
                bPa[ui(nf - nIntN)] = pc.sPa[b];
            }
        }
    }
    // Carried data on the new mesh.
    std::vector<std::vector<label>> cD(ui(kc)), pD(ui(kp)), fD(ui(kf));
    for (int k = 0; k < kc; ++k) {
        cD[ui(k)].resize(ui(nm.nCells));
        for (int i = 0; i < N; ++i) {
            const Piece& pc = pieces[ui(ord[ui(i)])];
            if (!pc.set) continue;
            for (label c = 0; c < pc.nCells; ++c)
                cD[ui(k)][ui(cellStart[ui(i)] + c)] = pc.cellD[ui(k) * ui(pc.nCells) + ui(c)];
        }
    }
    for (int k = 0; k < kp; ++k) {
        pD[ui(k)].resize(nm.points.size());
        for (int s = 0; s < N; ++s) {
            const Piece& pc = pieces[ui(s)];
            if (!pc.set) continue;
            const int i = posOf[ui(s)];
            for (label p = 0; p < pc.nPoints(); ++p)
                pD[ui(k)][ui(pAddr[ui(i)][ui(p)])] = pc.pointD[ui(k) * ui(pc.nPoints()) + ui(p)];
        }
    }
    std::vector<char> flip(ui(nFN), 0);
    for (int k = 0; k < kf; ++k) fD[ui(k)].resize(ui(nFN));
    for (label f = 0; f < nFN; ++f) {
        const Origin& o = origin[ui(r.faceMap[ui(f)])];
        const Piece& pc = pieces[ui(ord[ui(o.pos)])];
        flip[ui(f)] = static_cast<char>((pc.flip[ui(o.f)] != 0) != o.rev);
        for (int k = 0; k < kf; ++k) fD[ui(k)][ui(f)] = pc.faceD[ui(k) * ui(pc.nFaces()) + ui(o.f)];
    }
    pieces.clear();
    pieces.shrink_to_fit();

    // ---- mergeSharedPoints: points of one collocated set not joined by a
    // matched face; the first of each set stays.
    {
        std::map<label, label> masterOf;
        std::vector<label> toMaster(nm.points.size());
        std::iota(toMaster.begin(), toMaster.end(), 0);
        long long nMatch = 0;
        for (std::size_t p = 0; p < pm.size(); ++p) {
            if (pm[p] == -1) continue;
            auto it = masterOf.find(pm[p]);
            if (it == masterOf.end()) {
                masterOf.emplace(pm[p], static_cast<label>(p));
            } else {
                toMaster[p] = it->second;
                ++nMatch;
            }
        }
        // (while refining: two points at one position that no processor
        // face joined, each the midpoint between the same two points in a
        // face: the copies of a hanging point where the source processors
        // met only along an edge. OpenFOAM keeps them apart; the refinement
        // here needs them as one, so they are merged.)
        long long nLoose = 0;
        if (st.mergeLooseCollocated) {
            std::map<std::array<double, 3>, std::vector<label>> at;
            for (std::size_t p = 0; p < nm.points.size(); ++p)
                if (toMaster[p] == static_cast<label>(p))
                    at[{nm.points[p].x, nm.points[p].y, nm.points[p].z}].push_back(static_cast<label>(p));
            std::vector<char> cand(nm.points.size(), 0);
            bool anyCand = false;
            for (const auto& [k, g] : at)
                if (g.size() > 1)
                    for (label p : g) cand[ui(p)] = 1, anyCand = true;
            if (anyCand) {
                // per candidate: its (previous, next) point pairs in its faces
                std::map<label, std::set<std::pair<label, label>>> ends;
                for (label f = 0; f < nm.nFaces(); ++f) {
                    const label* fv = nm.face(f);
                    const label ns = nm.faceSize(f);
                    for (label i = 0; i < ns; ++i) {
                        const label v = toMaster[ui(fv[i])];
                        if (!cand[ui(v)]) continue;
                        label a = toMaster[ui(fv[(i + ns - 1) % ns])], b = toMaster[ui(fv[(i + 1) % ns])];
                        if (a > b) std::swap(a, b);
                        ends[v].insert({a, b});
                    }
                }
                for (const auto& [k, g] : at) {
                    if (g.size() < 2) continue;
                    for (std::size_t j = 1; j < g.size(); ++j)
                        for (std::size_t i = 0; i < j; ++i) {
                            if (toMaster[ui(g[i])] != g[i]) continue;
                            const auto& ei = ends[g[i]];
                            bool common = false;
                            for (const auto& e : ends[g[j]]) common = common || ei.count(e);
                            if (common) {
                                toMaster[ui(g[j])] = g[i];
                                ++nLoose;
                                break;
                            }
                        }
                }
            }
            nMatch += nLoose;
            if (sum(nLoose) > 0) {
                static bool told = false;
                if (!told)
                    // (by file: the Dictionary form only notes keys it holds)
                    io::notices().approximated(
                        st.decomposeDict, "snappyHexMesh -parallel",
                        "balancing merged the copies of hanging points where processors met only along an edge "
                        "(OpenFOAM keeps such copies apart); the mesh may differ from OpenFOAM's there");
                told = true;
            }
        }
        if (sum(nMatch) > 0 && nMatch > 0) {
            std::vector<label> newIdx(nm.points.size(), -1);
            std::vector<Vec3> pts;
            for (std::size_t p = 0; p < nm.points.size(); ++p)
                if (toMaster[p] == static_cast<label>(p)) {
                    newIdx[p] = static_cast<label>(pts.size());
                    pts.push_back(nm.points[p]);
                }
            for (label& v : nm.faceVertices) v = newIdx[ui(toMaster[ui(v)])];
            for (auto& d : pD) {
                std::vector<label> nd;
                for (std::size_t p = 0; p < d.size(); ++p)
                    if (newIdx[p] >= 0) nd.push_back(d[p]);
                d = std::move(nd);
            }
            nm.points = std::move(pts);
        }
    }

    // ---- addProcPatches (by neighbour rank) and repatch.
    std::vector<int> nbrs;
    for (label v : bNN)
        if (v != -1 && v != me) nbrs.push_back(static_cast<int>(v));
    std::sort(nbrs.begin(), nbrs.end());
    nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
    std::vector<label> newPatch(ui(nBN));
    {
        label q = 0;
        for (const Patch& pt : nm.patches) {
            for (label i = 0; i < pt.size; ++i) newPatch[ui(pt.start + i - nIntN)] = q;
            ++q;
        }
    }
    for (label b = 0; b < nBN; ++b) {
        const label v = bNN[ui(b)];
        if (v != -1 && v != me)
            newPatch[ui(b)] =
                static_cast<label>(P) +
                static_cast<label>(std::lower_bound(nbrs.begin(), nbrs.end(), static_cast<int>(v)) - nbrs.begin());
    }
    (void)bPa;
    std::vector<Patch> patches(nm.patches.begin(), nm.patches.end());
    std::vector<io::PatchInfo> newInfo(info.begin(), info.begin() + static_cast<std::ptrdiff_t>(P));
    st.neighbour.clear();
    for (int nb : nbrs) {
        Patch pt;
        pt.name = "procBoundary" + std::to_string(me) + "to" + std::to_string(nb);
        pt.type = "processor";
        patches.push_back(pt);
        io::PatchInfo pi;
        pi.name = pt.name;
        pi.type = pt.type;
        pi.groups = {"processor"};
        pi.dict = io::parseDictionary(
            "type processor; inGroups 1(processor); nFaces 0; startFace 0; "
            "matchTolerance 0.0001; transform unknown; myProcNo " +
                std::to_string(me) + "; neighbProcNo " + std::to_string(nb) + ";",
            pt.name);
        newInfo.push_back(std::move(pi));
        st.neighbour[pt.name] = nb;
    }
    {
        std::vector<label> order;  // new face -> face of nm
        order.reserve(ui(nFN));
        for (label f = 0; f < nIntN; ++f) order.push_back(f);
        label start = nIntN;
        for (std::size_t q = 0; q < patches.size(); ++q) {
            patches[q].start = start;
            label n = 0;
            for (label b = 0; b < nBN; ++b)
                if (newPatch[ui(b)] == static_cast<label>(q)) {
                    order.push_back(nIntN + b);
                    ++n;
                }
            patches[q].size = n;
            start += n;
        }
        PolyMesh out;
        out.nCells = nm.nCells;
        out.points = std::move(nm.points);
        out.patches = patches;
        out.neighbour = nm.neighbour;
        out.faceOffsets.assign(1, 0);
        std::vector<char> fl(ui(nFN));
        std::vector<std::vector<label>> nfD(ui(kf));
        for (label k = 0; k < nFN; ++k) {
            const label f = order[ui(k)];
            for (label j = 0; j < nm.faceSize(f); ++j) out.faceVertices.push_back(nm.face(f)[j]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(nm.owner[ui(f)]);
            fl[ui(k)] = flip[ui(f)];
            for (int i = 0; i < kf; ++i) nfD[ui(i)].push_back(fD[ui(i)][ui(f)]);
        }
        m = std::move(out);
        flip = std::move(fl);
        fD = std::move(nfD);
    }
    // processorPolyPatch::order (polyTopoChange with parallel sync).
    const std::vector<label> oldOfNew = orderProcessorFaces(m);
    {
        std::vector<char> fl(flip.size());
        std::vector<std::vector<label>> nfD(ui(kf), std::vector<label>(flip.size()));
        for (std::size_t f = 0; f < oldOfNew.size(); ++f) {
            fl[f] = flip[ui(oldOfNew[f])];
            for (int i = 0; i < kf; ++i) nfD[ui(i)][f] = fD[ui(i)][ui(oldOfNew[f])];
        }
        flip = std::move(fl);
        fD = std::move(nfD);
    }
    info = std::move(newInfo);
    for (int k = 0; k < kc; ++k) *data.cell[ui(k)] = std::move(cD[ui(k)]);
    for (int k = 0; k < kp; ++k) *data.point[ui(k)] = std::move(pD[ui(k)]);
    for (int k = 0; k < kf; ++k) *data.face[ui(k)] = std::move(fD[ui(k)]);
    flipped = std::move(flip);
}

}  // namespace vela::utilities::snappy_par
