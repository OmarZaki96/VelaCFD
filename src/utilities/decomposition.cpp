// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Processor meshes, laid out as OpenFOAM v1912's decomposePar writes them
// (checked face by face against its output):
//  - cells keep their relative order; points are the points the
//    processor's faces use, sorted by original index;
//  - faces: the internal faces of the processor in original order, then
//    every original patch (also those left with no faces) in original
//    order, then the processor patches procBoundary<me>to<nbr> by
//    neighbour, then processorCyclic patches procBoundary<me>to<nbr>through
//    <cyclic> (cyclic faces whose other side is on another processor);
//    faces within a patch by original index;
//  - a processor face seen from the neighbour cell's side is the original
//    face reversed (first vertex kept), and its faceProcAddressing entry is
//    negative.
//
// Cell distribution: simple and hierarchical sort cell centres rotated by
// `delta` and split the sorted list into n groups (simple: the first
// N mod n groups get one cell more; hierarchical: every group N/n cells and
// the last the rest). This reproduces v1912's split of structured 2D and 3D
// meshes (ties broken by the delta terms) and of general meshes, with
// geomDecomp's rotation tensor evaluated term for term.
#include "decomposition.hpp"

#include <algorithm>
#include <cstdlib>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../mesh/ncc/stitcher.hpp"
#include "field_files.hpp"
#include "snappy_parallel.hpp"
#include "tri_surface_io.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/utilities/topo_sources.hpp"

#ifdef VELA_HAVE_SCOTCH
#include <cstdint>
#include <cstdio>
extern "C" {
#include <scotch.h>
}
#include <unordered_set>
#endif

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

const io::Dictionary* methodCoeffs(const io::Dictionary& dict, const std::string& method) {
    // OpenFOAM 14 (dictionary::typeOrEmptyDict): a sub-dictionary named
    // after the method, else <method>Coeffs.
    if (io::foundationDialect())
        if (const io::Dictionary* d = dict.findDict(method)) return d;
    if (const io::Dictionary* d = dict.findDict(method + "Coeffs")) return d;
    // (OpenFOAM 13/14 read <method>Coeffs or nothing: a plain `coeffs` is
    // ignored there.)
    if (io::foundationDialect() && !std::getenv("VELA_DECOMPOSE_FOUNDATION_COEFFS")) return nullptr;
    if (const io::Dictionary* d = dict.findDict("coeffs")) return d;
    // OpenFOAM v1912/v2412 decompositionMethod::findCoeffsDict: without
    // either, the coefficients are read from decomposeParDict itself.
    return io::foundationDialect() ? nullptr : &dict;
}

std::array<label, 3> readN(const io::Dictionary& c, int nProcs, const std::string& method) {
    const auto n = c.get<std::vector<label>>("n");
    if (n.size() != 3) throw std::runtime_error(c.path() + "/n: expected (nx ny nz)");
    if (static_cast<long long>(n[0]) * n[1] * n[2] != nProcs) {
        throw std::runtime_error(c.path() + "/n: " + method + " (" + std::to_string(n[0]) + " " + std::to_string(n[1]) +
                                 " " + std::to_string(n[2]) + ") does not make numberOfSubdomains " +
                                 std::to_string(nProcs));
    }
    return {n[0], n[1], n[2]};
}

// Centres as the geometric methods sort them: OpenFOAM perturbs the sort
// keys by a small multiple of `delta` of the other two coordinates so that
// cells in one grid plane get a definite order. The coefficients below were
// fitted to v1912's splits of sheared and graded boxes:
//   x' = x - d y + d z,  y' = y + d x - 2d z,  z' = z + d x + d y.
std::vector<std::array<double, 3>> rotated(const std::vector<Vec3>& centres, double delta) {
    // geomDecomp's rotDelta tensor, term for term.
    const double d = 1 - 0.5 * delta * delta, d2 = d * d, a = delta, a2 = a * a;
    const double r[9] = {d2,
                         -a * d,
                         a,  //
                         a * d - a2 * d,
                         a * a2 + d2,
                         -2 * a * d,
                         a * d2 + a2,
                         a * d - a2 * d,
                         d2 - a2};
    std::vector<std::array<double, 3>> p(centres.size());
    // OpenFOAM v2412 geomDecomp applies it as a coordinate system,
    // csys.localPosition = R^T & c (since v2106; v1912 to v2012 and
    // OpenFOAM 13: R & c).
    const bool transposed = io::esiSince(2106);
    for (std::size_t i = 0; i < p.size(); ++i) {
        const Vec3& c = centres[i];
        if (transposed)
            p[i] = {r[0] * c.x + r[3] * c.y + r[6] * c.z, r[1] * c.x + r[4] * c.y + r[7] * c.z,
                    r[2] * c.x + r[5] * c.y + r[8] * c.z};
        else
            p[i] = {r[0] * c.x + r[1] * c.y + r[2] * c.z, r[3] * c.x + r[4] * c.y + r[5] * c.z,
                    r[6] * c.x + r[7] * c.y + r[8] * c.z};
    }
    return p;
}

#ifdef VELA_HAVE_SCOTCH
// Scotch graph partitioning of the cell graph (cells joined by internal
// faces), every cell weight 1. The random seed is fixed so a case always
// gets the same split. OpenFOAM v1912 builds its graph and strategy its own
// way, so the split is balanced and valid but not OpenFOAM's.
// OpenFOAM v2412 scotchDecomp (serial decomposePar) with the same Scotch
// library: graph = per cell its internal-face neighbours, then its cyclic
// neighbours, in face order, repeats and self links dropped; every vertex
// weight 1; random state reset; complete-graph target (or weighted with
// processorWeights); SCOTCH_graphMap.
// globalMeshData::calcCellCells (serial) of the cells agglomerated by
// `agglom` (nCoarse coarse cells; the identity if empty): per coarse cell
// the coarse neighbours across internal faces, then across cyclic faces, in
// face order, duplicates and the cell itself dropped.
std::vector<std::vector<SCOTCH_Num>> coarseCellCells(const PolyMesh& mesh, const std::vector<label>& agglom,
                                                     label nCoarse) {
    auto ag = [&](label c) { return agglom.empty() ? c : agglom[static_cast<std::size_t>(c)]; };
    std::vector<std::vector<SCOTCH_Num>> nbr(static_cast<std::size_t>(nCoarse));
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        const label o = ag(mesh.owner[f]), n = ag(mesh.neighbour[f]);
        nbr[o].push_back(n);
        nbr[n].push_back(o);
    }
    for (const Patch& pp : mesh.patches) {
        if (pp.type != "cyclic" && pp.type != "cyclicSlip") continue;
        const Patch* q = nullptr;
        for (const Patch& o : mesh.patches)
            if (o.name == pp.coupling.neighbourPatch) q = &o;
        if (!q || q->size != pp.size) throw std::runtime_error("scotch: cyclic patch " + pp.name + " has no partner");
        for (label i = 0; i < pp.size; ++i) {
            const label o = ag(mesh.owner[pp.start + i]), n = ag(mesh.owner[q->start + i]);
            if (o != n) nbr[o].push_back(n);
        }
    }
    for (label c = 0; c < nCoarse; ++c) {
        std::vector<SCOTCH_Num>& l = nbr[static_cast<std::size_t>(c)];
        std::unordered_set<SCOTCH_Num> seen{c};
        std::vector<SCOTCH_Num> kept;
        for (SCOTCH_Num n : l)
            if (seen.insert(n).second) kept.push_back(n);
        l = std::move(kept);
    }
    return nbr;
}

// v2412 scotchDecomp::decomposeSerial: `agglom`/`weights` (empty: every
// cell, weight 1) give the graph's vertices and their weights.
std::vector<label> scotchMap2412(const io::Dictionary& dict, int nProcs, const std::vector<SCOTCH_Num>& xadj,
                                 const std::vector<SCOTCH_Num>& adj, const std::vector<double>& weights);
std::vector<label> scotchCells2412(const io::Dictionary& dict, const PolyMesh& mesh, int nProcs,
                                   const std::vector<label>& agglom = {}, const std::vector<double>& weights = {}) {
    const label nCells = agglom.empty() ? mesh.nCells : static_cast<label>(weights.size());
    const std::vector<std::vector<SCOTCH_Num>> nbr = coarseCellCells(mesh, agglom, nCells);
    std::vector<SCOTCH_Num> xadj(1, 0), adj;
    for (label c = 0; c < nCells; ++c) {
        for (SCOTCH_Num n : nbr[static_cast<std::size_t>(c)]) adj.push_back(n);
        xadj.push_back(static_cast<SCOTCH_Num>(adj.size()));
    }
    return scotchMap2412(dict, nProcs, xadj, adj, weights);
}
// The map of a graph (CSR xadj/adj, vertex weights or none).
std::vector<label> scotchMap2412(const io::Dictionary& dict, int nProcs, const std::vector<SCOTCH_Num>& xadj,
                                 const std::vector<SCOTCH_Num>& adj, const std::vector<double>& weights) {
    const label nCells = static_cast<label>(xadj.size()) - 1;
    const io::Dictionary* coeffs = methodCoeffs(dict, "scotch");
    std::string strategy;
    if (coeffs) coeffs->readIfPresent("strategy", strategy);
    std::vector<SCOTCH_Num> procWeights;
    if (coeffs && coeffs->found("processorWeights")) {
        for (double w : coeffs->get<std::vector<double>>("processorWeights"))
            procWeights.push_back(static_cast<SCOTCH_Num>(w));
        if (static_cast<int>(procWeights.size()) != nProcs)
            throw std::runtime_error(coeffs->path() + "/processorWeights: " + std::to_string(procWeights.size()) +
                                     " weights for " + std::to_string(nProcs) + " domains");
    }
    // domains + domainWeights: a tree-leaf target, a missing top level of
    // nProcs/product domains (link weight 1) added in front.
    std::vector<SCOTCH_Num> domains, domainWeights;
    if (procWeights.empty() && coeffs && coeffs->found("domains") && coeffs->found("domainWeights")) {
        std::vector<double> dw = coeffs->get<std::vector<double>>("domainWeights");
        for (double d : coeffs->get<std::vector<double>>("domains")) domains.push_back(static_cast<SCOTCH_Num>(d));
        if (dw.size() != domains.size())
            throw std::runtime_error(coeffs->path() + ": domains and domainWeights differ in size");
        SCOTCH_Num total = 1;
        for (SCOTCH_Num d : domains) total *= d;
        if (total < nProcs) {
            if (nProcs % total)
                throw std::runtime_error(coeffs->path() + "/domains: " + std::to_string(nProcs) +
                                         " domains is not a multiple of their product " + std::to_string(total));
            domains.insert(domains.begin(), nProcs / total);
            dw.insert(dw.begin(), 1.0);
        }
        const double minW = *std::min_element(dw.begin(), dw.end());
        for (double w : dw) domainWeights.push_back(static_cast<SCOTCH_Num>((w / minW - 1) + 1));
    }
    if (coeffs && coeffs->getOrDefault<bool>("writeGraph", false))
        io::refuse("decomposePar", "scotchCoeffs writeGraph");
    // Vertex weights: ((w/min - 1) + 1) truncated (no rescaling needed
    // below the integer range), else 1 each.
    std::vector<SCOTCH_Num> velo(static_cast<std::size_t>(nCells), 1);
    if (!weights.empty()) {
        const double minW = *std::min_element(weights.begin(), weights.end());
        double sum = 0;
        for (double w : weights) sum += w / minW;
        if (minW <= 0 || sum > 0.9 * static_cast<double>(std::numeric_limits<SCOTCH_Num>::max()))
            io::refuse("decomposePar", "scotch with non-positive or overflowing cell weights");
        for (std::size_t i = 0; i < weights.size(); ++i) velo[i] = static_cast<SCOTCH_Num>((weights[i] / minW - 1) + 1);
    }
    SCOTCH_randomReset();
    SCOTCH_Strat strat;
    SCOTCH_stratInit(&strat);
    if (!strategy.empty() && SCOTCH_stratGraphMap(&strat, strategy.c_str()) != 0) {
        SCOTCH_stratExit(&strat);
        throw std::runtime_error(dict.path() + "/scotchCoeffs/strategy: Scotch rejected \"" + strategy + "\"");
    }
    SCOTCH_Graph graph;
    SCOTCH_graphInit(&graph);
    const SCOTCH_Num dummy[2] = {0, 0};
    int rc = SCOTCH_graphBuild(&graph, 0, nCells, nCells ? xadj.data() : dummy, nullptr, velo.data(), nullptr,
                               static_cast<SCOTCH_Num>(adj.size()), adj.empty() ? dummy : adj.data(), nullptr);
    if (rc == 0) rc = SCOTCH_graphCheck(&graph);
    SCOTCH_Arch arch;
    SCOTCH_archInit(&arch);
    if (rc == 0)
        rc = !procWeights.empty() ? SCOTCH_archCmpltw(&arch, nProcs, procWeights.data())
             : !domains.empty()   ? SCOTCH_archTleaf(&arch, static_cast<SCOTCH_Num>(domains.size()), domains.data(),
                                                     domainWeights.data())
                                  : SCOTCH_archCmplt(&arch, nProcs);
    // One Scotch thread: v2412 run on several threads gives a different
    // split each run; on one (SCOTCH_PTHREAD_NUMBER=1) it is repeatable and
    // this one.
    SCOTCH_Context context;
    SCOTCH_Graph bound;
    SCOTCH_contextInit(&context);
    SCOTCH_graphInit(&bound);
    if (rc == 0) rc = SCOTCH_contextThreadSpawn(&context, 1, nullptr);
    if (rc == 0) rc = SCOTCH_contextBindGraph(&context, &graph, &bound);
    std::vector<SCOTCH_Num> part(static_cast<std::size_t>(std::max<label>(nCells, 1)), 0);
    if (rc == 0) rc = SCOTCH_graphMap(&bound, &arch, &strat, part.data());
    SCOTCH_graphExit(&bound);
    SCOTCH_contextExit(&context);
    SCOTCH_graphExit(&graph);
    SCOTCH_stratExit(&strat);
    SCOTCH_archExit(&arch);
    if (rc != 0) throw std::runtime_error("scotch: SCOTCH_graphMap failed");
    part.resize(static_cast<std::size_t>(nCells));
    return std::vector<label>(part.begin(), part.end());
}

std::vector<label> scotchCells(const io::Dictionary& dict, const PolyMesh& mesh, int nProcs) {
    const label nCells = mesh.nCells;
    std::vector<SCOTCH_Num> xadj(static_cast<std::size_t>(nCells) + 1, 0), adj;
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        ++xadj[mesh.owner[f] + 1];
        ++xadj[mesh.neighbour[f] + 1];
    }
    for (label c = 0; c < nCells; ++c) xadj[c + 1] += xadj[c];
    adj.resize(static_cast<std::size_t>(xadj[nCells]));
    std::vector<SCOTCH_Num> fill(xadj.begin(), xadj.end() - 1);
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        adj[fill[mesh.owner[f]]++] = mesh.neighbour[f];
        adj[fill[mesh.neighbour[f]]++] = mesh.owner[f];
    }
    std::string strategy;
    if (const io::Dictionary* c = methodCoeffs(dict, "scotch")) c->readIfPresent("strategy", strategy);
    io::notices().approximated(dict, "method",
                               "scotch: VelaCFD's Scotch split is balanced and valid but not the cells "
                               "OpenFOAM's scotch would choose; results differ from an OpenFOAM-decomposed run "
                               "only by solver round-off");
    SCOTCH_Graph graph;
    SCOTCH_Strat strat;
    if (SCOTCH_graphInit(&graph) != 0) throw std::runtime_error("scotch: SCOTCH_graphInit failed");
    if (SCOTCH_graphBuild(&graph, 0, nCells, xadj.data(), nullptr, nullptr, nullptr, xadj[nCells], adj.data(),
                          nullptr) != 0) {
        SCOTCH_graphExit(&graph);
        throw std::runtime_error("scotch: SCOTCH_graphBuild failed");
    }
    SCOTCH_stratInit(&strat);
    if (!strategy.empty() && SCOTCH_stratGraphMap(&strat, strategy.c_str()) != 0) {
        SCOTCH_stratExit(&strat);
        SCOTCH_graphExit(&graph);
        throw std::runtime_error(dict.path() + "/scotchCoeffs/strategy: Scotch rejected \"" + strategy + "\"");
    }
    // A deterministic context with a fixed seed: the same case always gets
    // the same split, whatever the thread scheduling.
    SCOTCH_Context context;
    SCOTCH_Graph bound;
    SCOTCH_contextInit(&context);
    SCOTCH_contextOptionSetNum(&context, SCOTCH_OPTIONNUMDETERMINISTIC, 1);
    SCOTCH_contextOptionSetNum(&context, SCOTCH_OPTIONNUMRANDOMFIXEDSEED, 1);
    SCOTCH_contextRandomSeed(&context, 1);
    SCOTCH_graphInit(&bound);
    std::vector<SCOTCH_Num> part(static_cast<std::size_t>(nCells), 0);
    int rc = SCOTCH_contextBindGraph(&context, &graph, &bound);
    if (rc == 0) rc = SCOTCH_graphPart(&bound, nProcs, &strat, part.data());
    SCOTCH_graphExit(&bound);
    SCOTCH_contextExit(&context);
    SCOTCH_stratExit(&strat);
    SCOTCH_graphExit(&graph);
    if (rc != 0) throw std::runtime_error("scotch: SCOTCH_graphPart failed");
    return std::vector<label>(part.begin(), part.end());
}
#endif

// hierarchGeomDecomp::findLower: the index in [first, last] that splits
// list at val.
label findLowerIn(const std::vector<double>& list, double val, label first, label last) {
    label low = first, high = last;
    if (high <= low) return low;
    while (high - low > 1) {
        const label mid = (low + high) / 2;
        if (list[mid] < val)
            low = mid;
        else
            high = mid;
    }
    return list[high - 1] < val ? high : low;
}

// hierarchGeomDecomp::findBinary (parallel path): bisects the pivot value
// until the bin from minIndex holds wantedSize points within sizeTol.
bool findBinary(label sizeTol, const std::vector<double>& values, label minIndex, double minValue, double maxValue,
                double wantedSize, label& mid, double& midValue) {
    double lowValue = minValue, highValue = maxValue;
    label low = minIndex, high = static_cast<label>(values.size());
    double prev = 1e300;
    while (true) {
        const label size = mid - minIndex;
        if (wantedSize < static_cast<double>(size - sizeTol)) {
            high = mid;
            highValue = midValue;
        } else if (wantedSize > static_cast<double>(size + sizeTol)) {
            low = mid;
            lowValue = midValue;
        } else {
            break;
        }
        midValue = 0.5 * (lowValue + highValue);
        mid = findLowerIn(values, midValue, low, high);
        if (std::abs(midValue - prev) < 1e-15) return false;
        prev = midValue;
    }
    return true;
}

// hierarchGeomDecomp::findBinary with weights: the bin from minIndex holds
// wantedSize of the cumulative (normalised) weights within sizeTol.
bool findBinaryWeighted(label sizeTol, const std::vector<double>& sizes, const std::vector<double>& values,
                        label minIndex, double minValue, double maxValue, double wantedSize, label& mid,
                        double& midValue) {
    label low = minIndex;
    double lowValue = minValue, highValue = maxValue;
    label high = static_cast<label>(values.size());
    double prev = 1e300;
    while (true) {
        const double weightedSize = sizes[mid] - sizes[minIndex];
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
        mid = findLowerIn(values, midValue, low, high);
        if (std::abs(midValue - prev) < 1e-15) return false;
        prev = midValue;
    }
    return true;
}

// hierarchGeomDecomp::sortComponent, recursively along `ord`: each level's
// bin index times the product of the earlier levels' divisions. With
// weights (OpenFOAM's weighted overload) every split but the last is the
// pivot findBinary settles on; without, the serial run's equal counts, or
// (parallel) the unweighted findBinary pivot.
void hierarchicalSort(const std::vector<std::array<double, 3>>& pts, const std::vector<double>* weights,
                      const std::array<label, 3>& n, const std::string& ord, int level, label mult, bool parallel,
                      label sizeTol, const std::vector<label>& current, std::vector<label>& proc) {
    const int a = ord[static_cast<std::size_t>(level)] - 'x';
    std::vector<label> sorted = current;
    std::stable_sort(sorted.begin(), sorted.end(), [&](label i, label j) { return pts[i][a] < pts[j][a]; });
    const label N = static_cast<label>(sorted.size());
    std::vector<double> v(static_cast<std::size_t>(N));
    for (label i = 0; i < N; ++i) v[i] = pts[sorted[i]][a];
    std::vector<double> sizes;
    if (weights) {
        // calculateSortedWeightedSizes: cumulative weights in sorted order,
        // scaled to the number of points.
        sizes.assign(static_cast<std::size_t>(N) + 1, 0.0);
        for (label i = 0; i < N; ++i) sizes[i + 1] = sizes[i] + (*weights)[sorted[i]];
        const double scale = static_cast<double>(N) / sizes[static_cast<std::size_t>(N)];
        for (double& x : sizes) x *= scale;
    }
    const double maxC = N ? v[N - 1] : -1e15;
    label left = 0;
    double leftC = N ? v[0] : 1e15;
    for (label g = 0; g < n[a]; ++g) {
        label size = N / n[a];
        double rightC = maxC;
        if (g + 1 == n[a]) {
            size = N - left;
        } else if (weights) {
            label mid = N;
            findBinaryWeighted(sizeTol, sizes, v, left, leftC, maxC, static_cast<double>(N / n[a]), mid, rightC);
            size = mid - left;
        } else if (parallel) {
            label mid = N;
            findBinary(sizeTol, v, left, leftC, maxC, static_cast<double>(N / n[a]), mid, rightC);
            size = mid - left;
        } else {
            rightC = left + size < N ? v[static_cast<std::size_t>(left + size)] : maxC;
        }
        std::vector<label> slice(sorted.begin() + left, sorted.begin() + left + size);
        for (label c : slice) proc[c] += g * mult;
        if (level < 2) hierarchicalSort(pts, weights, n, ord, level + 1, mult * n[a], parallel, sizeTol, slice, proc);
        left += size;
        leftC = rightC;
    }
}

// simpleGeomDecomp::decomposeOneProc with weights: along x, y and z in
// turn, points in coordinate order go to a group until its share of the
// summed weights is reached.
std::vector<label> simpleWeighted(const std::vector<std::array<double, 3>>& pts, const std::vector<double>& w,
                                  const std::array<label, 3>& n) {
    const std::size_t N = pts.size();
    std::vector<label> proc(N, 0), order(N);
    double summed = 0;
    for (double x : w) summed += x;
    const label mult[3] = {1, n[0], n[0] * n[1]};
    for (int a = 0; a < 3; ++a) {
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](label i, label j) { return pts[i][a] < pts[j][a]; });
        const double jump = summed / n[a];
        double sum = 0;
        std::size_t ind = 0;
        for (label j = 0; j + 1 < n[a]; ++j) {
            const double limit = jump * static_cast<double>(j + 1);
            while (sum < limit && ind < N) {
                sum += w[static_cast<std::size_t>(order[ind])];
                proc[order[ind++]] += j * mult[a];
            }
        }
        while (ind < N) proc[order[ind++]] += (n[a] - 1) * mult[a];
    }
    return proc;
}

// A wordRes entry of a dictionary: words literally, strings as regular
// expressions.
std::vector<WordRe> dictWordRes(const io::Dictionary& d, const std::string& key) {
    std::vector<WordRe> out;
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e || !e->isStream()) throw std::runtime_error(d.path() + ": missing " + key);
    for (const io::Token& t : e->stream())
        if (t.type == io::Token::Type::Word)
            out.push_back({t.text, false});
        else if (t.type == io::Token::Type::String)
            out.push_back({t.text, true});
    return out;
}

// OpenFOAM v2412 decompositionConstraints: faces whose owner and neighbour
// stay together (unblocked), and the constraints applied afterwards.
struct ConstraintSet {
    std::vector<char> unblocked;  // per face
    bool any = false;
    struct Apply {
        bool patches = false;  // preservePatches (else preserveFaceZones)
        std::vector<label> faces;
    };
    std::vector<Apply> apply;
    std::string addLog;  // the constraints' add() messages, at the split
};

// A wordRes as OpenFOAM's List<wordRe> output: "N(a \"b.*\")" up to ten
// items, else one per line.
std::string wordResText(const std::vector<WordRe>& w) {
    std::string s = std::to_string(w.size());
    const bool shortList = w.size() <= 10;
    s += shortList ? "(" : "\n(\n";
    for (std::size_t i = 0; i < w.size(); ++i) {
        if (shortList && i) s += ' ';
        s += w[i].regex ? "\"" + w[i].text + "\"" : w[i].text;
        if (!shortList) s += '\n';
    }
    return s + ")";
}

bool isCyclicType(const std::string& t) {
    return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic";
}

// decompositionConstraints::geometric::add: the faces the selection's
// topoSetFaceSources pick are unblocked (removed from the blocked set);
// with grow, every face of a cell with more than two unblocked faces too.
void addGeometric2412(const io::Dictionary& c, const io::Dictionary& cc, const std::string& caseDir,
                      const PolyMesh& mesh, const MeshGeometry& geo, const io::MeshExtras* extras, ConstraintSet& cs) {
    const label nFaces = mesh.nFaces();
    auto countUnblocked = [&] {
        label n = 0;
        for (char u : cs.unblocked) n += u ? 1 : 0;
        return n;
    };
    const label before = countUnblocked();
    std::ostringstream log;
    TopoContext ctx;
    ctx.mesh = &mesh;
    ctx.extras = extras;
    ctx.geometry = &geo;
    ctx.polyMeshDir = (fs::path(caseDir) / "constant" / "polyMesh").string();
    fs::path casePath = fs::absolute(caseDir).lexically_normal();
    if (casePath.filename().empty()) casePath = casePath.parent_path();
    for (const io::Entry* e : cc.subDict("selection").entries()) {
        if (!e->isDict()) io::refuse("decomposePar", "geometric constraint: selection entry " + e->keyword());
        const io::Dictionary& spec = e->dict();
        std::string src = spec.get<std::string>("source");
        const io::Dictionary& info = spec.isDict("sourceInfo") ? spec.subDict("sourceInfo") : spec;
        if (src == "box") src = "boxToFace";
        if (src == "sphere") src = "sphereToFace";
        if (src == "cylinder") src = "cylinderToFace";
        std::vector<char> selected;
        if (src == "surface" || src == "searchableSurfaceToFace") {
            // searchableSurfaceToFace: face centres inside a closed surface.
            const std::string st =
                info.getOrDefault<std::string>("surfaceType", info.getOrDefault<std::string>("surface", ""));
            const std::string name = info.getOrDefault<std::string>("surfaceName", casePath.filename().string());
            if (st == "disk" || st == "searchableDisk" || st == "plate" || st == "searchablePlate" || st == "plane" ||
                st == "searchablePlane") {
                const std::string full =
                    st.rfind("searchable", 0) == 0
                        ? st
                        : "searchable" + std::string(1, static_cast<char>(std::toupper(st[0]))) + st.substr(1);
                log << "--> FOAM Warning : \n    From Foam::searchableSurfaceToFace::searchableSurfaceToFace(const "
                       "Foam::word&, const Foam::polyMesh&, const Foam::dictionary&)\n    in file "
                       "topoSet/faceSources/searchableSurfaceToFace/searchableSurfaceToFace.C at line 157\n    \n"
                       "The surface "
                    << name << " (type: " << full << ") appears to be unclosed ... ignoring\n\n";
                continue;
            }
            if (st != "triSurfaceMesh" && st != "closedTriSurfaceMesh")
                io::refuse("decomposePar", "geometric constraint: surface type " + st);
            const TriSurfaceData d =
                readTriSurface((fs::path(caseDir) / "constant" / "triSurface" / name).string(), "decomposePar");
            const std::vector<char> in = triSurfaceCalcInside(d, geo.faceCentres, "decomposePar");
            log << "    Removing faces enclosed by surface '" << name << "' (type: " << st << ") ...\n";
            for (label f = 0; f < nFaces; ++f)
                if (in[static_cast<std::size_t>(f)]) cs.unblocked[static_cast<std::size_t>(f)] = 1;
            continue;
        }
        if (src != "boxToFace" && src != "sphereToFace" && src != "cylinderToFace")
            io::refuse("decomposePar", "geometric constraint: source " + src);
        const std::string line = applyTopoSource(src, info, ctx, selected);
        log << "    " << removingMessage(src, line) << "\n";
        for (label f = 0; f < nFaces; ++f)
            if (selected[static_cast<std::size_t>(f)]) cs.unblocked[static_cast<std::size_t>(f)] = 1;
    }
    label nChanged = countUnblocked() - before;
    if (c.getOrDefault<bool>("grow", false)) {
        // Cells with more than two unblocked faces: all their faces.
        std::vector<label> nUn(static_cast<std::size_t>(mesh.nCells), 0);
        for (label f = 0; f < nFaces; ++f) {
            if (!cs.unblocked[static_cast<std::size_t>(f)]) continue;
            ++nUn[static_cast<std::size_t>(mesh.owner[f])];
            if (f < mesh.nInternalFaces()) ++nUn[static_cast<std::size_t>(mesh.neighbour[f])];
        }
        std::vector<char> more(static_cast<std::size_t>(nFaces), 0);
        for (label f = 0; f < nFaces; ++f)
            if (nUn[static_cast<std::size_t>(mesh.owner[f])] > 2 ||
                (f < mesh.nInternalFaces() && nUn[static_cast<std::size_t>(mesh.neighbour[f])] > 2))
                more[static_cast<std::size_t>(f)] = 1;
        label nGrown = 0;
        for (label f = 0; f < nFaces; ++f)
            if (more[static_cast<std::size_t>(f)] && !cs.unblocked[static_cast<std::size_t>(f)]) {
                cs.unblocked[static_cast<std::size_t>(f)] = 1;
                ++nGrown;
            }
        log << "geometric : geometric constraint grow added " << nGrown << " faces\n";
        nChanged += nGrown;
    }
    log << "geometric : geometric constraint added for " << nChanged << " faces\n";
    cs.addLog += log.str();
}

std::string decomposeMeshInstance2412 = "constant";

ConstraintSet readConstraints2412(const io::Dictionary& dict, const std::string& caseDir, const PolyMesh& mesh,
                                  const MeshGeometry& geo, const io::MeshExtras* extras) {
    ConstraintSet cs;
    cs.unblocked.assign(static_cast<std::size_t>(mesh.nFaces()), 0);
    for (const char* k : {"preservePatches", "preserveFaceZones", "preserveBaffles", "singleProcessorFaceSets"})
        if (dict.found(k)) io::refuse("decomposePar", std::string(k) + " in decomposeParDict (old form)");
    const io::Dictionary* cd = dict.findDict("constraints");
    if (!cd) return cs;
    for (const io::Entry* e : cd->entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& c = e->dict();
        if (!c.getOrDefault<bool>("enabled", true)) continue;
        const std::string type = c.get<std::string>("type");
        std::cout << "Selecting decompositionConstraint " << type << "\n";
        // (Its coefficients: the dictionary itself, or <type>Coeffs.)
        const io::Dictionary* coeffs = c.findDict(type + "Coeffs");
        const io::Dictionary& cc = coeffs ? *coeffs : c;
        // The constructors' messages (decompositionConstraint debug is 1).
        if (type == "preservePatches")
            std::cout << "preservePatches : adding constraints to keep owner and (coupled) neighbour of faces in "
                         "patches "
                      << wordResText(dictWordRes(cc, "patches"))
                      << " on same processor. This only makes sense for cyclics and cyclicAMI.\n";
        else if (type == "preserveFaceZones")
            std::cout << "preserveFaceZones : adding constraints to keep owner and neighbour of faces in zones "
                      << wordResText(dictWordRes(cc, "zones")) << " on same processor\n";
        else if (type == "refinementHistory")
            std::cout << "refinementHistory : setting constraints to refinement history\n";
        else if (type == "geometric")
            std::cout << "geometric : adding " << cc.subDict("selection").entries().size()
                      << " geometric constraints for faces\n";
        else if (type == "preserveBaffles")
            std::cout << "preserveBaffles : setting constraints to preserve baffles\n";
        if (type == "refinementHistory") {
            cs.addLog +=
                "refinementHistory : reading refinementHistory from time \"" + decomposeMeshInstance2412 + "\"\n";
            const fs::path rh = fs::path(caseDir) / decomposeMeshInstance2412 / "polyMesh/refinementHistory";
            if (io::fileExists(rh.string()) || io::fileExists(rh.string() + ".gz"))
                io::refuse("decomposePar", "refinementHistory constraint with a refinement history");
            continue;  // no history: nothing constrained
        }
        if (type == "geometric") {
            addGeometric2412(c, cc, caseDir, mesh, geo, extras, cs);
            continue;
        }
        if (type == "preserveBaffles") {
            // localPointRegion::findDuplicateFacePairs: boundary faces on the
            // same points (none in a mesh without baffles).
            std::map<std::vector<label>, label> seen;
            for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f) {
                std::vector<label> key(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
                std::sort(key.begin(), key.end());
                if (!seen.emplace(std::move(key), f).second)
                    io::refuse("decomposePar", "preserveBaffles constraint on a mesh with baffles");
            }
            continue;
        }
        ConstraintSet::Apply ap;
        if (type == "preservePatches") {
            ap.patches = true;
            const auto pats = dictWordRes(cc, "patches");
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const Patch& pp = mesh.patches[p];
                bool hit = matchesWordRes(pats, pp.name, "decomposePar");
                if (!hit && extras && p < extras->patches.size())
                    for (const std::string& g : extras->patches[p].groups)
                        hit = hit || matchesWordRes(pats, g, "decomposePar");
                if (!hit) continue;
                if (pp.type.rfind("cyclicA", 0) == 0 || pp.type == "cyclicPeriodicAMI" ||
                    pp.type.rfind("processor", 0) == 0)
                    io::refuse("decomposePar", "preservePatches on " + pp.type + " patch " + pp.name);
                for (label f = pp.start; f < pp.start + pp.size; ++f) ap.faces.push_back(f);
            }
        } else if (type == "preserveFaceZones") {
            const auto pats = dictWordRes(cc, "zones");
            if (extras)
                for (const io::Zone& z : extras->faceZones)
                    if (matchesWordRes(pats, z.name, "decomposePar"))
                        ap.faces.insert(ap.faces.end(), z.labels.begin(), z.labels.end());
        } else {
            io::refuse("decomposePar", "decomposition constraint " + type);
        }
        for (label f : ap.faces) cs.unblocked[static_cast<std::size_t>(f)] = 1;
        cs.apply.push_back(std::move(ap));
    }
    // syncTools::syncFaceList(andEqOp) on the blocked flags: a cyclic face
    // pair is unblocked when either side is.
    for (const Patch& pp : mesh.patches) {
        if (!isCyclicType(pp.type)) continue;
        const Patch* nb = nullptr;
        for (const Patch& q : mesh.patches)
            if (q.name == pp.coupling.neighbourPatch) nb = &q;
        if (!nb || nb->size != pp.size) continue;
        for (label i = 0; i < pp.size; ++i)
            if (cs.unblocked[static_cast<std::size_t>(pp.start + i)])
                cs.unblocked[static_cast<std::size_t>(nb->start + i)] = 1;
    }
    for (char u : cs.unblocked) cs.any = cs.any || u;
    return cs;
}

// decompositionConstraint::getMinBoundaryValue (cyclics; no AMI) and the
// apply loops of preservePatches/preserveFaceZones: a constrained cell takes
// the lower processor across its face until nothing changes.
void applyConstraints2412(const ConstraintSet& cs, const PolyMesh& mesh, std::vector<label>& proc) {
    const label nInt = mesh.nInternalFaces();
    for (const auto& ap : cs.apply) {
        while (true) {
            std::vector<label> dest(static_cast<std::size_t>(mesh.nFaces() - nInt));
            for (label f = nInt; f < mesh.nFaces(); ++f) dest[f - nInt] = proc[mesh.owner[f]];
            for (const Patch& pp : mesh.patches) {
                if (!isCyclicType(pp.type)) continue;
                for (const Patch& q : mesh.patches)
                    if (q.name == pp.coupling.neighbourPatch && q.size == pp.size)
                        for (label i = 0; i < pp.size; ++i)
                            dest[pp.start + i - nInt] =
                                std::min(proc[mesh.owner[pp.start + i]], proc[mesh.owner[q.start + i]]);
            }
            label changed = 0;
            for (label f : ap.faces) {
                const label own = mesh.owner[f];
                const label other = f < nInt ? proc[mesh.neighbour[f]] : dest[f - nInt];
                if (other < proc[own]) {
                    proc[own] = other;
                    ++changed;
                }
            }
            if (!changed) break;
        }
    }
}


}  // namespace

namespace {

// polyMesh::calcDirections: -1 for a direction the empty faces (or, when
// there are wedges, the wedge planes) span, else 1.
std::array<int, 3> geometricDirs(const std::vector<Vec3>& emptyAreas, const std::vector<Vec3>& wedgeNormals) {
    std::array<int, 3> d{1, 1, 1};
    auto knock = [&](const std::vector<Vec3>& v) {
        double s[3] = {0, 0, 0};
        for (const Vec3& a : v) {
            s[0] += std::abs(static_cast<double>(a.x));
            s[1] += std::abs(static_cast<double>(a.y));
            s[2] += std::abs(static_cast<double>(a.z));
        }
        const double m = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        for (int k = 0; k < 3; ++k) d[k] = (m > 0 ? s[k] / m : 0.0) > 1e-6 ? -1 : 1;
    };
    if (!emptyAreas.empty()) knock(emptyAreas);
    if (!wedgeNormals.empty()) knock(wedgeNormals);
    return d;
}

// wedgePolyPatch::centreNormal, as the patch's mean unit face normal.
Vec3 wedgeCentreNormal(const MeshGeometry& geo, const Patch& pp) {
    Vec3 s{0, 0, 0};
    for (label f = pp.start; f < pp.start + pp.size; ++f) {
        const Vec3& a = geo.faceAreas[f];
        const double m = std::sqrt(static_cast<double>(a.x * a.x + a.y * a.y + a.z * a.z));
        if (m > 0) s += Vec3(static_cast<scalar>(a.x / m), static_cast<scalar>(a.y / m), static_cast<scalar>(a.z / m));
    }
    return s;
}

std::array<int, 3> meshDirs(const PolyMesh& mesh, const MeshGeometry& geo) {
    std::vector<Vec3> empty, wedge;
    for (const Patch& pp : mesh.patches) {
        if (pp.size == 0) continue;
        if (pp.type == "empty")
            for (label f = pp.start; f < pp.start + pp.size; ++f) empty.push_back(geo.faceAreas[f]);
        else if (pp.type == "wedge")
            wedge.push_back(wedgeCentreNormal(geo, pp));
    }
    return geometricDirs(empty, wedge);
}

// geomDecomp::checkDecompositionDirections (OpenFOAM v1912 and v2412).
void checkDirections(const std::array<label, 3>& n, const std::array<int, 3>& dirs) {
    const bool v24 = io::esiVersion() >= 2412;
    for (int k = 0; k < 3; ++k) {
        if (n[k] > 1 && dirs[k] == -1) {
            std::cout << "--> FOAM Warning : \n    From " << (v24 ? "" : "function ")
                      << "void Foam::geomDecomp::checkDecompositionDirections(const Foam::Vector<int>&) const\n"
                      << "    in file geomDecomp/geomDecomp.C at line " << (v24 ? 139 : 72) << "\n"
                      << "    Trying to decompose a 1/2D mesh into " << n[k] << " parts in direction " << "xyz"[k]
                      << "\n";
        }
    }
}

// simple / hierarchical on cell centres (no constraints).
std::vector<label> geometricCells(const io::Dictionary& dict, const std::string& methodName,
                                  const std::vector<Vec3>& centres, int nProcs, bool parallel,
                                  const std::array<int, 3>* dirs) {
    const label nCells = static_cast<label>(centres.size());
    std::vector<label> proc(static_cast<std::size_t>(nCells), 0);
    const io::Dictionary* c = methodCoeffs(dict, methodName);
    if (!c) throw std::runtime_error(dict.path() + ": " + methodName + " needs " + methodName + "Coeffs { n (nx ny nz); }");
    const auto n = readN(*c, nProcs, methodName);
    if (dirs) checkDirections(n, *dirs);
    const double delta = c->getOrDefault<double>("delta", 0.001);
    const auto pts = rotated(centres, delta);
    const label mult[3] = {1, n[0], n[0] * n[1]};
    if (methodName == "simple") {
        std::vector<label> order(static_cast<std::size_t>(nCells));
        for (int a = 0; a < 3; ++a) {
            std::iota(order.begin(), order.end(), 0);
            std::stable_sort(order.begin(), order.end(), [&](label i, label j) { return pts[i][a] < pts[j][a]; });
            const label each = nCells / n[a], extra = nCells - n[a] * each;
            label k = 0;
            for (label g = 0; g < n[a]; ++g)
                for (label m = 0; m < each + (g < extra ? 1 : 0); ++m) proc[order[k++]] += g * mult[a];
        }
    } else {
        const std::string ord = c->getOrDefault<std::string>("order", "xyz");
        if (ord.size() != 3 || !std::is_permutation(ord.begin(), ord.end(), std::string("xyz").begin()))
            throw std::runtime_error(c->path() + "/order: " + ord + " (a permutation of xyz)");
        std::vector<label> all(static_cast<std::size_t>(nCells));
        std::iota(all.begin(), all.end(), 0);
        // In parallel (redistributePar) every split but the last is the
        // pivot findBinary settles on, within sizeTol cells.
        const label sizeTol = std::max<label>(1, static_cast<label>(1e-3 * nCells / nProcs));
        hierarchicalSort(pts, nullptr, n, ord, 0, 1, parallel, sizeTol, all, proc);
    }
    return proc;
}

// v2412 structuredDecomp: the layer of cells next to `patches` split by the
// inner method (its coefficients in structuredCoeffs), then carried through
// the mesh by a FaceCellWave (first value to reach a cell wins).
std::vector<label> structuredCells(const io::Dictionary& dict, const std::string& caseDir, const PolyMesh& mesh,
                                   const MeshGeometry& geo, int nProcs, bool parallel, const io::MeshExtras* extras) {
    (void)caseDir;
    if (parallel) io::refuse("decomposePar", "method structured in a parallel redistribution");
    const io::Dictionary* sc = dict.findDict("structuredCoeffs");
    if (!sc) sc = dict.findDict("coeffs");
    if (!sc) throw std::runtime_error(dict.path() + ": method structured needs structuredCoeffs");
    const std::string inner = sc->get<std::string>("method");
    std::cout << "Decomposition method " << inner << " [" << nProcs << "]\n";
    if (inner != "simple" && inner != "hierarchical")
        io::refuse("decomposePar",
                   "method structured with inner method " + inner + " (simple and hierarchical are supported)");
    const auto pats = dictWordRes(*sc, "patches");
    const label nCells = mesh.nCells, nFaces = mesh.nFaces();
    std::vector<label> patchIds;
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        bool hit = matchesWordRes(pats, mesh.patches[p].name, "decomposePar");
        if (!hit && extras && p < extras->patches.size())
            for (const std::string& g : extras->patches[p].groups) hit = hit || matchesWordRes(pats, g, "decomposePar");
        if (hit) patchIds.push_back(static_cast<label>(p));
    }
    std::vector<char> inLayer(static_cast<std::size_t>(nCells), 0);
    for (label p : patchIds) {
        const Patch& pp = mesh.patches[p];
        for (label f = pp.start; f < pp.start + pp.size; ++f) inLayer[mesh.owner[f]] = 1;
    }
    std::vector<label> layer;  // fvMeshSubset cellMap: ascending
    std::vector<Vec3> subCc;
    for (label c = 0; c < nCells; ++c)
        if (inLayer[c]) {
            layer.push_back(c);
            subCc.push_back(geo.cellCentres[c]);
        }
    // The submesh's directions: its exposed faces go to the empty patch
    // oldInternalFaces; the original empty/wedge patches keep their faces
    // of the layer.
    std::vector<Vec3> empty, wedge;
    for (const Patch& pp : mesh.patches) {
        if (pp.type != "empty" && pp.type != "wedge") continue;
        bool any = false;
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            if (inLayer[mesh.owner[f]]) {
                any = true;
                if (pp.type == "empty") empty.push_back(geo.faceAreas[f]);
            }
        if (any && pp.type == "wedge") io::refuse("decomposePar", "method structured on a mesh with wedge patches");
    }
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
        if (inLayer[mesh.owner[f]] != inLayer[mesh.neighbour[f]]) empty.push_back(geo.faceAreas[f]);
    const std::array<int, 3> dirs = geometricDirs(empty, wedge);
    const std::vector<label> subProc = geometricCells(*sc, inner, subCc, nProcs, false, &dirs);
    std::vector<label> cellProc(static_cast<std::size_t>(nCells), -1);
    for (std::size_t i = 0; i < layer.size(); ++i) cellProc[layer[i]] = subProc[i];

    // FaceCellWave<topoDistanceData<label>> from the patch faces.
    std::vector<label> faceVal(static_cast<std::size_t>(nFaces), -1), cellVal(static_cast<std::size_t>(nCells), -1);
    std::vector<label> changedFaces, changedCells;
    for (label p : patchIds) {
        const Patch& pp = mesh.patches[p];
        for (label f = pp.start; f < pp.start + pp.size; ++f) {
            faceVal[f] = cellProc[mesh.owner[f]];
            changedFaces.push_back(f);
        }
    }
    // primitiveMesh::cells(): owned faces ascending, then neighboured ones.
    std::vector<label> cfStart(static_cast<std::size_t>(nCells) + 1, 0), cf;
    for (label f = 0; f < nFaces; ++f) ++cfStart[mesh.owner[f] + 1];
    for (label f = 0; f < mesh.nInternalFaces(); ++f) ++cfStart[mesh.neighbour[f] + 1];
    for (label c = 0; c < nCells; ++c) cfStart[c + 1] += cfStart[c];
    cf.resize(static_cast<std::size_t>(cfStart[nCells]));
    {
        std::vector<label> fill(cfStart.begin(), cfStart.end() - 1);
        for (label f = 0; f < nFaces; ++f) cf[fill[mesh.owner[f]]++] = f;
        for (label f = 0; f < mesh.nInternalFaces(); ++f) cf[fill[mesh.neighbour[f]]++] = f;
    }
    while (!changedFaces.empty()) {
        changedCells.clear();
        for (label f : changedFaces) {
            auto visit = [&](label c) {
                if (cellVal[c] == -1) {
                    cellVal[c] = faceVal[f];
                    changedCells.push_back(c);
                }
            };
            visit(mesh.owner[f]);
            if (f < mesh.nInternalFaces()) visit(mesh.neighbour[f]);
        }
        changedFaces.clear();
        for (label c : changedCells)
            for (label k = cfStart[c]; k < cfStart[c + 1]; ++k) {
                const label f = cf[k];
                if (faceVal[f] == -1) {
                    faceVal[f] = cellVal[c];
                    changedFaces.push_back(f);
                }
            }
    }
    for (label c = 0; c < nCells; ++c)
        if (cellVal[c] == -1)
            io::refuse("decomposePar",
                       "method structured: cells the patches do not reach (OpenFOAM puts them on "
                       "processor 0 with a warning)");
    return cellVal;
}

}  // namespace

std::vector<MultiLevelLevel> multiLevelLevels(const io::Dictionary& dict) {
    const io::Dictionary* c = methodCoeffs(dict, "multiLevel");
    if (!c || c == &dict) throw std::runtime_error(dict.path() + ": multiLevel needs multiLevelCoeffs { level0 {...} }");
    std::vector<MultiLevelLevel> out;
    for (const io::Entry* e : c->entries()) {
        const io::Dictionary* d = c->findDict(e->keyword());
        if (!d) {
            // (v2412's shorthand: method and domains (n0 n1 ...) in the coeffs.)
            if (e->keyword() == "method" || e->keyword() == "domains")
                io::refuse("decomposePar", "multiLevel's method/domains shorthand (level sub-dictionaries are)");
            continue;
        }
        MultiLevelLevel lv;
        lv.dict = d;
        lv.method = d->get<std::string>(d->found("decomposer") ? "decomposer" : "method");
        lv.nDomains = d->get<label>("numberOfSubdomains");
        if (lv.method != "simple" && lv.method != "hierarchical")
            io::refuse("decomposePar", "multiLevel level method " + lv.method + " (simple and hierarchical are)");
        out.push_back(lv);
    }
    if (out.empty()) throw std::runtime_error(c->path() + ": no levels");
    return out;
}

std::vector<label> decomposeCells(const io::Dictionary& dict, const std::string& caseDir, const PolyMesh& mesh,
                                  const MeshGeometry& geo, int nProcs, std::string& methodName, bool parallel,
                                  const io::MeshExtras* extras, const std::string& region) {
    methodName = dict.get<std::string>(dict.found("decomposer") ? "decomposer" : "method");  // OpenFOAM 13: decomposer
    const label nCells = mesh.nCells;
    std::vector<label> proc(static_cast<std::size_t>(nCells), 0);
    // OpenFOAM v2412 decompositionMethod::decompose with constraints: cells
    // joined by unblocked faces are agglomerated (regionSplit), the regions
    // split by their first cell's centre weighted by their cell counts, then
    // each constraint applied.
    const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412 && !parallel;
    ConstraintSet cs;
    if (esi2412) cs = readConstraints2412(dict, caseDir, mesh, geo, extras);
    std::cout << cs.addLog;
    if (nProcs == 1) return proc;
    if (cs.any) {
        // regionSplit::localRegionSplit: regions numbered by their lowest cell,
        // connected through unblocked internal faces and cyclic face pairs.
        std::vector<label> parent(static_cast<std::size_t>(nCells));
        std::iota(parent.begin(), parent.end(), 0);
        std::function<label(label)> root = [&](label c) {
            while (parent[c] != c) c = parent[c] = parent[parent[c]];
            return c;
        };
        auto join = [&](label a, label b) {
            a = root(a);
            b = root(b);
            if (a != b) parent[std::max(a, b)] = std::min(a, b);
        };
        for (label f = 0; f < mesh.nInternalFaces(); ++f)
            if (cs.unblocked[static_cast<std::size_t>(f)]) join(mesh.owner[f], mesh.neighbour[f]);
        for (const Patch& pp : mesh.patches) {
            if (!isCyclicType(pp.type)) continue;
            for (const Patch& q : mesh.patches)
                if (q.name == pp.coupling.neighbourPatch && q.size == pp.size)
                    for (label i = 0; i < pp.size; ++i)
                        if (cs.unblocked[static_cast<std::size_t>(pp.start + i)] &&
                            cs.unblocked[static_cast<std::size_t>(q.start + i)])
                            join(mesh.owner[pp.start + i], mesh.owner[q.start + i]);
        }
        std::vector<label> region(static_cast<std::size_t>(nCells), -1), firstCell;
        std::vector<double> weights;
        for (label c = 0; c < nCells; ++c) {
            const label r = root(c);
            if (region[r] < 0) {
                region[r] = static_cast<label>(firstCell.size());
                firstCell.push_back(c);
                weights.push_back(0.0);
            }
            region[c] = region[r];
            weights[static_cast<std::size_t>(region[c])] += 1.0;
        }
        std::vector<Vec3> centres;
        for (label c : firstCell) centres.push_back(geo.cellCentres[c]);
        std::vector<label> regionProc;
        if (methodName == "simple" || methodName == "hierarchical") {
            const io::Dictionary* c = methodCoeffs(dict, methodName);
            if (!c) throw std::runtime_error(dict.path() + ": " + methodName + " needs " + methodName + "Coeffs { n (nx ny nz); }");
            const auto n = readN(*c, nProcs, methodName);
            const auto pts = rotated(centres, c->getOrDefault<double>("delta", 0.001));
            if (methodName == "simple") {
                regionProc = simpleWeighted(pts, weights, n);
            } else {
                const std::string ord = c->getOrDefault<std::string>("order", "xyz");
                if (ord.size() != 3 || !std::is_permutation(ord.begin(), ord.end(), std::string("xyz").begin()))
                    throw std::runtime_error(c->path() + "/order: " + ord + " (a permutation of xyz)");
                const label nPts = static_cast<label>(pts.size());
                const label sizeTol = std::max<label>(1, static_cast<label>(1e-3 * nPts / nProcs));
                std::vector<label> all(static_cast<std::size_t>(nPts));
                std::iota(all.begin(), all.end(), 0);
                regionProc.assign(static_cast<std::size_t>(nPts), 0);
                hierarchicalSort(pts, &weights, n, ord, 0, 1, false, sizeTol, all, regionProc);
            }
        } else if (methodName == "scotch") {
#ifdef VELA_HAVE_SCOTCH
            // decompositionMethod::decompose(mesh, fineToCoarse, ...): the
            // regions' graph (calcCellCells) weighted by their cell counts.
            regionProc = scotchCells2412(dict, mesh, nProcs, region, weights);
#else
            io::refuse("decomposePar", "method scotch needs VelaCFD built with Scotch");
#endif
        } else {
            io::refuse("decomposePar", "method " + methodName + " with decomposition constraints");
        }
        for (label c = 0; c < nCells; ++c) proc[c] = regionProc[static_cast<std::size_t>(region[c])];
        applyConstraints2412(cs, mesh, proc);
        return proc;
    }
    if (methodName == "structured" && !io::foundationDialect() && io::esiVersion() >= 2412) {
        if (cs.any) io::refuse("decomposePar", "method structured with decomposition constraints");
        return structuredCells(dict, caseDir, mesh, geo, nProcs, parallel, extras);
    }
    if (methodName == "simple" || methodName == "hierarchical") {
        std::array<int, 3> dirs{1, 1, 1};
        if (!io::foundationDialect() && !parallel) dirs = meshDirs(mesh, geo);
        return geometricCells(dict, methodName, geo.cellCentres, nProcs, parallel,
                              !io::foundationDialect() && !parallel ? &dirs : nullptr);
    }
    if (methodName == "multiLevel") {
        // multiLevel: the cells split by the first level's method, each part
        // (its cells in order) by the next level's, and so on; processor =
        // part * (cells' share of domains below) + sub-part.
        const auto levels = multiLevelLevels(dict);
        label total = 1;
        for (const auto& lv : levels) total *= lv.nDomains;
        if (total != nProcs)
            throw std::runtime_error(dict.path() + ": multiLevel levels make " + std::to_string(total) +
                                     " domains, numberOfSubdomains is " + std::to_string(nProcs));
        std::function<void(const std::vector<label>&, std::size_t, label)> split =
            [&](const std::vector<label>& cells, std::size_t level, label offset) {
                const MultiLevelLevel& lv = levels[level];
                std::vector<Vec3> pts;
                pts.reserve(cells.size());
                for (label c : cells) pts.push_back(geo.cellCentres[static_cast<std::size_t>(c)]);
                const std::vector<label> dist = geometricCells(*lv.dict, lv.method, pts, lv.nDomains, parallel, nullptr);
                label below = 1;
                for (std::size_t k = level + 1; k < levels.size(); ++k) below *= levels[k].nDomains;
                for (std::size_t i = 0; i < cells.size(); ++i)
                    proc[static_cast<std::size_t>(cells[i])] = offset + dist[i] * below;
                if (level + 1 == levels.size()) return;
                for (label d = 0; d < lv.nDomains; ++d) {
                    std::vector<label> sub;
                    for (std::size_t i = 0; i < cells.size(); ++i)
                        if (dist[i] == d) sub.push_back(cells[i]);
                    split(sub, level + 1, offset + d * below);
                }
            };
        std::vector<label> all(static_cast<std::size_t>(nCells));
        std::iota(all.begin(), all.end(), 0);
        split(all, 0, 0);
        return proc;
    }
    if (methodName == "manual") {
        const io::Dictionary* c = methodCoeffs(dict, methodName);
        std::string file = c ? c->getOrDefault<std::string>("dataFile", "") : "";
        if (file.empty()) file = dict.get<std::string>("dataFile");
        std::string path = file;
        if (!fs::path(file).is_absolute()) {
            // Read from the mesh's constant directory, constant/<region>
            // for a region mesh.
            path = (fs::path(caseDir) / "constant" / region / file).string();
            if (!io::fileExists(path) && !io::fileExists(path + ".gz")) path = (fs::path(caseDir) / file).string();
        }
        const auto labels = io::readSetLabels(path);
        if (static_cast<label>(labels.size()) != nCells)
            throw std::runtime_error(path + ": " + std::to_string(labels.size()) + " entries for " +
                                     std::to_string(nCells) + " cells");
        for (label i = 0; i < nCells; ++i) {
            if (labels[i] < 0 || labels[i] >= nProcs)
                throw std::runtime_error(path + ": processor " + std::to_string(labels[i]) + " out of range");
            proc[i] = labels[i];
        }
        return proc;
    }
    if (methodName == "random" && esi2412) {
        // randomDecomp::randomMap: Random(0), each cell (or run of agglom
        // cells) Random::position<label>(0, n - 1) = min(label(r*n), n - 1).
        const io::Dictionary* c = methodCoeffs(dict, methodName);
        const label agglom = c ? c->getOrDefault<label>("agglom", 0) : 0;
        lagrangian::CloudRandom rnd(0);
        auto draw = [&] {
            const label v = static_cast<label>(rnd.sample01() * static_cast<double>(nProcs));
            return std::min<label>(v, nProcs - 1);
        };
        label cached = 0, repeat = 0;
        for (label i = 0; i < nCells; ++i) {
            if (agglom > 1) {
                if (!repeat) {
                    cached = draw();
                    repeat = agglom;
                }
                --repeat;
                proc[i] = cached;
            } else {
                proc[i] = draw();
            }
        }
        return proc;
    }
    if (methodName == "scotch") {
#ifdef VELA_HAVE_SCOTCH
        if (esi2412) return scotchCells2412(dict, mesh, nProcs);
        return scotchCells(dict, mesh, nProcs);
#else
        io::refuse("decomposePar",
                   "method scotch needs VelaCFD built with Scotch (apt install libscotch-dev, then rebuild); "
                   "use hierarchical with coeffs { n (nx ny nz); } instead");
#endif
    }
    io::refuse("decomposePar", "method " + methodName +
                                   " is not supported yet (simple, hierarchical, multiLevel, manual, scotch and v2412's random "
                                   "are). Use scotch or hierarchical "
                                   "with coeffs { n (nx ny nz); } for a geometric split.");
}

std::vector<std::vector<label>> stitchedNonConformalPolyFaces(const PolyMesh& mesh) {
    std::vector<std::vector<label>> out(mesh.patches.size());
    const MeshGeometry g = computeGeometry(mesh);
    if (!g.stitch) return out;
    for (std::size_t q = 0; q < out.size() && q < g.stitch->polyFaces.size(); ++q)
        out[q].assign(g.stitch->polyFaces[q].begin(), g.stitch->polyFaces[q].end());
    return out;
}

std::vector<ProcMesh> splitMesh(const PolyMesh& mesh, const io::MeshExtras& extras, const std::vector<label>& cellProc,
                                int nProcs, const std::vector<std::vector<label>>* ncPolyFaces,
                                const std::vector<std::vector<label>>* mappedNbrProc) {
    const label nInt = mesh.nInternalFaces();
    const std::size_t nPatches = mesh.patches.size();
    std::vector<ProcMesh> out(static_cast<std::size_t>(nProcs));
    std::vector<label> newCell(static_cast<std::size_t>(mesh.nCells));
    for (label c = 0; c < mesh.nCells; ++c) {
        ProcMesh& pm = out[cellProc[c]];
        newCell[c] = static_cast<label>(pm.cellAddr.size());
        pm.cellAddr.push_back(c);
    }
    auto patchIndex = [&](const std::string& name) -> label {
        for (std::size_t i = 0; i < nPatches; ++i)
            if (mesh.patches[i].name == name) return static_cast<label>(i);
        return -1;
    };
    auto isCyclic = [](const std::string& t) { return t == "cyclic" || t == "cyclicSlip"; };

    // Per processor: internal faces, faces per original patch, processor
    // faces per neighbour, processorCyclic faces per (neighbour, patch).
    struct Lists {
        std::vector<label> internal;
        std::vector<std::vector<label>> patch;
        std::map<label, std::vector<ProcFace>> proc;
        std::map<std::pair<label, label>, std::vector<ProcFace>> procCyclic;
    };
    std::vector<Lists> lists(static_cast<std::size_t>(nProcs));
    for (auto& l : lists) l.patch.resize(nPatches);
    for (label f = 0; f < nInt; ++f) {
        const label o = mesh.owner[f], n = mesh.neighbour[f];
        const label po = cellProc[o], pn = cellProc[n];
        if (po == pn) {
            lists[po].internal.push_back(f);
        } else {
            lists[po].proc[pn].push_back({f, false, n});
            lists[pn].proc[po].push_back({f, true, o});
        }
    }
    for (std::size_t p = 0; p < nPatches; ++p) {
        const Patch& patch = mesh.patches[p];
        label nbrPatch = -1;
        if (isCyclic(patch.type)) {
            nbrPatch = patchIndex(patch.coupling.neighbourPatch);
            if (nbrPatch < 0 || mesh.patches[nbrPatch].size != patch.size)
                throw std::runtime_error("cyclic patch " + patch.name + ": neighbour patch " +
                                         patch.coupling.neighbourPatch + " not found or of another size");
        }
        if (patch.type == "processor" || patch.type == "processorCyclic")
            throw std::runtime_error("the mesh is already decomposed (patch " + patch.name + ")");
        for (label i = 0; i < patch.size; ++i) {
            const label f = patch.start + i;
            const label po = cellProc[mesh.owner[f]];
            if (nbrPatch >= 0) {
                const label g = mesh.patches[nbrPatch].start + i;
                const label pn = cellProc[mesh.owner[g]];
                if (pn != po) {
                    lists[po].procCyclic[{pn, static_cast<label>(p)}].push_back({f, false, mesh.owner[g]});
                    continue;
                }
            }
            lists[po].patch[p].push_back(f);
        }
    }

    // OpenFOAM 13 non-conformal cyclics (domainDecomposition::
    // processInterCyclics): every processor holding faces of a couple's
    // original patch gets an interface to every processor holding faces of
    // the partner's original patch, in four passes: owner couples then
    // neighbour couples towards higher processors, neighbour couples then
    // owner couples towards lower ones (the faces follow on stitching).
    auto ncType = [&](std::size_t q) -> std::string {
        return q < extras.patches.size() ? extras.patches[q].type : std::string();
    };
    auto ncEntry = [&](std::size_t q, const char* key) -> std::string {
        if (q >= extras.patches.size() || !extras.patches[q].dict.found(key))
            throw std::runtime_error("patch " + mesh.patches[q].name + ": no " + key);
        return extras.patches[q].dict.get<std::string>(key);
    };
    std::vector<std::map<label, std::vector<label>>> ncSub(static_cast<std::size_t>(nProcs));
    std::vector<label> ncPartner(nPatches, -1);
    if (ncPolyFaces) {
        std::vector<std::set<label>> procsOf(nPatches);
        for (std::size_t q = 0; q < nPatches; ++q)
            for (label i = 0; i < mesh.patches[q].size; ++i)
                procsOf[q].insert(cellProc[mesh.owner[mesh.patches[q].start + i]]);
        for (std::size_t q = 0; q < nPatches; ++q) {
            const std::string t = ncType(q);
            if (t == "nonConformalMappedWall" && (!mappedNbrProc || q >= mappedNbrProc->size() ||
                                                  (*mappedNbrProc)[q].size() != (*ncPolyFaces)[q].size()))
                throw std::runtime_error("patch " + mesh.patches[q].name + ": no neighbour region decomposition");
            if (t != "nonConformalCyclic") continue;
            ncPartner[q] = patchIndex(ncEntry(q, "neighbourPatch"));
            if (ncPartner[q] < 0)
                throw std::runtime_error("patch " + mesh.patches[q].name + ": unknown neighbourPatch");
        }
        // (An explicit list: nvcc cannot deduce a braced list of pairs.)
        static const std::pair<bool, bool> passes[] = {{true, true}, {false, true}, {false, false}, {true, false}};
        for (const auto& [ownerPass, first] : passes) {
            for (std::size_t q = 0; q < nPatches; ++q) {
                if (ncPartner[q] < 0 || (static_cast<label>(q) < ncPartner[q]) != ownerPass) continue;
                const label orig = patchIndex(ncEntry(q, "originalPatch"));
                const label nbrOrig = patchIndex(ncEntry(static_cast<std::size_t>(ncPartner[q]), "originalPatch"));
                if (orig < 0 || nbrOrig < 0)
                    throw std::runtime_error("patch " + mesh.patches[q].name + ": unknown originalPatch");
                for (label a : procsOf[orig])
                    for (label b : procsOf[nbrOrig]) {
                        if (!((first && a < b) || (!first && a > b))) continue;
                        auto& v = ncSub[a][b];
                        if (v.empty() || v.back() != static_cast<label>(q)) v.push_back(static_cast<label>(q));
                    }
            }
        }
        for (int p = 0; p < nProcs; ++p)
            if (!lists[p].procCyclic.empty())
                io::refuse("decomposePar",
                           "cyclic patches split between processors in a mesh with non-conformal "
                           "couples");
    }

    for (int p = 0; p < nProcs; ++p) {
        ProcMesh& pm = out[p];
        Lists& L = lists[p];
        // Face list in processor order.
        for (label f : L.internal) pm.faces.push_back({f, false, -1});
        const label nIntP = static_cast<label>(pm.faces.size());
        std::vector<std::pair<label, label>> ranges;  // start,size per output patch
        for (std::size_t q = 0; q < nPatches; ++q) {
            const label start = static_cast<label>(pm.faces.size());
            for (label f : L.patch[q]) pm.faces.push_back({f, false, -1});
            ranges.push_back({start, static_cast<label>(pm.faces.size()) - start});
            pm.patchAddr.push_back(static_cast<label>(q));
            pm.referPatch.push_back(-1);
        }
        // processor patches: by neighbour, the plain one first, then the
        // processorCyclic ones by cyclic patch.
        std::set<label> nbrs;
        for (const auto& [n, v] : L.proc) nbrs.insert(n);
        for (const auto& [k, v] : L.procCyclic) nbrs.insert(k.first);
        for (const auto& [n, v] : ncSub[p]) nbrs.insert(n);
        struct NewPatch {
            std::string name, type;
            label nbr, refer;
        };
        std::vector<NewPatch> newPatches;
        for (label n : nbrs) {
            auto it = L.proc.find(n);
            if (it != L.proc.end()) {
                auto& v = it->second;
                std::sort(v.begin(), v.end(), [](const ProcFace& a, const ProcFace& b) { return a.orig < b.orig; });
                const label start = static_cast<label>(pm.faces.size());
                pm.faces.insert(pm.faces.end(), v.begin(), v.end());
                ranges.push_back({start, static_cast<label>(v.size())});
                newPatches.push_back(
                    {"procBoundary" + std::to_string(p) + "to" + std::to_string(n), "processor", n, -1});
            }
            if (auto nit = ncSub[p].find(n); nit != ncSub[p].end())
                for (label q : nit->second) {
                    ranges.push_back({static_cast<label>(pm.faces.size()), 0});
                    newPatches.push_back({"procBoundary" + std::to_string(p) + "to" + std::to_string(n) + "through" +
                                              mesh.patches[q].name,
                                          "nonConformalProcessorCyclic", n, q});
                }
            // ESI's domainDecomposition::processInterCyclics: toward a
            // higher processor the sub-patches of owner cyclics (lower
            // index than their neighbour) come first, then the others; toward
            // a lower one the other way round (each group in patch order).
            std::vector<std::pair<label, label>> keys;
            for (const auto& [k, v] : L.procCyclic)
                if (k.first == n) keys.push_back(k);
            if (!io::foundationDialect()) {
                auto ownerCyclic = [&](label q) {
                    for (std::size_t r = 0; r < mesh.patches.size(); ++r)
                        if (mesh.patches[r].name == mesh.patches[static_cast<std::size_t>(q)].coupling.neighbourPatch)
                            return q < static_cast<label>(r);
                    return true;
                };
                std::stable_sort(keys.begin(), keys.end(), [&](const auto& a, const auto& b) {
                    const bool oa = ownerCyclic(a.second), ob = ownerCyclic(b.second);
                    if (oa != ob) return (p < n) ? oa : ob;
                    return a.second < b.second;
                });
            }
            for (const auto& key : keys) {
                auto& k = key;
                auto& v = L.procCyclic.at(key);
                const label start = static_cast<label>(pm.faces.size());
                pm.faces.insert(pm.faces.end(), v.begin(), v.end());
                ranges.push_back({start, static_cast<label>(v.size())});
                newPatches.push_back({"procBoundary" + std::to_string(p) + "to" + std::to_string(n) + "through" +
                                          mesh.patches[k.second].name,
                                      "processorCyclic", n, k.second});
            }
        }
        for (const auto& np : newPatches) {
            pm.patchAddr.push_back(-1);
            pm.referPatch.push_back(np.refer);
        }

        // Points: used ones, sorted by original index.
        std::vector<char> used(static_cast<std::size_t>(mesh.nPoints()), 0);
        for (const auto& pf : pm.faces)
            for (label k = 0; k < mesh.faceSize(pf.orig); ++k) used[mesh.face(pf.orig)[k]] = 1;
        std::vector<label> newPoint(used.size(), -1);
        for (label i = 0; i < mesh.nPoints(); ++i) {
            if (!used[i]) continue;
            newPoint[i] = static_cast<label>(pm.pointAddr.size());
            pm.pointAddr.push_back(i);
            pm.mesh.points.push_back(mesh.points[i]);
        }
        // Topology.
        PolyMesh& m = pm.mesh;
        m.nCells = static_cast<label>(pm.cellAddr.size());
        m.faceOffsets.push_back(0);
        for (const auto& pf : pm.faces) {
            const label* v = mesh.face(pf.orig);
            const label n = mesh.faceSize(pf.orig);
            if (!pf.flip) {
                for (label k = 0; k < n; ++k) m.faceVertices.push_back(newPoint[v[k]]);
            } else {
                m.faceVertices.push_back(newPoint[v[0]]);
                for (label k = n - 1; k >= 1; --k) m.faceVertices.push_back(newPoint[v[k]]);
            }
            m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
            const label ownerCell = pf.flip ? mesh.neighbour[pf.orig] : mesh.owner[pf.orig];
            m.owner.push_back(newCell[ownerCell]);
        }
        for (label f = 0; f < nIntP; ++f) m.neighbour.push_back(newCell[mesh.neighbour[pm.faces[f].orig]]);
        for (std::size_t q = 0; q < ranges.size(); ++q) {
            Patch patch;
            io::PatchInfo info;
            if (q < nPatches) {
                patch = mesh.patches[q];
                if (q < extras.patches.size()) info = extras.patches[q];
                // A mapped patch's per-face offsets: this processor's faces
                // of it, in its order (OpenFOAM's mappedPatchBase writes
                // them with the decomposed patch).
                if (patch.mapping.offsetMode == "nonuniform" && info.dict.found("offsets") &&
                    patch.mapping.offsets.size() == static_cast<std::size_t>(mesh.patches[q].size)) {
                    std::vector<Vec3> mine;
                    std::string t = "nonuniform List<vector> \n" + std::to_string(ranges[q].second) + "\n(\n";
                    char buf[96];
                    for (label k = 0; k < ranges[q].second; ++k) {
                        const label f = pm.faces[static_cast<std::size_t>(ranges[q].first + k)].orig;
                        const Vec3 o = patch.mapping.offsets[static_cast<std::size_t>(f - mesh.patches[q].start)];
                        mine.push_back(o);
                        std::snprintf(buf, sizeof(buf), "(%.17g %.17g %.17g)\n", double(o.x), double(o.y), double(o.z));
                        t += buf;
                    }
                    t += ")\n";
                    info.dict.setText("offsets", t);
                    patch.mapping.offsets = std::move(mine);
                }
            } else {
                const auto& np = newPatches[q - nPatches];
                patch.name = np.name;
                patch.type = np.type;
                info.name = np.name;
                info.type = np.type;
                // (OpenFOAM 13 writes the word list with its type; OpenFOAM
                // 14 puts processor patches in no group.)
                if (io::foundationVersion() < 14)
                    info.dict.setText("inGroups",
                                      std::string(io::foundationDialect() ? "List<word> " : "") + "1(" + np.type + ")");
                info.dict.setText("matchTolerance", "0.0001");
                if (!io::foundationDialect()) {
                    // (OpenFOAM 13 writes no transform for processor
                    // patches, processorCyclic ones included.)
                    // processorCyclic: the referred cyclic's transform type.
                    std::string transform = "unknown";
                    if (np.refer >= 0 && static_cast<std::size_t>(np.refer) < extras.patches.size())
                        transform = extras.patches[np.refer].dict.getOrDefault<std::string>("transform", "unknown");
                    info.dict.setText("transform", transform);
                }
                info.dict.setText("myProcNo", std::to_string(p));
                info.dict.setText("neighbProcNo", std::to_string(np.nbr));
                if (np.refer >= 0) info.dict.setText("referPatch", mesh.patches[np.refer].name);
                if (np.type == "nonConformalProcessorCyclic") {
                    info.dict.setText("originalPatch", ncEntry(static_cast<std::size_t>(np.refer), "originalPatch"));
                    // The mesh itself too (the refined mesh of a decomposed
                    // run is split in memory), with a moving couple's flag.
                    const Patch& rp = mesh.patches[static_cast<std::size_t>(np.refer)];
                    patch.coupling.referPatch = rp.name;
                    patch.coupling.originalPatch = rp.coupling.originalPatch;
                    patch.coupling.neighbProcNo = static_cast<int>(np.nbr);
                    patch.coupling.stitchMoving = rp.coupling.stitchMoving;
                }
            }
            patch.start = ranges[q].first;
            patch.size = ranges[q].second;
            m.patches.push_back(patch);
            pm.extras.patches.push_back(info);
        }
        // Zones: members on this processor in the processor's own order
        // (decomposePar walks the processor's cells, faces and points; one
        // in several zones goes to each, in zone order).
        auto memberships = [](const std::vector<io::Zone>& zones, std::size_t n) {
            std::vector<std::vector<std::pair<label, label>>> m(n);
            for (std::size_t z = 0; z < zones.size(); ++z)
                for (std::size_t i = 0; i < zones[z].labels.size(); ++i)
                    m[static_cast<std::size_t>(zones[z].labels[i])].emplace_back(static_cast<label>(z),
                                                                                 static_cast<label>(i));
            return m;
        };
        {
            const auto in = memberships(extras.cellZones, static_cast<std::size_t>(mesh.nCells));
            for (const auto& z : extras.cellZones) pm.extras.cellZones.push_back({z.name, z.type, {}, {}});
            for (std::size_t i = 0; i < pm.cellAddr.size(); ++i)
                for (const auto& [z, k] : in[static_cast<std::size_t>(pm.cellAddr[i])]) {
                    (void)k;
                    pm.extras.cellZones[static_cast<std::size_t>(z)].labels.push_back(static_cast<label>(i));
                }
        }
        {
            const auto in = memberships(extras.faceZones, static_cast<std::size_t>(mesh.nFaces()));
            for (const auto& z : extras.faceZones) pm.extras.faceZones.push_back({z.name, z.type, {}, {}});
            std::vector<char> seen(static_cast<std::size_t>(mesh.nFaces()), 0);
            for (std::size_t i = 0; i < pm.faces.size(); ++i) {
                const label f = pm.faces[i].orig;
                // (A face appears once per processor; keep the first.)
                if (seen[static_cast<std::size_t>(f)]++) continue;
                for (const auto& [z, k] : in[static_cast<std::size_t>(f)]) {
                    const io::Zone& oz = extras.faceZones[static_cast<std::size_t>(z)];
                    io::Zone& nz = pm.extras.faceZones[static_cast<std::size_t>(z)];
                    const bool fl =
                        static_cast<std::size_t>(k) < oz.flipMap.size() && oz.flipMap[static_cast<std::size_t>(k)];
                    nz.labels.push_back(static_cast<label>(i));
                    nz.flipMap.push_back(pm.faces[i].flip ? !fl : fl);
                }
            }
        }
        {
            const auto in = memberships(extras.pointZones, static_cast<std::size_t>(mesh.nPoints()));
            for (const auto& z : extras.pointZones) pm.extras.pointZones.push_back({z.name, z.type, {}, {}});
            for (std::size_t i = 0; i < pm.pointAddr.size(); ++i)
                for (const auto& [z, k] : in[static_cast<std::size_t>(pm.pointAddr[i])]) {
                    (void)k;
                    pm.extras.pointZones[static_cast<std::size_t>(z)].labels.push_back(static_cast<label>(i));
                }
        }
    }
    if (ncPolyFaces) {
        // domainDecomposition::nonConformalProcFaceAddressingBf: the couple
        // faces in the owner patch's order, each to the patch of the
        // processor pair it joins on both sides; error faces to their
        // processor.
        std::vector<label> local(static_cast<std::size_t>(mesh.nFaces()), -1);
        for (int p = 0; p < nProcs; ++p) {
            ProcMesh& pm = out[p];
            for (std::size_t i = 0; i < pm.faces.size(); ++i)
                if (pm.faces[i].orig >= nInt && pm.patchAddr.size() && pm.faces[i].otherCell < 0)
                    local[pm.faces[i].orig] = static_cast<label>(i);
            pm.ncFaces.assign(pm.mesh.patches.size(), {});
            pm.ncPolyFaces.assign(pm.mesh.patches.size(), {});
            pm.ncAcross.assign(pm.mesh.patches.size(), {});
            pm.ncProcOffsets.assign(pm.mesh.patches.size(), {});
        }
        auto procPatch = [&](label p, label nbr, label q) -> label {
            const ProcMesh& pm = out[p];
            if (p == nbr) return q;
            for (std::size_t k = nPatches; k < pm.mesh.patches.size(); ++k)
                if (pm.referPatch[k] == q && pm.extras.patches[k].dict.get<label>("neighbProcNo") == nbr)
                    return static_cast<label>(k);
            throw std::runtime_error("no processor interface for patch " + mesh.patches[q].name);
        };
        auto faces = [&](std::size_t q) -> const std::vector<label>& {
            if (q >= ncPolyFaces->size()) throw std::runtime_error("no poly faces for " + mesh.patches[q].name);
            return (*ncPolyFaces)[q];
        };
        auto add = [&](label p, label patch, label k, label f, label across) {
            ProcMesh& pm = out[p];
            if (local[f] < 0) throw std::runtime_error("non-conformal poly face " + std::to_string(f) + " not found");
            pm.ncFaces[patch].push_back(k);
            pm.ncPolyFaces[patch].push_back(local[f]);
            if (pm.referPatch[patch] >= 0) pm.ncAcross[patch].push_back(across);
        };
        for (std::size_t q = 0; q < nPatches; ++q) {
            const std::string t = ncType(q);
            if (t == "nonConformalCyclic") {
                const label nq = ncPartner[q];
                if (static_cast<label>(q) > nq) continue;
                const auto& own = faces(q);
                const auto& nbr = faces(static_cast<std::size_t>(nq));
                if (own.size() != nbr.size())
                    throw std::runtime_error("patches " + mesh.patches[q].name + " and " + mesh.patches[nq].name +
                                             ": different numbers of poly faces");
                for (std::size_t k = 0; k < own.size(); ++k) {
                    const label f = own[k], g = nbr[k];
                    const label a = cellProc[mesh.owner[f]], b = cellProc[mesh.owner[g]];
                    add(a, procPatch(a, b, static_cast<label>(q)), static_cast<label>(k), f, mesh.owner[g]);
                    add(b, procPatch(b, a, nq), static_cast<label>(k), g, mesh.owner[f]);
                }
            } else if (t == "nonConformalMappedWall") {
                // domainDecomposition::decomposeNonConformalMappedWallAddressing:
                // on each processor, the faces in blocks by the neighbour
                // region's processor, each block in the complete patch's order.
                const auto& v = faces(q);
                const auto& nbrProc = (*mappedNbrProc)[q];
                std::vector<std::vector<std::vector<label>>> blocks(
                    static_cast<std::size_t>(nProcs),
                    std::vector<std::vector<label>>(static_cast<std::size_t>(nProcs)));
                for (std::size_t k = 0; k < v.size(); ++k)
                    blocks[static_cast<std::size_t>(cellProc[mesh.owner[v[k]]])][static_cast<std::size_t>(nbrProc[k])]
                        .push_back(static_cast<label>(k));
                for (int p = 0; p < nProcs; ++p) {
                    auto& offsets = out[p].ncProcOffsets[q];
                    for (const auto& b : blocks[static_cast<std::size_t>(p)]) {
                        offsets.push_back(static_cast<label>(out[p].ncFaces[q].size()));
                        for (const label k : b) add(p, static_cast<label>(q), k, v[static_cast<std::size_t>(k)], -1);
                    }
                }
            } else if (t == "nonConformalError") {
                const auto& v = faces(q);
                for (std::size_t k = 0; k < v.size(); ++k)
                    add(cellProc[mesh.owner[v[k]]], static_cast<label>(q), static_cast<label>(k), v[k], -1);
            } else if (t.rfind("nonConformal", 0) == 0) {
                io::refuse("decomposePar", "non-conformal patch type " + t + " (patch " + mesh.patches[q].name + ")");
            }
        }
    }
    return out;
}

// (declared in snappy_parallel.hpp) The divisions, order and rotated cell
// centres a geometric method (simple, hierarchical) works on, and simple's
// weighted split (simpleGeomDecomp::decomposeOneProc with weights).
namespace snappy_par {
GeomSetup geomSetup(const io::Dictionary& dict, const std::string& method, const std::vector<Vec3>& centres,
                    int nProcs) {
    const io::Dictionary* c = methodCoeffs(dict, method);
    if (!c) throw std::runtime_error(dict.path() + ": " + method + " needs " + method + "Coeffs { n (nx ny nz); }");
    GeomSetup g;
    g.n = readN(*c, nProcs, method);
    g.order = c->getOrDefault<std::string>("order", "xyz");
    if (g.order.size() != 3 || !std::is_permutation(g.order.begin(), g.order.end(), std::string("xyz").begin()))
        throw std::runtime_error(c->path() + "/order: " + g.order + " (a permutation of xyz)");
    g.points = rotated(centres, c->getOrDefault<double>("delta", 0.001));
    return g;
}
std::vector<label> simpleWeightedSplit(const std::vector<std::array<double, 3>>& pts, const std::vector<double>& w,
                                       const std::array<label, 3>& n) {
    return simpleWeighted(pts, w, n);
}
std::vector<label> scotchGraphMap(const io::Dictionary& dict, int nProcs, std::vector<long long>&& xadj,
                                  std::vector<long long>&& adj, const std::vector<double>& weights) {
#ifdef VELA_HAVE_SCOTCH
    // (the 64-bit lists released as soon as Scotch's copies exist: the
    // master holds the whole graph)
    if (adj.size() > static_cast<std::size_t>(std::numeric_limits<SCOTCH_Num>::max()))
        io::refuse("snappyHexMesh", "-parallel scotch balancing of a cell graph larger than Scotch's labels");
    const std::vector<SCOTCH_Num> x(xadj.begin(), xadj.end());
    xadj = {};
    const std::vector<SCOTCH_Num> a(adj.begin(), adj.end());
    adj = {};
    return scotchMap2412(dict, nProcs, x, a, weights);
#else
    (void)dict, (void)nProcs, (void)xadj, (void)adj, (void)weights;
    io::refuse("snappyHexMesh", "method scotch needs VelaCFD built with Scotch");
#endif
}
}  // namespace snappy_par

void setDecomposeMeshInstance2412(const std::string& instance) { decomposeMeshInstance2412 = instance; }

}  // namespace vela::utilities
