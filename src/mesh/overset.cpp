// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// inverseDistance overset stencil (the algorithm of OpenFOAM v1912's
// cellCellStencils::inverseDistance, re-implemented for serial meshes):
//
//  1. Voxelise the boundary of each zone: voxels touched by a wall-like
//     (non-constraint) patch face are PATCH, voxels touched by an overset
//     patch face OVERSET (written after, so they win).
//  2. Cells of one zone whose bounding box touches a PATCH voxel of another
//     zone become holes.
//  3. Donors: the cell of another zone holding the cell centre (found with a
//     face-cell wave, as OpenFOAM's waveMethod), not a hole; the zone
//     nearest in zone number wins, ties to the higher zone.
//  4. Cells next to an overset patch are interpolated (hole if no donor);
//     cells that were holes at the last update and are calculated now are
//     interpolated (hole without a donor).
//  5. Flood fill: regions bounded by holes that reach no wall-like patch (not
//     even through the donors of their overset cells) become holes.
//  6. Front walk: cells next to holes and overset patches are interpolated
//     (or holes without a donor, which moves the front on).
//  7. Stencil: the donor and its face neighbours that are not holes, with
//     inverse-distance weights from the acceptor centre.

#include "vela/mesh/overset.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/host_parallel.hpp"

namespace vela::overset {

namespace {

constexpr unsigned char kOther = 0;
constexpr unsigned char kPatch = 1;
constexpr unsigned char kOverset = 2;

constexpr scalar kGreat = 1e15;     // OpenFOAM GREAT (double)
constexpr double kOfSmall = 1e-15;  // OpenFOAM SMALL (double)
constexpr double kOfVSmall = 1e-300;
constexpr double kRootVSmall = 1e-150;

// OpenFOAM's leastSquares cellCellStencil weights (an inverseDistance
// stencil with implicit least-squares weights): d_j = donor_j - sample,
// w_j = 1/|d_j|^2, A_j = w_j d_j, W = sum w_j, dw = sum A_j; with
// P = pinv(A^T A) (singular values <= SMALL*max and < VSMALL dropped, as
// v1912's SVD and inv) and B = P A^T: W -= sum_ij B_ij w_j dw_i and
// weight_j = (w_j - sum_i B_ij w_j dw_i)/W. A donor at the sample, or
// |W| < SMALL*(sum w_j), gives the first donor weight 1.
std::vector<double> leastSquaresWeights(const Vec3& sample, const std::vector<Vec3>& donors) {
    constexpr double small = 1e-15, vsmall = 1e-300;
    const std::size_t n = donors.size();
    std::vector<double> weights(n, 0.0);
    std::vector<std::array<double, 3>> wd(n);
    std::vector<double> lw(n);
    double W = 0;
    std::array<double, 3> dw{0, 0, 0};
    bool shortC = n == 0;
    for (std::size_t j = 0; j < n && !shortC; ++j) {
        const std::array<double, 3> d{double(donors[j].x - sample.x), double(donors[j].y - sample.y),
                                      double(donors[j].z - sample.z)};
        const double m2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        if (std::sqrt(m2) < kRootVSmall) {
            shortC = true;
            break;
        }
        lw[j] = 1.0 / m2;
        for (int k = 0; k < 3; ++k) {
            wd[j][k] = lw[j] * d[k];
            dw[k] += wd[j][k];
        }
        W += lw[j];
    }
    if (!shortC) {
        // M = A^T A, then its eigen-decomposition by Jacobi rotations (the
        // SVD of a symmetric positive semi-definite matrix).
        double M[3][3] = {};
        for (std::size_t j = 0; j < n; ++j)
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) M[a][b] += wd[j][a] * wd[j][b];
        double V[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        for (int sweep = 0; sweep < 100; ++sweep) {
            const double off = std::fabs(M[0][1]) + std::fabs(M[0][2]) + std::fabs(M[1][2]);
            if (off == 0) break;
            for (int p = 0; p < 2; ++p) {
                for (int q = p + 1; q < 3; ++q) {
                    if (M[p][q] == 0) continue;
                    const double theta = (M[q][q] - M[p][p]) / (2 * M[p][q]);
                    const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                    const double c = 1 / std::sqrt(t * t + 1), sn = t * c;
                    for (int k = 0; k < 3; ++k) {
                        const double mkp = M[k][p], mkq = M[k][q];
                        M[k][p] = c * mkp - sn * mkq;
                        M[k][q] = sn * mkp + c * mkq;
                    }
                    for (int k = 0; k < 3; ++k) {
                        const double mpk = M[p][k], mqk = M[q][k];
                        M[p][k] = c * mpk - sn * mqk;
                        M[q][k] = sn * mpk + c * mqk;
                    }
                    for (int k = 0; k < 3; ++k) {
                        const double vkp = V[k][p], vkq = V[k][q];
                        V[k][p] = c * vkp - sn * vkq;
                        V[k][q] = sn * vkp + c * vkq;
                    }
                }
            }
        }
        double S[3] = {M[0][0], M[1][1], M[2][2]};
        const double sMax = std::max({S[0], S[1], S[2]});
        double Sinv[3];
        for (int k = 0; k < 3; ++k) {
            if (S[k] <= small * sMax) S[k] = 0;
            Sinv[k] = std::fabs(S[k]) < vsmall ? 0.0 : 1.0 / S[k];
        }
        double P[3][3] = {};
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                for (int k = 0; k < 3; ++k) P[a][b] += V[a][k] * Sinv[k] * V[b][k];
        // B = P A^T (3 x n).
        std::vector<std::array<double, 3>> B(n);
        for (std::size_t j = 0; j < n; ++j)
            for (int i = 0; i < 3; ++i) B[j][i] = P[i][0] * wd[j][0] + P[i][1] * wd[j][1] + P[i][2] * wd[j][2];
        const double saveDiag = W;
        for (int i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < n; ++j) W -= B[j][i] * lw[j] * dw[i];
        if (std::fabs(W) < small * std::fabs(saveDiag)) {
            shortC = true;
        } else {
            for (std::size_t j = 0; j < n; ++j)
                weights[j] = (lw[j] - B[j][0] * lw[j] * dw[0] - B[j][1] * lw[j] * dw[1] - B[j][2] * lw[j] * dw[2]) / W;
        }
    }
    if (shortC && n > 0) {
        std::fill(weights.begin(), weights.end(), 0.0);
        weights[0] = 1;
    }
    return weights;
}

struct Box {
    Vec3 min{kGreat, kGreat, kGreat};
    Vec3 max{-kGreat, -kGreat, -kGreat};
    void add(const Vec3& p) {
        min = Vec3{std::min(min.x, p.x), std::min(min.y, p.y), std::min(min.z, p.z)};
        max = Vec3{std::max(max.x, p.x), std::max(max.y, p.y), std::max(max.z, p.z)};
    }
    Vec3 span() const { return max - min; }
    bool overlaps(const Box& b) const {
        return b.max.x >= min.x && b.min.x <= max.x && b.max.y >= min.y && b.min.y <= max.y && b.max.z >= min.z &&
               b.min.z <= max.z;
    }
};

scalar cmpt(const Vec3& v, int i) { return i == 0 ? v.x : (i == 1 ? v.y : v.z); }

using Divs = std::array<label, 3>;

label voxelIndex(const Divs& n, label i, label j, label k) { return (i * n[1] + j) * n[2] + k; }

// Voxel of pt. inverseDistance: floor(rel/span*n); trackingInverseDistance
// (voxelMeshSearch): floor(rel/(span/n)), which rounds differently at
// voxel faces.
std::array<label, 3> index3(const Box& bb, const Divs& n, const Vec3& pt, bool tracking) {
    const Vec3 d = bb.span();
    const Vec3 rel = pt - bb.min;
    std::array<label, 3> ijk{};
    for (int c = 0; c < 3; ++c) {
        const scalar nc = static_cast<scalar>(n[c]);
        ijk[c] = static_cast<label>(tracking ? std::floor(cmpt(rel, c) / (cmpt(d, c) / nc))
                                             : std::floor(cmpt(rel, c) / cmpt(d, c) * nc));
    }
    return ijk;
}

// Voxel range of subBb inside bb; false if it misses (inverseDistance
// rejects lo > nDivs, voxelMeshSearch lo >= nDivs).
bool voxelRange(const Box& bb, const Divs& n, const Box& subBb, std::array<label, 3>& lo, std::array<label, 3>& hi,
                bool tracking) {
    lo = index3(bb, n, subBb.min, tracking);
    hi = index3(bb, n, subBb.max, tracking);
    for (int c = 0; c < 3; ++c) {
        if (hi[c] < 0 || (tracking ? lo[c] >= n[c] : lo[c] > n[c])) return false;
    }
    for (int c = 0; c < 3; ++c) {
        lo[c] = std::max<label>(0, lo[c]);
        hi[c] = std::min<label>(n[c] - 1, hi[c]);
    }
    return true;
}

void fillVoxels(std::vector<unsigned char>& v, const Box& bb, const Divs& n, const Box& subBb, unsigned char val,
                bool tracking) {
    std::array<label, 3> lo{}, hi{};
    if (!voxelRange(bb, n, subBb, lo, hi, tracking)) return;
    for (label i = lo[0]; i <= hi[0]; ++i)
        for (label j = lo[1]; j <= hi[1]; ++j)
            for (label k = lo[2]; k <= hi[2]; ++k) v[static_cast<std::size_t>(voxelIndex(n, i, j, k))] = val;
}

bool overlapsPatchVoxel(const std::vector<unsigned char>& v, const Box& bb, const Divs& n, const Box& subBb,
                        bool tracking) {
    std::array<label, 3> lo{}, hi{};
    if (!voxelRange(bb, n, subBb, lo, hi, tracking)) return false;
    for (label i = lo[0]; i <= hi[0]; ++i)
        for (label j = lo[1]; j <= hi[1]; ++j)
            for (label k = lo[2]; k <= hi[2]; ++k)
                if (v[static_cast<std::size_t>(voxelIndex(n, i, j, k))] == kPatch) return true;
    return false;
}

// Mesh connectivity in OpenFOAM's order.
struct Topology {
    std::vector<label> cellFaceOffsets, cellFaces;  // cells(): owned faces, then neighboured
    std::vector<label> facePatch;                   // per boundary face (f - nInternal)
};

Topology buildTopology(const PolyMesh& m) {
    Topology t;
    const label nc = m.nCells, nf = m.nFaces(), ni = m.nInternalFaces();
    std::vector<label> cnt(static_cast<std::size_t>(nc) + 1, 0);
    for (label f = 0; f < nf; ++f) ++cnt[static_cast<std::size_t>(m.owner[f]) + 1];
    for (label f = 0; f < ni; ++f) ++cnt[static_cast<std::size_t>(m.neighbour[f]) + 1];
    for (label c = 0; c < nc; ++c) cnt[c + 1] += cnt[c];
    t.cellFaceOffsets = cnt;
    t.cellFaces.assign(static_cast<std::size_t>(cnt[nc]), -1);
    std::vector<label> fill(cnt.begin(), cnt.end() - 1);
    for (label f = 0; f < nf; ++f) t.cellFaces[fill[m.owner[f]]++] = f;
    for (label f = 0; f < ni; ++f) t.cellFaces[fill[m.neighbour[f]]++] = f;
    t.facePatch.assign(static_cast<std::size_t>(nf - ni), -1);
    for (label p = 0; p < static_cast<label>(m.patches.size()); ++p) {
        const Patch& pp = m.patches[p];
        for (label i = 0; i < pp.size; ++i) t.facePatch[pp.start + i - ni] = p;
    }
    return t;
}

Box cellBox(const PolyMesh& m, const Topology& t, label c) {
    Box b;
    for (label k = t.cellFaceOffsets[c]; k < t.cellFaceOffsets[c + 1]; ++k) {
        const label f = t.cellFaces[k];
        const label* fv = m.face(f);
        for (label i = 0; i < m.faceSize(f); ++i) b.add(m.points[fv[i]]);
    }
    return b;
}

Box faceBox(const PolyMesh& m, label f) {
    Box b;
    const label* fv = m.face(f);
    for (label i = 0; i < m.faceSize(f); ++i) b.add(m.points[fv[i]]);
    return b;
}

Vec3 triAreaNormal(const Vec3& a, const Vec3& b, const Vec3& c) { return scalar(0.5) * cross(b - a, c - a); }

bool outsidePlane(const Vec3& pt, const Vec3& base, Vec3 n) {
    n = n / (mag(n) + kOfVSmall);
    return dot(pt - base, n) > kOfSmall;
}

// One zone as OpenFOAM's fvMeshSubset sees it (cells in increasing order,
// internal faces in mesh order, then boundary faces, then the faces exposed
// to other zones).
struct ZoneMesh {
    std::vector<label> cells;                          // zone cells (mesh numbering)
    std::vector<label> local;                          // mesh cell -> zone cell, -1 outside
    std::vector<label> faceOffsets, faces;             // cells() of the subset mesh (mesh face labels)
    std::vector<label> cellCellOffsets, cellCells;     // cellCells() of the subset mesh (mesh labels)
    std::vector<label> faceOwner, faceNeighbour;       // per mesh face: subset owner/neighbour (mesh labels) or -1
};

ZoneMesh buildZone(const PolyMesh& m, const std::vector<label>& zoneID, label z) {
    ZoneMesh zm;
    const label nc = m.nCells, nf = m.nFaces(), ni = m.nInternalFaces();
    zm.local.assign(static_cast<std::size_t>(nc), -1);
    for (label c = 0; c < nc; ++c) {
        if (zoneID[c] == z) {
            zm.local[c] = static_cast<label>(zm.cells.size());
            zm.cells.push_back(c);
        }
    }
    const label n = static_cast<label>(zm.cells.size());
    zm.faceOwner.assign(static_cast<std::size_t>(nf), -1);
    zm.faceNeighbour.assign(static_cast<std::size_t>(nf), -1);
    std::vector<std::vector<label>> cf(static_cast<std::size_t>(n)), cc(static_cast<std::size_t>(n));
    std::vector<label> internal, exposed;
    for (label f = 0; f < ni; ++f) {
        const bool io = zm.local[m.owner[f]] >= 0, in = zm.local[m.neighbour[f]] >= 0;
        if (io && in) {
            internal.push_back(f);
            zm.faceOwner[f] = m.owner[f];
            zm.faceNeighbour[f] = m.neighbour[f];
        } else if (io || in) {
            exposed.push_back(f);
            zm.faceOwner[f] = io ? m.owner[f] : m.neighbour[f];
        }
    }
    for (label f : internal) cf[zm.local[m.owner[f]]].push_back(f);
    for (label f = ni; f < nf; ++f) {
        if (zm.local[m.owner[f]] >= 0) {
            cf[zm.local[m.owner[f]]].push_back(f);
            zm.faceOwner[f] = m.owner[f];
        }
    }
    for (label f : exposed) cf[zm.local[zm.faceOwner[f]]].push_back(f);
    for (label f : internal) cf[zm.local[m.neighbour[f]]].push_back(f);
    for (label f : internal) {
        cc[zm.local[m.owner[f]]].push_back(m.neighbour[f]);
        cc[zm.local[m.neighbour[f]]].push_back(m.owner[f]);
    }
    zm.faceOffsets.push_back(0);
    zm.cellCellOffsets.push_back(0);
    for (label i = 0; i < n; ++i) {
        zm.faces.insert(zm.faces.end(), cf[i].begin(), cf[i].end());
        zm.faceOffsets.push_back(static_cast<label>(zm.faces.size()));
        zm.cellCells.insert(zm.cellCells.end(), cc[i].begin(), cc[i].end());
        zm.cellCellOffsets.push_back(static_cast<label>(zm.cellCells.size()));
    }
    return zm;
}

// polyMeshTetDecomposition::minQuality: the smallest tetrahedron quality
// (signed volume over that of the regular tet with the same circumradius)
// of the fan of face s (point labels in the subset mesh's order) from base
// index b, seen from the cell centre cC on the owner side (or not).
scalar minTetQuality(const PolyMesh& m, const std::vector<label>& s, const Vec3& cC, bool isOwner, label b) {
    const label n = static_cast<label>(s.size());
    const Vec3 base = m.points[s[b]];
    scalar q = scalar(1e300);
    for (label tp = 1; tp < n - 1; ++tp) {
        const label i = (tp + b) % n, j = (i + 1) % n;
        const Vec3 pA = m.points[isOwner ? s[i] : s[j]];
        const Vec3 pB = m.points[isOwner ? s[j] : s[i]];
        // tetrahedron(cC, base, pA, pB)
        const Vec3 a = base - cC, bb = pA - cC, c = pB - cC;
        const scalar vol = (scalar(1) / scalar(6)) * dot(cross(a, bb), c);
        const scalar lambda = magSqr(c) - dot(a, c);
        const scalar mu = magSqr(bb) - dot(a, bb);
        const Vec3 ba = cross(bb, a), ca = cross(c, a);
        const Vec3 num = lambda * ba - mu * ca;
        const scalar denom = dot(c, ba);
        const scalar r = std::abs(denom) < kRootVSmall ? scalar(1e15) : mag(scalar(0.5) * (a + num / denom));
        const scalar rr = std::min(r, scalar(1e15));
        const scalar qual = vol / (scalar(8.0 / (9.0 * std::sqrt(3.0))) * rr * rr * rr + scalar(kRootVSmall));
        if (qual < q) q = qual;
    }
    return q;
}

// polyMesh::tetBasePtIs() of a zone's subset mesh, as the point label of
// each face's base point (computed on first use). The subset mesh keeps
// internal and boundary faces as they are and turns exposed faces whose
// owner is outside the zone (reversed: s[0] = f[0], s[i] = f[n - i]).
// Internal faces: first base whose fans are good from both cells
// (findSharedBasePoint); the rest from the zone cell (findBasePoint); none
// good: index 0. The overset and other patches are not coupled.
struct TetBasePoints {
    const PolyMesh* m;
    const MeshGeometry* g;
    const ZoneMesh* zm;
    std::vector<label> point;
    TetBasePoints(const PolyMesh& mesh, const MeshGeometry& geom, const ZoneMesh& z)
        : m(&mesh), g(&geom), zm(&z), point(static_cast<std::size_t>(mesh.nFaces()), -1) {}
    label operator()(label f) {
        label& bp = point[static_cast<std::size_t>(f)];
        if (bp >= 0) return bp;
        const label* fv = m->face(f);
        const label n = m->faceSize(f);
        std::vector<label> s(fv, fv + n);
        const label own = zm->faceOwner[f], nei = zm->faceNeighbour[f];
        if (own != m->owner[f])
            for (label i = 1; i < n; ++i) s[i] = fv[n - i];
        constexpr scalar tol = scalar(kOfSmall * kOfSmall);
        label b = -1;
        for (label k = 0; k < n && b < 0; ++k) {
            const scalar qo = minTetQuality(*m, s, g->cellCentres[own], true, k);
            const scalar q = nei >= 0 ? std::min(qo, minTetQuality(*m, s, g->cellCentres[nei], false, k)) : qo;
            if (q > tol) b = k;
        }
        bp = s[b < 0 ? 0 : b];
        return bp;
    }
};

// polyMesh::pointInCell(p, celli, CELL_TETS): the cell cut into tets (cell
// centre + the fan of each face from its tetBasePtIs point), in the subset
// mesh's face order of the cell.
bool pointInCell(const PolyMesh& m, const Topology& t, const MeshGeometry& g, TetBasePoints& basePts, label c,
                 const Vec3& p) {
    const Vec3 a = g.cellCentres[c];
    for (label k = t.cellFaceOffsets[c]; k < t.cellFaceOffsets[c + 1]; ++k) {
        const label f = t.cellFaces[k];
        const label* fv = m.face(f);
        const label n = m.faceSize(f);
        const bool own = m.owner[f] == c;
        const label bpt = basePts(f);
        label b = 0;
        while (fv[b] != bpt) ++b;
        for (label tp = 1; tp < n - 1; ++tp) {
            label i1 = (b + tp) % n, i2 = (i1 + 1) % n;
            if (!own) std::swap(i1, i2);
            const Vec3 bb = m.points[fv[b]], cc = m.points[fv[i1]], d = m.points[fv[i2]];
            if (outsidePlane(p, bb, triAreaNormal(bb, cc, d))) continue;
            if (outsidePlane(p, cc, triAreaNormal(a, d, cc))) continue;
            if (outsidePlane(p, bb, triAreaNormal(a, bb, d))) continue;
            if (outsidePlane(p, bb, triAreaNormal(a, cc, bb))) continue;
            return true;
        }
    }
    return false;
}

// waveMethod::calculate(src, tgt): for every src zone cell the tgt zone cell
// holding its centre (-1: none), by OpenFOAM's FaceCellWave walk (the result
// on centres that lie on a face shared by two tgt cells depends on it).
std::vector<label> waveDonors(const PolyMesh& m, const Topology& t, const MeshGeometry& g, const ZoneMesh& src,
                              const ZoneMesh& tgt, const std::vector<Box>& cellBoxes) {
    constexpr label unset = -2;
    const label ns = static_cast<label>(src.cells.size());
    std::vector<label> cellData(static_cast<std::size_t>(ns), unset);  // by src zone cell
    std::vector<label> faceData(static_cast<std::size_t>(m.nFaces()), unset);
    if (tgt.cells.empty()) return std::vector<label>(static_cast<std::size_t>(ns), -1);
    TetBasePoints basePts(m, g, tgt);

    // tgt cell tree bounding box (points of the tgt zone, slightly wider).
    Box tbb;
    std::vector<Box> boxes;
    boxes.reserve(tgt.cells.size());
    for (label c : tgt.cells) {
        Box b = cellBoxes[static_cast<std::size_t>(c)];
        b.add(g.cellCentres[c]);
        boxes.push_back(b);
        tbb.add(b.min);
        tbb.add(b.max);
    }
    {
        const scalar ext = scalar(1e-4) * mag(tbb.span()) + scalar(kRootVSmall);
        tbb.min = tbb.min - Vec3{ext, ext, ext};
        tbb.max = tbb.max + Vec3{ext, ext, ext};
    }
    // The first tgt cell (zone order) holding p. A uniform grid of bins
    // lists, in zone order, the cells whose box (a little wider than the
    // tolerance of pointInCell) meets the bin, so the first hit among p's
    // bin is the first hit of a scan over all tgt cells: only cells whose
    // box holds p can hold it. Built on the first search.
    const label nt = static_cast<label>(tgt.cells.size());
    std::array<label, 3> nBins{1, 1, 1};
    Vec3 binSize{1, 1, 1};
    std::vector<label> binOff, binCells;
    auto binOf = [&](const Vec3& p, int d) {
        const scalar x = (cmpt(p, d) - cmpt(tbb.min, d)) / cmpt(binSize, d);
        const label i = x > 0 ? static_cast<label>(x) : 0;
        return i < nBins[d] ? i : nBins[d] - 1;
    };
    auto buildBins = [&] {
        const Vec3 span = tbb.span();
        const scalar big = std::max(span.x, std::max(span.y, span.z));
        int nd = 0;
        for (int d = 0; d < 3; ++d)
            if (cmpt(span, d) > scalar(1e-3) * big) ++nd;
        // About two cells per bin, spread over the extended directions.
        const double per = std::pow(std::max(1.0, nt / 2.0), 1.0 / std::max(1, nd));
        for (int d = 0; d < 3; ++d) {
            const bool ext = cmpt(span, d) > scalar(1e-3) * big;
            nBins[d] = ext ? std::max<label>(1, std::min<label>(1024, static_cast<label>(per))) : 1;
        }
        binSize = Vec3{span.x / nBins[0], span.y / nBins[1], span.z / nBins[2]};
        for (int d = 0; d < 3; ++d)
            if (!(cmpt(binSize, d) > 0)) {
                nBins[d] = 1;
                if (d == 0) binSize.x = 1;
                if (d == 1) binSize.y = 1;
                if (d == 2) binSize.z = 1;
            }
        const scalar tol = scalar(1e-9) * big + scalar(1e-12);
        const label nb = nBins[0] * nBins[1] * nBins[2];
        std::vector<std::array<label, 6>> range(static_cast<std::size_t>(nt));
        binOff.assign(static_cast<std::size_t>(nb) + 1, 0);
        for (label i = 0; i < nt; ++i) {
            const Box& b = boxes[static_cast<std::size_t>(i)];
            auto& r = range[static_cast<std::size_t>(i)];
            for (int d = 0; d < 3; ++d) {
                const Vec3 lo{b.min.x - tol, b.min.y - tol, b.min.z - tol};
                const Vec3 hi{b.max.x + tol, b.max.y + tol, b.max.z + tol};
                r[d] = binOf(lo, d);
                r[3 + d] = binOf(hi, d);
            }
            for (label z = r[2]; z <= r[5]; ++z)
                for (label y = r[1]; y <= r[4]; ++y)
                    for (label x = r[0]; x <= r[3]; ++x)
                        ++binOff[static_cast<std::size_t>((z * nBins[1] + y) * nBins[0] + x) + 1];
        }
        for (label k = 0; k < nb; ++k) binOff[static_cast<std::size_t>(k) + 1] += binOff[static_cast<std::size_t>(k)];
        binCells.resize(static_cast<std::size_t>(binOff.back()));
        std::vector<label> fill(binOff.begin(), binOff.end() - 1);
        for (label i = 0; i < nt; ++i) {
            const auto& r = range[static_cast<std::size_t>(i)];
            for (label z = r[2]; z <= r[5]; ++z)
                for (label y = r[1]; y <= r[4]; ++y)
                    for (label x = r[0]; x <= r[3]; ++x)
                        binCells[static_cast<std::size_t>(
                            fill[static_cast<std::size_t>((z * nBins[1] + y) * nBins[0] + x)]++)] = i;
        }
    };
    auto findTgt = [&](const Vec3& p) -> label {
        if (binOff.empty()) buildBins();
        const label k = (binOf(p, 2) * nBins[1] + binOf(p, 1)) * nBins[0] + binOf(p, 0);
        for (label j = binOff[static_cast<std::size_t>(k)]; j < binOff[static_cast<std::size_t>(k) + 1]; ++j) {
            const label c = tgt.cells[static_cast<std::size_t>(binCells[static_cast<std::size_t>(j)])];
            if (pointInCell(m, t, g, basePts, c, p)) return c;
        }
        return -1;
    };
    auto updateCell = [&](label sc, label tgti) -> bool {
        const label li = src.local[sc];
        if (cellData[li] != unset) return false;
        const Vec3 p = g.cellCentres[sc];
        if (pointInCell(m, t, g, basePts, tgti, p)) {
            cellData[li] = tgti;
            return true;
        }
        const label lt = tgt.local[tgti];
        for (label k = tgt.cellCellOffsets[lt]; k < tgt.cellCellOffsets[lt + 1]; ++k) {
            const label nb = tgt.cellCells[k];
            if (pointInCell(m, t, g, basePts, nb, p)) {
                cellData[li] = nb;
                return true;
            }
        }
        return false;
    };

    std::vector<char> faceChanged(static_cast<std::size_t>(m.nFaces()), 0);
    std::vector<char> cellChanged(static_cast<std::size_t>(ns), 0);
    label start = 0;
    while (true) {
        std::vector<label> changedFaces;
        for (; start < ns; ++start) {
            if (cellData[start] != unset) continue;
            const Vec3 cc = g.cellCentres[src.cells[start]];
            const bool inBb = cc.x >= tbb.min.x && cc.x <= tbb.max.x && cc.y >= tbb.min.y && cc.y <= tbb.max.y &&
                              cc.z >= tbb.min.z && cc.z <= tbb.max.z;
            const label tc = inBb ? findTgt(cc) : -1;
            if (tc < 0) {
                cellData[start] = -1;
                continue;
            }
            const label f0 = src.faces[src.faceOffsets[start]];
            // FaceCellWave::setFaceInfo overwrites the face's information.
            faceData[f0] = tc;
            changedFaces.push_back(f0);
            faceChanged[f0] = 1;
            break;
        }
        if (changedFaces.empty()) break;
        const label seed = start;
        // FaceCellWave: faceToCell, then cellToFace, until nothing changes.
        while (true) {
            std::vector<label> changedCells;
            for (label f : changedFaces) {
                const label info = faceData[f];
                const label o = src.faceOwner[f];
                if (o >= 0 && cellData[src.local[o]] != info && updateCell(o, info)) {
                    if (!cellChanged[src.local[o]]) {
                        cellChanged[src.local[o]] = 1;
                        changedCells.push_back(o);
                    }
                }
                const label nb = src.faceNeighbour[f];
                if (nb >= 0 && cellData[src.local[nb]] != info && updateCell(nb, info)) {
                    if (!cellChanged[src.local[nb]]) {
                        cellChanged[src.local[nb]] = 1;
                        changedCells.push_back(nb);
                    }
                }
                faceChanged[f] = 0;
            }
            changedFaces.clear();
            if (changedCells.empty()) break;
            for (label c : changedCells) {
                const label lc = src.local[c];
                const label info = cellData[lc];
                for (label k = src.faceOffsets[lc]; k < src.faceOffsets[lc + 1]; ++k) {
                    const label f = src.faces[k];
                    if (faceData[f] != info && faceData[f] == unset) {
                        faceData[f] = info;
                        if (!faceChanged[f]) {
                            faceChanged[f] = 1;
                            changedFaces.push_back(f);
                        }
                    }
                }
                cellChanged[lc] = 0;
            }
            if (changedFaces.empty()) break;
        }
        // Guard (OpenFOAM would seed this cell again forever).
        if (cellData[seed] == unset) cellData[seed] = -1;
    }
    std::vector<label> out(static_cast<std::size_t>(ns));
    for (label i = 0; i < ns; ++i) out[i] = cellData[i];
    return out;
}

bool betterDonor(label destMesh, label currentDonorMesh, label newDonorMesh) {
    if (currentDonorMesh == -1) return true;
    const label cur = std::abs(currentDonorMesh - destMesh), nw = std::abs(newDonorMesh - destMesh);
    if (nw < cur) return true;
    return nw == cur && newDonorMesh > currentDonorMesh;
}

}  // namespace

label CellCellStencil::count(CellType ty) const {
    return static_cast<label>(std::count(cellTypes.begin(), cellTypes.end(), static_cast<label>(ty)));
}

bool constraintPatchType(const std::string& type) {
    static const char* const kTypes[] = {"empty",       "symmetry",          "symmetryPlane", "wedge",
                                         "cyclic",      "cyclicAMI",         "cyclicACMI",    "cyclicSlip",
                                         "processor",   "processorCyclic",   "cyclicPeriodicAMI",
                                         "nonuniformTransformCyclic"};
    for (const char* t : kTypes)
        if (type == t) return true;
    return false;
}

// The topology-only parts of inverseDistance (cell faces, zone subsets),
// kept between calls on the same topology and zones. The key is a copy of
// the topology itself, so any change (an AMR step, a rebuilt overset mesh)
// rebuilds them.
struct TopologyCache {
    std::vector<label> faceOffsets, faceVertices, owner, neighbour, zoneID;
    std::vector<std::pair<label, label>> patches;
    std::vector<std::string> patchTypes;
    label nCells = -1;
    Topology topology;
    std::vector<ZoneMesh> zones;

    bool matches(const PolyMesh& m, const std::vector<label>& z) const {
        if (nCells != m.nCells || patches.size() != m.patches.size()) return false;
        for (std::size_t i = 0; i < patches.size(); ++i) {
            const Patch& p = m.patches[i];
            if (patches[i] != std::pair<label, label>{p.start, p.size} || patchTypes[i] != p.type) return false;
        }
        return faceOffsets == m.faceOffsets && faceVertices == m.faceVertices && owner == m.owner &&
               neighbour == m.neighbour && zoneID == z;
    }
    void store(const PolyMesh& m, const std::vector<label>& z) {
        nCells = m.nCells;
        faceOffsets = m.faceOffsets;
        faceVertices = m.faceVertices;
        owner = m.owner;
        neighbour = m.neighbour;
        zoneID = z;
        patches.clear();
        patchTypes.clear();
        for (const Patch& p : m.patches) {
            patches.emplace_back(p.start, p.size);
            patchTypes.push_back(p.type);
        }
    }
};

CellCellStencil inverseDistance(const PolyMesh& m, const MeshGeometry& g, const std::vector<label>& zoneID,
                                const std::vector<label>& previousCellTypes, const InverseDistanceSettings& s) {
    const label nc = m.nCells, nf = m.nFaces(), ni = m.nInternalFaces();
    if (static_cast<label>(zoneID.size()) != nc) throw std::runtime_error("overset: zoneID has the wrong size");
    // One cache per thread (vela ensemble runs cases on separate threads).
    thread_local TopologyCache cache;
    if (!cache.matches(m, zoneID)) {
        cache.store(m, zoneID);
        cache.topology = buildTopology(m);
        label nz = 0;
        for (label z : zoneID) nz = std::max(nz, z + 1);
        cache.zones.assign(static_cast<std::size_t>(std::max<label>(nz, 0)), ZoneMesh{});
        hostParallelFor(nz, [&](label z) { cache.zones[static_cast<std::size_t>(z)] = buildZone(m, zoneID, z); });
    }
    const Topology& t = cache.topology;

    Box allBb;
    for (const Vec3& p : m.points) allBb.add(p);
    // trackingInverseDistance never sets inverseDistance's smallVec_ (it is
    // set in inverseDistance::update(), which tracking overrides): zero.
    const Vec3 smallVec = s.tracking ? Vec3{} : s.tolerance * allBb.span();

    CellCellStencil out;
    label nZones = 0;
    for (label z : zoneID) {
        if (z < 0) throw std::runtime_error("overset: negative zoneID");
        nZones = std::max(nZones, z + 1);
    }
    out.nZones = nZones;
    out.nCellsPerZone.assign(static_cast<std::size_t>(nZones), 0);
    for (label z : zoneID) ++out.nCellsPerZone[z];

    const std::vector<ZoneMesh>& zones = cache.zones;
    // Every cell's point box, used by all the searches below.
    std::vector<Box> cellBoxes(static_cast<std::size_t>(nc));
    hostParallelFor(nc, [&](label c) { cellBoxes[static_cast<std::size_t>(c)] = cellBox(m, t, c); });

    // Voxel boxes and divisions.
    std::vector<Box> patchBb(static_cast<std::size_t>(nZones));
    for (label z = 0; z < nZones; ++z) {
        Box b;
        if (s.hasSearchBox) {
            b.min = s.searchBoxMin;
            b.max = s.searchBoxMax;
        } else if (!zones[z].cells.empty()) {
            for (label c : zones[z].cells) {
                const Box& cb = cellBoxes[static_cast<std::size_t>(c)];
                b.add(cb.min);
                b.add(cb.max);
            }
            const scalar ext = scalar(1e-6) * mag(b.span());
            b.min = b.min - Vec3{ext, ext, ext};
            b.max = b.max + Vec3{ext, ext, ext};
        } else {
            b.min = allBb.min - scalar(2) * allBb.span();
            b.max = allBb.min - allBb.span();
            const scalar ext = scalar(1e-6) * mag(b.span());
            b.min = b.min - Vec3{ext, ext, ext};
            b.max = b.max + Vec3{ext, ext, ext};
        }
        patchBb[z] = b;
    }
    Divs divs{1, 1, 1};
    if (s.hasSearchBoxDivisions) {
        divs = s.searchBoxDivisions;
    } else {
        // geometricD: directions normal to empty patches are not solved.
        Vec3 emptyDir{};
        for (const Patch& p : m.patches) {
            if (p.type != "empty") continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const Vec3 a = g.faceAreas[f];
                emptyDir = emptyDir + Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
            }
        }
        const scalar me = mag(emptyDir);
        std::array<bool, 3> solved{true, true, true};
        if (me > 0) {
            for (int c = 0; c < 3; ++c) solved[c] = !(cmpt(emptyDir, c) / me > 1e-6);
        }
        const int nD = int(solved[0]) + int(solved[1]) + int(solved[2]);
        label nDivs = nD == 1 ? nc : (nD == 2 ? label(std::sqrt(scalar(nc))) : label(std::cbrt(scalar(nc))));
        for (int c = 0; c < 3; ++c) divs[c] = solved[c] ? nDivs : 1;
    }
    out.voxels = divs;
    const std::size_t nVox = static_cast<std::size_t>(divs[0]) * static_cast<std::size_t>(divs[1]) *
                             static_cast<std::size_t>(divs[2]);

    // 1. markBoundaries.
    std::vector<std::vector<unsigned char>> patchParts(static_cast<std::size_t>(nZones));
    std::vector<unsigned char> allPatchTypes(static_cast<std::size_t>(nc), kOther);
    for (label z = 0; z < nZones; ++z) {
        auto& vox = patchParts[z];
        vox.assign(nVox, kOther);
        const ZoneMesh& zm = zones[z];
        for (int pass = 0; pass < 2; ++pass) {
            for (const Patch& p : m.patches) {
                const bool overset = p.type == "overset";
                if (pass == 0 ? constraintPatchType(p.type) : !overset) continue;
                const unsigned char val = pass == 0 ? kPatch : kOverset;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    if (zm.local[m.owner[f]] < 0) continue;
                    allPatchTypes[m.owner[f]] = val;
                    Box fb = faceBox(m, f);
                    fb.min = fb.min - smallVec;
                    fb.max = fb.max + smallVec;
                    if (patchBb[z].overlaps(fb)) fillVoxels(vox, patchBb[z], divs, fb, val, s.tracking);
                }
            }
        }
    }

    // 2. markPatchesAsHoles.
    std::vector<label> cellTypes(static_cast<std::size_t>(nc), calculated);
    auto markHoles = [&](label srcI, label tgtI) {
        if (!patchBb[srcI].overlaps(patchBb[tgtI])) return;
        const std::vector<label>& tc = zones[tgtI].cells;
        hostParallelFor(static_cast<label>(tc.size()), [&](label i) {
            const label c = tc[static_cast<std::size_t>(i)];
            Box cb = cellBoxes[static_cast<std::size_t>(c)];
            cb.min = cb.min - smallVec;
            cb.max = cb.max + smallVec;
            if (overlapsPatchVoxel(patchParts[srcI], patchBb[srcI], divs, cb, s.tracking)) cellTypes[c] = hole;
        });
    };
    for (label a = 0; a < nZones - 1; ++a) {
        for (label b = a + 1; b < nZones; ++b) {
            markHoles(a, b);
            markHoles(b, a);
        }
    }

    // 3. markDonors.
    std::vector<label> donor(static_cast<std::size_t>(nc), -1), donorZone(static_cast<std::size_t>(nc), -1);
    auto markDonors = [&](label srcI, label tgtI) {
        const std::vector<label> tgtToSrc = waveDonors(m, t, g, zones[tgtI], zones[srcI], cellBoxes);
        const ZoneMesh& tz = zones[tgtI];
        for (std::size_t i = 0; i < tz.cells.size(); ++i) {
            const label sc = tgtToSrc[i];
            const label c = tz.cells[i];
            // v1912 skips hole donors; v2412 skips hole acceptors instead
            // (holes then reach the stencil, see porousDonors).
            if (sc == -1 || cellTypes[s.porousDonors ? c : sc] == hole) continue;
            if (betterDonor(tgtI, donorZone[c], srcI)) {
                donor[c] = sc;
                donorZone[c] = srcI;
            }
        }
    };
    for (label a = 0; a < nZones - 1; ++a) {
        for (label b = a + 1; b < nZones; ++b) {
            markDonors(b, a);
            markDonors(a, b);
        }
    }

    // 4. Overset patch cells; holes that became calculated.
    for (label c = 0; c < nc; ++c) {
        if (cellTypes[c] != hole && allPatchTypes[c] == kOverset) cellTypes[c] = donor[c] >= 0 ? interpolated : hole;
    }
    // Holes that became calculated: interpolated if they have a donor, else
    // holes again (v1912 here; v2412 after the front walk).
    auto holesBecomingCalculated = [&] {
        if (static_cast<label>(previousCellTypes.size()) != nc) return;
        for (label c = 0; c < nc; ++c) {
            if (cellTypes[c] == calculated && previousCellTypes[c] == hole) {
                if (donor[c] < 0) {
                    cellTypes[c] = hole;
                } else {
                    cellTypes[c] = interpolated;
                }
            }
        }
    };
    if (!s.porousDonors) holesBecomingCalculated();

    // 5. findHoles: regions split by faces between holes and non-holes.
    {
        std::vector<char> blocked(static_cast<std::size_t>(nf), 0);
        for (label f = 0; f < ni; ++f) {
            const bool ho = cellTypes[m.owner[f]] == hole, hn = cellTypes[m.neighbour[f]] == hole;
            if (ho != hn) blocked[f] = 1;
        }
        // Boundary faces: the neighbour value of a non-coupled face is the
        // owner's own, so none is blocked (coupled patches are refused).
        std::vector<label> region(static_cast<std::size_t>(nc), -1);
        label nRegions = 0;
        {
            std::vector<label> stack;
            for (label c0 = 0; c0 < nc; ++c0) {
                if (region[c0] >= 0) continue;
                region[c0] = nRegions;
                stack.push_back(c0);
                while (!stack.empty()) {
                    const label c = stack.back();
                    stack.pop_back();
                    for (label k = t.cellFaceOffsets[c]; k < t.cellFaceOffsets[c + 1]; ++k) {
                        const label f = t.cellFaces[k];
                        if (f >= ni || blocked[f]) continue;
                        const label o = m.owner[f] == c ? m.neighbour[f] : m.owner[f];
                        if (region[o] < 0) {
                            region[o] = nRegions;
                            stack.push_back(o);
                        }
                    }
                }
                ++nRegions;
            }
        }
        std::vector<label> regionType(static_cast<std::size_t>(nRegions), 0);
        for (label f = 0; f < ni; ++f) {
            if (!blocked[f]) continue;
            if (cellTypes[m.owner[f]] != hole && regionType[region[m.owner[f]]] == 0) regionType[region[m.owner[f]]] = 1;
            if (cellTypes[m.neighbour[f]] != hole && regionType[region[m.neighbour[f]]] == 0) {
                regionType[region[m.neighbour[f]]] = 1;
            }
        }
        for (const Patch& p : m.patches) {
            if (p.type == "overset" || constraintPatchType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label c = m.owner[f];
                if (cellTypes[c] != hole) regionType[region[c]] = 2;
            }
        }
        while (true) {
            const std::vector<label> cellRegionType = [&] {
                std::vector<label> r(static_cast<std::size_t>(nc));
                for (label c = 0; c < nc; ++c) r[c] = regionType[region[c]];
                return r;
            }();
            label nChanged = 0;
            for (const Patch& p : m.patches) {
                if (p.type != "overset") continue;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const label c = m.owner[f];
                    const label r = region[c];
                    if (regionType[r] != 2 && donor[c] >= 0 && cellRegionType[donor[c]] == 2) {
                        regionType[r] = 2;
                        ++nChanged;
                    }
                }
            }
            if (nChanged == 0) break;
        }
        for (label c = 0; c < nc; ++c) {
            if (regionType[region[c]] == 1 && cellTypes[c] != hole) cellTypes[c] = hole;
        }
    }

    // 5b. v2412 holeLayers/useLayer: grow the holes by useLayer - 1 layers.
    for (label layer = 1; layer < s.useLayer; ++layer) {
        std::vector<char> grow(static_cast<std::size_t>(nc), 0);
        for (label f = 0; f < ni; ++f) {
            const label o = m.owner[f], n = m.neighbour[f];
            if ((cellTypes[o] == hole) != (cellTypes[n] == hole)) grow[cellTypes[o] == hole ? n : o] = 1;
        }
        for (label c = 0; c < nc; ++c)
            if (grow[c]) cellTypes[c] = hole;
    }

    // v2412: the holes found so far lose their donors.
    if (s.porousDonors) {
        for (label c = 0; c < nc; ++c)
            if (cellTypes[c] == hole) donor[c] = -1;
    }

    // 6. walkFront.
    std::vector<scalar> weight(static_cast<std::size_t>(nc), 0);
    {
        std::vector<char> isFront(static_cast<std::size_t>(nf), 0);
        for (const Patch& p : m.patches) {
            if (p.type != "overset") continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                if (cellTypes[m.owner[f]] == interpolated) isFront[f] = 1;
            }
        }
        for (label f = 0; f < ni; ++f) {
            const bool ho = cellTypes[m.owner[f]] == hole, hn = cellTypes[m.neighbour[f]] == hole;
            if (ho != hn) isFront[f] = 1;
        }
        std::vector<scalar> fraction(static_cast<std::size_t>(nf), 0);
        for (label f = 0; f < nf; ++f)
            if (isFront[f]) fraction[f] = 1;
        auto anyFront = [&] { return std::any_of(isFront.begin(), isFront.end(), [](char x) { return x != 0; }); };
        while (anyFront()) {
            std::vector<char> newIsFront(static_cast<std::size_t>(nf), 0);
            std::vector<scalar> newFraction(fraction);
            auto seedCell = [&](label c, scalar wanted) {
                for (label k = t.cellFaceOffsets[c]; k < t.cellFaceOffsets[c + 1]; ++k) {
                    const label f = t.cellFaces[k];
                    if (newFraction[f] < wanted) {
                        newFraction[f] = wanted;
                        newIsFront[f] = 1;
                    }
                }
            };
            auto visit = [&](label c, scalar fr) {
                if (cellTypes[c] == hole || !(weight[c] < fr)) return;
                if (donor[c] >= 0) {
                    weight[c] = fr;
                    cellTypes[c] = interpolated;
                    seedCell(c, fr - s.layerRelax);
                } else {
                    weight[c] = 0;
                    cellTypes[c] = hole;
                    seedCell(c, 1);
                }
            };
            for (label f = 0; f < nf; ++f) {
                if (!isFront[f]) continue;
                visit(m.owner[f], fraction[f]);
                if (f < ni) visit(m.neighbour[f], fraction[f]);
            }
            isFront.swap(newIsFront);
            fraction.swap(newFraction);
        }
    }

    if (s.porousDonors) holesBecomingCalculated();

    // 6b. v2412: acceptors whose nearest donor is a hole (or interpolated,
    // without allowInterpolatedDonors) become porous; judged on the types
    // after the front walk.
    if (s.porousDonors) {
        const std::vector<label> walked = cellTypes;
        for (label c = 0; c < nc; ++c) {
            if (walked[c] != interpolated || donor[c] < 0) continue;
            const label dt = walked[donor[c]];
            if (dt == hole || (!s.allowInterpolatedDonors && dt == interpolated)) cellTypes[c] = porous;
        }
    }

    // 7. createStencil.
    out.stencilOffsets.assign(static_cast<std::size_t>(nc) + 1, 0);
    for (label c = 0; c < nc; ++c) {
        if (cellTypes[c] == interpolated) out.interpolationCells.push_back(c);
    }
    for (label c = 0; c < nc; ++c) {
        if (cellTypes[c] == interpolated) {
            if (donor[c] < 0) throw std::logic_error("overset: interpolated cell without a donor");
            const label d = donor[c];
            std::vector<label> st;
            std::vector<Vec3> pts;
            if (cellTypes[d] != hole) {
                st.push_back(d);
                pts.push_back(g.cellCentres[d]);
            }
            for (label k = t.cellFaceOffsets[d]; k < t.cellFaceOffsets[d + 1]; ++k) {
                const label f = t.cellFaces[k];
                if (f >= ni) continue;  // non-coupled boundary: the cell itself
                const label nb = m.owner[f] == d ? m.neighbour[f] : m.owner[f];
                if (cellTypes[nb] == hole) continue;
                if (std::find(st.begin(), st.end(), nb) != st.end()) continue;
                st.push_back(nb);
                pts.push_back(g.cellCentres[nb]);
            }
            const Vec3 sample = g.cellCentres[c];
            std::vector<scalar> w(st.size(), 0);
            if (s.method == "leastSquares") {
                const std::vector<double> lw = leastSquaresWeights(sample, pts);
                for (std::size_t i = 0; i < st.size(); ++i) w[i] = static_cast<scalar>(lw[i]);
                out.stencilCells.insert(out.stencilCells.end(), st.begin(), st.end());
                out.stencilWeights.insert(out.stencilWeights.end(), w.begin(), w.end());
                out.stencilOffsets[c + 1] = static_cast<label>(out.stencilCells.size());
                continue;
            }
            scalar sum = 0;
            bool exact = false;
            for (std::size_t i = 0; i < st.size(); ++i) {
                const scalar dd = mag(sample - pts[i]);
                if (dd > kRootVSmall) {
                    w[i] = 1 / dd;
                    sum += w[i];
                } else {
                    std::fill(w.begin(), w.end(), scalar(0));
                    w[i] = 1;
                    exact = true;
                    break;
                }
            }
            if (!exact) {
                for (scalar& x : w) x /= sum;
            }
            out.stencilCells.insert(out.stencilCells.end(), st.begin(), st.end());
            out.stencilWeights.insert(out.stencilWeights.end(), w.begin(), w.end());
        }
        out.stencilOffsets[c + 1] = static_cast<label>(out.stencilCells.size());
    }
    out.cellTypes = std::move(cellTypes);
    out.interpolationWeight = std::move(weight);
    return out;
}

}  // namespace vela::overset
