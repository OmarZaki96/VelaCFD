// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "vela/core/host_parallel.hpp"

namespace vela {

namespace {
constexpr scalar vSmall = std::numeric_limits<scalar>::min() * 1e3;
// OpenFOAM ROOTVSMALL (1e-150 in double; 1e-18 in single).
constexpr scalar rootVSmall = sizeof(scalar) == 8 ? scalar(1e-150) : scalar(1e-18);
constexpr scalar pi = 3.14159265358979323846;
}  // namespace

namespace {
bool& foundationGeometryFlag() {
    static bool on = false;
    return on;
}
}  // namespace

void setFoundationGeometry(bool on) { foundationGeometryFlag() = on; }
bool foundationGeometry() { return foundationGeometryFlag(); }

void faceCentreAndArea(const PolyMesh& mesh, label f, Vec3& centre, Vec3& area) {
    const label n = mesh.faceSize(f);
    const label* v = mesh.face(f);
    if (n == 3) {
        const Vec3 &a = mesh.points[v[0]], &b = mesh.points[v[1]], &c = mesh.points[v[2]];
        centre = (scalar(1) / scalar(3)) * (a + b + c);
        area = scalar(0.5) * cross(b - a, c - a);
        return;
    }
    Vec3 est = mesh.points[v[0]];
    for (label k = 1; k < n; ++k) est += mesh.points[v[k]];
    est /= scalar(n);

    if (foundationGeometryFlag()) {
        // OpenFOAM 13 face::areaAndCentre: the triangles' centres weighted
        // by their areas projected on the face normal (v1912: their
        // magnitudes); the same centre up to round-off.
        Vec3 sumA{};
        for (label k = 0; k < n; ++k) {
            const Vec3& p = mesh.points[v[k]];
            const Vec3& q = mesh.points[v[(k + 1) % n]];
            sumA += cross(q - p, est - p);
        }
        const scalar magA = mag(sumA);
        const Vec3 hat = magA > vSmall ? sumA / magA : Vec3{};
        scalar sumAn = 0;
        Vec3 sumAnc{};
        for (label k = 0; k < n; ++k) {
            const Vec3& p = mesh.points[v[k]];
            const Vec3& q = mesh.points[v[(k + 1) % n]];
            const Vec3 a = cross(q - p, est - p);
            const Vec3 c = p + q + est;
            const scalar an = dot(a, hat);
            sumAn += an;
            sumAnc += an * c;
        }
        area = scalar(0.5) * sumA;
        centre = sumAn > vSmall ? ((scalar(1) / scalar(3)) * sumAnc) / sumAn : est;
        return;
    }

    Vec3 sumN{}, sumAc{};
    scalar sumA = 0;
    for (label k = 0; k < n; ++k) {
        const Vec3& p = mesh.points[v[k]];
        const Vec3& q = mesh.points[v[(k + 1) % n]];
        const Vec3 c = p + q + est;
        const Vec3 nTri = cross(q - p, est - p);
        const scalar a = mag(nTri);
        sumN += nTri;
        sumA += a;
        sumAc += a * c;
    }
    if (sumA < rootVSmall) {
        centre = est;
        area = Vec3{};
    } else {
        centre = ((scalar(1) / scalar(3)) * sumAc) / sumA;
        area = scalar(0.5) * sumN;
    }
}

namespace {
// Volume swept by triangle (a, b, c) moving linearly to (A, B, C), with the
// arithmetic of OpenFOAM v1912 (bit for bit, so mesh fluxes agree to the
// last place): the prism between the two triangles split into three
// tetrahedra in two ways, the two sums averaged. (The swept volume is exact
// either way; only the round-off depends on the formula, and on meshes with
// rigidly moving layers that round-off decides the relative flux.)
scalar triangleSweptVolume(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& A, const Vec3& B, const Vec3& C) {
    const scalar s = dot(A - a, cross(b - a, c - a)) + dot(B - b, cross(c - b, A - b)) +
                     dot(c - C, cross(B - C, A - C)) + dot(A - a, cross(b - a, c - a)) +
                     dot(b - B, cross(A - B, C - B)) + dot(c - C, cross(b - C, A - C));
    return scalar(1.0 / 12.0) * s;
}

// The decomposition point of a face: the area-weighted centre of the
// triangles (point, next point, point average), as v1912 face::centre.
Vec3 decompositionCentre(const label* v, label n, const std::vector<Vec3>& p) {
    if (n == 3) return scalar(1.0 / 3.0) * (p[v[0]] + p[v[1]] + p[v[2]]);
    Vec3 mid{};
    for (label k = 0; k < n; ++k) mid += p[v[k]];
    mid /= scalar(n);
    if (foundationGeometryFlag()) {
        // OpenFOAM 13's face::centre: weights projected on the face normal
        // (they differ on the non-planar faces of a deforming mesh).
        Vec3 sumN{};
        for (label k = 0; k < n; ++k) {
            const Vec3& q = p[v[k]];
            const Vec3& r = p[v[(k + 1) % n]];
            sumN += cross(r - q, mid - q);
        }
        const scalar magN = mag(sumN);
        const Vec3 hat = magN > vSmall ? sumN / magN : Vec3{};
        scalar sumAn = 0;
        Vec3 sumAnc{};
        for (label k = 0; k < n; ++k) {
            const Vec3& q = p[v[k]];
            const Vec3& r = p[v[(k + 1) % n]];
            const scalar an = dot(cross(r - q, mid - q), hat);
            sumAn += an;
            sumAnc += an * (q + r + mid);
        }
        return sumAn > vSmall ? ((scalar(1) / scalar(3)) * sumAnc) / sumAn : mid;
    }
    scalar sumA = 0;
    Vec3 sumAc{};
    for (label k = 0; k < n; ++k) {
        const Vec3& q = p[v[k]];
        const Vec3& r = p[v[(k + 1) % n]];
        const Vec3 c3 = q + r + mid;
        const scalar a2 = mag(cross(q - mid, r - mid));
        sumA += a2;
        sumAc += a2 * c3;
    }
    return sumA > scalar(1e-300) ? sumAc / (scalar(3) * sumA) : mid;
}
}  // namespace

std::vector<scalar> faceSweptVolumes(const PolyMesh& mesh, const std::vector<Vec3>& oldPoints,
                                     const std::vector<Vec3>& newPoints) {
    const label nF = mesh.nFaces();
    std::vector<scalar> sv(static_cast<std::size_t>(nF), scalar(0));
    hostParallelFor(nF, [&](label f) {
        // Every face (triangles too) is split into triangles from its
        // centre to its edges, the centre last.
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        const Vec3 c0 = decompositionCentre(v, n, oldPoints);
        const Vec3 c1 = decompositionCentre(v, n, newPoints);
        scalar s = 0;
        for (label k = 0; k < n; ++k) {
            const label p = v[k], q = v[(k + 1) % n];
            s += triangleSweptVolume(c0, oldPoints[p], oldPoints[q], c1, newPoints[p], newPoints[q]);
        }
        sv[f] = s;
    });
    return sv;
}

MeshGeometry computeGeometry(const PolyMesh& mesh) {
    const label nF = mesh.nFaces();
    const label nC = mesh.nCells;
    MeshGeometry g;
    g.faceCentres.resize(nF);
    g.faceAreas.resize(nF);
    g.cellCentres.assign(nC, Vec3{});
    g.cellVolumes.assign(nC, 0);

    // Faces: triangles fanned around the vertex average, each weighted by
    // its area, and exact for triangles (OpenFOAM
    // primitiveMeshFaceCentresAndAreas). The operations and their order
    // follow OpenFOAM v1912 so that the geometry agrees to the last bit
    // (checked against its writeCellCentres/writeCellVolumes output):
    // gradients of nearly uniform fields are differences of these values,
    // and their round-off decides the TVD limiters where the field is flat.
    hostParallelFor(nF, [&](label f) { faceCentreAndArea(mesh, f, g.faceCentres[f], g.faceAreas[f]); });

    // cyclicACMI: each coupled face and its blockage duplicate share the
    // face area by the overlap fraction, before the cells are built (as
    // OpenFOAM's cyclicACMIPolyPatch does before its cell centres).
    for (const auto& [f, s] : acmiFaceScales(mesh, g)) g.faceAreas[f] *= s;

    // Cells: pyramids from each face to the face-centre average
    // (OpenFOAM primitiveMeshCellCentresAndVols). v1912 keeps the sign of
    // each pyramid: a pyramid turned inside out (a face that a moving mesh
    // has sheared past the face-centre average) counts negatively.
    std::vector<Vec3> cEst(nC, Vec3{});
    std::vector<label> nCellFaces(nC, 0);
    for (label f = 0; f < nF; ++f) {
        cEst[mesh.owner[f]] += g.faceCentres[f];
        ++nCellFaces[mesh.owner[f]];
    }
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        cEst[mesh.neighbour[f]] += g.faceCentres[f];
        ++nCellFaces[mesh.neighbour[f]];
    }
    for (label c = 0; c < nC; ++c) cEst[c] /= scalar(std::max<label>(nCellFaces[c], 1));

    // Each face's two pyramids (owner, neighbour) in parallel, then summed
    // into the cells in face order, as one loop over the faces would.
    const label nIF = mesh.nInternalFaces();
    std::vector<scalar> pyrO(static_cast<std::size_t>(nF)), pyrN(static_cast<std::size_t>(nIF));
    std::vector<Vec3> pcO(static_cast<std::size_t>(nF)), pcN(static_cast<std::size_t>(nIF));
    hostParallelFor(nF, [&](label f) {
        const Vec3& Cf = g.faceCentres[f];
        const label o = mesh.owner[f];
        pyrO[f] = dot(g.faceAreas[f], Cf - cEst[o]);
        pcO[f] = scalar(0.75) * Cf + scalar(0.25) * cEst[o];
        if (f < nIF) {
            const label n = mesh.neighbour[f];
            pyrN[f] = dot(g.faceAreas[f], cEst[n] - Cf);
            pcN[f] = scalar(0.75) * Cf + scalar(0.25) * cEst[n];
        }
    });
    for (label f = 0; f < nF; ++f) {
        const label o = mesh.owner[f];
        g.cellCentres[o] += pyrO[f] * pcO[f];
        g.cellVolumes[o] += pyrO[f];
    }
    for (label f = 0; f < nIF; ++f) {
        const label n = mesh.neighbour[f];
        g.cellCentres[n] += pyrN[f] * pcN[f];
        g.cellVolumes[n] += pyrN[f];
    }
    for (label c = 0; c < nC; ++c) {
        if (std::abs(g.cellVolumes[c]) > vSmall) {
            g.cellCentres[c] /= g.cellVolumes[c];
        } else {
            g.cellCentres[c] = cEst[c];
        }
        g.cellVolumes[c] *= scalar(1) / scalar(3);
    }
    return g;
}

MeshQuality checkMesh(const PolyMesh& mesh, const MeshGeometry& g) {
    MeshQuality q;
    const label nC = mesh.nCells;
    q.minVolume = std::numeric_limits<scalar>::max();
    for (label c = 0; c < nC; ++c) {
        q.minVolume = std::min(q.minVolume, g.cellVolumes[c]);
        q.maxVolume = std::max(q.maxVolume, g.cellVolumes[c]);
        q.totalVolume += g.cellVolumes[c];
    }

    // Non-orthogonality and skewness over internal faces.
    scalar sumNonOrth = 0;
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        const Vec3& Co = g.cellCentres[mesh.owner[f]];
        const Vec3& Cn = g.cellCentres[mesh.neighbour[f]];
        const Vec3 d = Cn - Co;
        const Vec3& Sf = g.faceAreas[f];
        const scalar cosTheta = dot(d, Sf) / (mag(d) * mag(Sf) + vSmall);
        const scalar deg = std::acos(std::clamp(cosTheta, scalar(-1), scalar(1))) * scalar(180) / pi;
        q.maxNonOrthogonality = std::max(q.maxNonOrthogonality, deg);
        sumNonOrth += deg;

        // Skewness: distance from the face centre to where the owner-neighbour
        // line crosses the face plane, relative to |d| (OpenFOAM's faceSkewness).
        const scalar dOwn = dot(Sf, g.faceCentres[f] - Co);
        const scalar dNei = dot(Sf, Cn - g.faceCentres[f]);
        const Vec3 xi = (dOwn * Cn + dNei * Co) / (dOwn + dNei + vSmall);
        q.maxSkewness = std::max(q.maxSkewness, mag(g.faceCentres[f] - xi) / (mag(d) + vSmall));
    }
    if (mesh.nInternalFaces() > 0) q.avgNonOrthogonality = sumNonOrth / scalar(mesh.nInternalFaces());

    // Openness: sum of outward area vectors should vanish for a closed cell.
    std::vector<Vec3> sumSf(nC, Vec3{});
    std::vector<scalar> sumMagSf(nC, 0);
    for (label f = 0; f < mesh.nFaces(); ++f) {
        sumSf[mesh.owner[f]] += g.faceAreas[f];
        sumMagSf[mesh.owner[f]] += mag(g.faceAreas[f]);
    }
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        sumSf[mesh.neighbour[f]] -= g.faceAreas[f];
        sumMagSf[mesh.neighbour[f]] += mag(g.faceAreas[f]);
    }
    for (label c = 0; c < nC; ++c) {
        q.maxCellOpenness = std::max(q.maxCellOpenness, mag(sumSf[c]) / (sumMagSf[c] + vSmall));
    }
    return q;
}

}  // namespace vela
