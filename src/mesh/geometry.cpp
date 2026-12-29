// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "vela/core/case_local.hpp"
#include "vela/core/host_parallel.hpp"
#include "vela/mesh/geometry_kernels.hpp"

namespace vela {

namespace {
using geom::vSmall;
constexpr scalar pi = 3.14159265358979323846;
}  // namespace

namespace {
CaseLocal<bool> foundationGeometryValue(false);  // per case (vela ensemble)
bool& foundationGeometryFlag() { return foundationGeometryValue.get(); }
}  // namespace

void setFoundationGeometry(bool on) { foundationGeometryFlag() = on; }
bool foundationGeometry() { return foundationGeometryFlag(); }

void faceCentreAndArea(const PolyMesh& mesh, label f, Vec3& centre, Vec3& area) {
    geom::faceCentreAndArea(mesh.face(f), mesh.faceSize(f), mesh.points.data(), foundationGeometryFlag(), centre, area);
}

namespace {
void faceCentreAndArea(const PolyMesh& mesh, const Vec3* points, label f, Vec3& centre, Vec3& area) {
    geom::faceCentreAndArea(mesh.face(f), mesh.faceSize(f), points, foundationGeometryFlag(), centre, area);
}
}  // namespace

std::vector<scalar> faceSweptVolumes(const PolyMesh& mesh, const std::vector<Vec3>& oldPoints,
                                     const std::vector<Vec3>& newPoints) {
    const label nF = mesh.nFaces();
    std::vector<scalar> sv(static_cast<std::size_t>(nF), scalar(0));
    hostParallelFor(nF, [&](label f) {
        sv[f] = geom::faceSweptVolume(mesh.face(f), mesh.faceSize(f), oldPoints.data(), newPoints.data(),
                                       foundationGeometryFlag());
    });
    return sv;
}

MeshGeometry computeGeometry(const PolyMesh& mesh) {
    MeshGeometry g = computePolyGeometry(mesh);
    stitchNonConformalCouples(mesh, g);
    // v2412 createAMIFaces: the split faces' areas (the cells above keep
    // the raw geometry of the copies, as v2412's fvGeometryScheme builds
    // them before cyclicAMIPolyPatch::restoreScaledGeometry).
    for (const Patch& p : mesh.patches) {
        const std::vector<Vec3>& a = p.coupling.amiFaceAreas;
        if (a.empty()) continue;
        if (static_cast<label>(a.size()) != p.size)
            throw std::logic_error("computeGeometry: patch " + p.name + ": split AMI face areas do not match");
        for (label i = 0; i < p.size; ++i) g.faceAreas[p.start + i] = a[i];
    }
    return g;
}

MeshGeometry computePolyGeometry(const PolyMesh& mesh) { return computePolyGeometry(mesh, mesh.points.data()); }

MeshGeometry computePolyGeometry(const PolyMesh& mesh, const Vec3* points) {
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
    hostParallelFor(nF, [&](label f) { faceCentreAndArea(mesh, points, f, g.faceCentres[f], g.faceAreas[f]); });

    // cyclicACMI: each coupled face and its blockage duplicate share the
    // face area by the overlap fraction, before the cells are built (as
    // OpenFOAM's cyclicACMIPolyPatch does before its cell centres).
    for (const auto& [f, s] : acmiFaceScales(mesh, g)) g.faceAreas[f] *= s;

    // Cells: pyramids from each face to the face-centre average
    // (OpenFOAM primitiveMeshCellCentresAndVols). v1912 keeps the sign of
    // each pyramid: a pyramid turned inside out (a face that a moving mesh
    // has sheared past the face-centre average) counts negatively.
    // Each cell's faces, owned ones first, each group in face order (the
    // order one loop over the owners, then one over the neighbours, adds
    // them in), so the cells can be summed on several threads.
    const label nIF = mesh.nInternalFaces();
    std::vector<std::size_t> cStart(static_cast<std::size_t>(nC) + 1, 0);
    for (label f = 0; f < nF; ++f) ++cStart[static_cast<std::size_t>(mesh.owner[f]) + 1];
    for (label f = 0; f < nIF; ++f) ++cStart[static_cast<std::size_t>(mesh.neighbour[f]) + 1];
    for (label c = 0; c < nC; ++c) cStart[c + 1] += cStart[c];
    std::vector<label> cFace(cStart[static_cast<std::size_t>(nC)]);  // f owned, -1 - f as neighbour
    {
        std::vector<std::size_t> fill(cStart.begin(), cStart.end() - 1);
        for (label f = 0; f < nF; ++f) cFace[fill[static_cast<std::size_t>(mesh.owner[f])]++] = f;
        for (label f = 0; f < nIF; ++f) cFace[fill[static_cast<std::size_t>(mesh.neighbour[f])]++] = -1 - f;
    }
    std::vector<Vec3> cEst(nC, Vec3{});
    hostParallelFor(nC, [&](label c) {
        Vec3 sum{};
        for (std::size_t i = cStart[c]; i < cStart[c + 1]; ++i) {
            const label e = cFace[i];
            sum += g.faceCentres[e >= 0 ? e : -1 - e];
        }
        cEst[c] = sum / scalar(std::max<label>(static_cast<label>(cStart[c + 1] - cStart[c]), 1));
    });

    // Each face's two pyramids (owner, neighbour) in parallel, then summed
    // into the cells in face order, as one loop over the faces would.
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
    hostParallelFor(nC, [&](label c) {
        Vec3 cc{};
        scalar v = 0;
        for (std::size_t i = cStart[c]; i < cStart[c + 1]; ++i) {
            const label e = cFace[i];
            if (e >= 0) {
                cc += pyrO[e] * pcO[e];
                v += pyrO[e];
            } else {
                cc += pyrN[-1 - e] * pcN[-1 - e];
                v += pyrN[-1 - e];
            }
        }
        if (std::abs(v) > vSmall) {
            cc /= v;
        } else {
            cc = cEst[c];
        }
        g.cellCentres[c] = cc;
        g.cellVolumes[c] = v * (scalar(1) / scalar(3));
    });
    return g;
}

MeshGeometry computeGeometry(const PolyMesh& mesh, const Vec3* points) {
    MeshGeometry g = computePolyGeometry(mesh, points);
    stitchNonConformalCouples(mesh, g);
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
