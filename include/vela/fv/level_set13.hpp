// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// OpenFOAM 13's levelSetFraction and levelSetAverage: the fraction of each
// cell (or boundary face) below/above a level set given at the cell (face)
// centres and the points, and the measure-weighted average of values given
// on either side. Cells are cut as OpenFOAM 13's tets (face triangles with
// the cell centre, OpenFOAM 13's tet base points), faces as the triangles
// about their centres, operation for operation as cutTriTet.

#include <utility>
#include <vector>

#include "vela/fv/foundation_waves.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"

namespace vela::fv::waves13 {

struct WaveMesh {
    const PolyMesh& mesh;
    const MeshGeometry* geo;                    // pointer: its owner may hand over another copy
    std::vector<label> base;                    // tet base points (cells only)
    std::vector<std::vector<label>> cellFaces;  // primitiveMesh::cells order
    std::vector<P3> points;

    // tets false: faces only (no tet decomposition).
    WaveMesh(const PolyMesh& m, const MeshGeometry& g, bool tets = true);

    // tetIndices::faceTriIs for every tet of cell c, in cellTetIndices order.
    template <class F>
    void forTets(label c, F&& fn) const {
        for (label f : cellFaces[static_cast<std::size_t>(c)]) {
            const label* fv = mesh.face(f);
            const label n = mesh.faceSize(f);
            const label b = base[static_cast<std::size_t>(f)];
            const bool own = mesh.owner[static_cast<std::size_t>(f)] == c;
            for (label t = 1; t < n - 1; ++t) {
                label fp = (t + b) % n;
                label op = fp == n - 1 ? 0 : fp + 1;
                if (!own) std::swap(fp, op);
                fn(fv[b], fv[fp], fv[op]);
            }
        }
    }
};

P3 toP(const Vec3& v);

// Cells: hc at the cell centres, hp at the points. `above`: the fraction
// where the level is positive (else negative).
std::vector<double> cellFraction(const WaveMesh& wm, const std::vector<double>& hc, const std::vector<double>& hp,
                                 bool above);
// Cells: average of pos* where the level is positive and neg* where it is
// negative.
std::vector<P3> cellAverage(const WaveMesh& wm, const std::vector<double>& hc, const std::vector<double>& hp,
                            const std::vector<P3>& posC, const std::vector<P3>& posP, const std::vector<P3>& negC,
                            const std::vector<P3>& negP);
// The same for the given cells only: hc[i] at the centre of cells[i], hp
// at the points (only those of these cells are read).
std::vector<double> cellFraction(const WaveMesh& wm, const std::vector<label>& cells, const std::vector<double>& hc,
                                 const std::vector<double>& hp, bool above);
std::vector<P3> cellAverage(const WaveMesh& wm, const std::vector<label>& cells, const std::vector<double>& hc,
                            const std::vector<double>& hp, const std::vector<P3>& posC, const std::vector<P3>& posP,
                            const std::vector<P3>& negC, const std::vector<P3>& negP);
// The faces of a patch (poly-mesh patch): hf at the face centres.
std::vector<double> faceFraction(const WaveMesh& wm, const Patch& pp, const std::vector<double>& hf,
                                 const std::vector<double>& hp, bool above);
std::vector<P3> faceAverage(const WaveMesh& wm, const Patch& pp, const std::vector<double>& hf,
                            const std::vector<double>& hp, const std::vector<P3>& posF, const std::vector<P3>& posP,
                            const std::vector<P3>& negF, const std::vector<P3>& negP);

}  // namespace vela::fv::waves13
