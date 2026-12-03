// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/memory.hpp"

namespace vela {
struct PolyMesh;
}

namespace vela::linalg {

// Off-diagonal entry k of a row refers to coefficient `face` of the
// upper array (row is the face owner) or lower array (row is the face
// neighbour). The side is encoded in the sign: e >= 0 -> upper[e],
// e < 0 -> lower[~e]. This lets a cell-gather SpMV run without atomics.
VELA_HD inline bool isUpperEntry(label e) { return e >= 0; }
VELA_HD inline label entryFace(label e) { return e >= 0 ? e : ~e; }

// Non-owning, kernel-friendly view of LduAddressing.
struct LduAddressingView {
    label nCells = 0;
    label nFaces = 0;                   // internal (matrix) faces
    const label* lowerAddr = nullptr;   // owner of each face   [nFaces]
    const label* upperAddr = nullptr;   // neighbour of each face [nFaces]
    const label* rowOffsets = nullptr;  // [nCells+1]
    const label* rowCols = nullptr;     // column cell of each off-diagonal entry
    const label* rowEntries = nullptr;  // signed face entry (see isUpperEntry)
};

// Greedy graph colouring of the matrix graph: no two cells of the same
// colour share a face, so Gauss-Seidel/ILU sweeps run one colour at a time
// in parallel. Cells are listed colour by colour.
struct Coloring {
    label nColors = 0;
    std::vector<label> hostOffsets;  // [nColors+1] into cells
    Array<label> offsets;            // device copy of hostOffsets
    Array<label> color;              // [nCells]
    Array<label> cells;              // [nCells], grouped by colour
};

// OpenFOAM-style lower/upper (owner/neighbour) addressing plus a row-wise
// gather structure. Faces need not be in OpenFOAM upper-triangular order;
// the owner is always the "lower" address. Owns device memory and is
// referenced by pointer from matrices, so keep it at a stable address.
class LduAddressing {
public:
    LduAddressing() = default;

    // Build from host owner/neighbour lists of internal faces.
    LduAddressing(label nCells, const std::vector<label>& lowerAddr, const std::vector<label>& upperAddr);

    // Build from a mesh's internal faces (owner = lower, neighbour = upper).
    static LduAddressing fromMesh(const PolyMesh& mesh);

    label nCells() const { return nCells_; }
    label nFaces() const { return nFaces_; }
    label nEntries() const { return 2 * nFaces_; }

    LduAddressingView view() const;

    // Host copies (used by AMG setup and CSR export).
    const std::vector<label>& hostLower() const { return hLower_; }
    const std::vector<label>& hostUpper() const { return hUpper_; }
    const std::vector<label>& hostRowOffsets() const { return hRowOffsets_; }
    const std::vector<label>& hostRowCols() const { return hRowCols_; }
    const std::vector<label>& hostRowEntries() const { return hRowEntries_; }

    // Lazily computed multicolour ordering (host setup, cached).
    const Coloring& coloring() const;

    // Face area magnitudes of a mesh's internal faces (host), used by GAMG
    // as agglomeration weights (OpenFOAM's faceAreaPair). Empty for
    // matrices without a mesh.
    void setFaceAreas(std::vector<scalar> magSf) { hFaceAreas_ = std::move(magSf); }
    const std::vector<scalar>& hostFaceAreas() const { return hFaceAreas_; }

private:
    label nCells_ = 0;
    label nFaces_ = 0;
    std::vector<label> hLower_, hUpper_, hRowOffsets_, hRowCols_, hRowEntries_;
    std::vector<scalar> hFaceAreas_;
    Array<label> lower_, upper_, rowOffsets_, rowCols_, rowEntries_;
    mutable std::unique_ptr<Coloring> coloring_;
};

}  // namespace vela::linalg
