// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/ldu_addressing.hpp"

#include <algorithm>
#include <stdexcept>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::linalg {

LduAddressing::LduAddressing(label nCells, const std::vector<label>& lowerAddr, const std::vector<label>& upperAddr)
    : nCells_(nCells), nFaces_(static_cast<label>(lowerAddr.size())), hLower_(lowerAddr), hUpper_(upperAddr) {
    if (lowerAddr.size() != upperAddr.size()) {
        throw std::invalid_argument("LduAddressing: lower/upper size mismatch");
    }

    // Row gather structure: each face contributes one entry to the owner
    // row (column neighbour, upper coefficient) and one to the neighbour
    // row (column owner, lower coefficient). Rows are sorted by column so
    // the layout doubles as CSR.
    std::vector<label> count(nCells_, 0);
    for (label f = 0; f < nFaces_; ++f) {
        const label l = hLower_[f], u = hUpper_[f];
        if (l < 0 || l >= nCells_ || u < 0 || u >= nCells_ || l == u) {
            throw std::invalid_argument("LduAddressing: invalid face addressing");
        }
        ++count[l];
        ++count[u];
    }
    hRowOffsets_.assign(nCells_ + 1, 0);
    for (label c = 0; c < nCells_; ++c) hRowOffsets_[c + 1] = hRowOffsets_[c] + count[c];

    // Rows ordered by column without sorting: first group the entries by
    // row in face order, then walk the cells in increasing order and append
    // each cell j to the rows of its neighbours r. The pattern is
    // symmetric, so row j lists exactly those r, and every row receives its
    // columns in increasing order. The entry seen from row r is the
    // opposite coefficient (~e) of the one seen from row j.
    const label nnz = hRowOffsets_[nCells_];
    std::vector<label> byRow(nnz);
    {
        std::vector<label> fill(hRowOffsets_.begin(), hRowOffsets_.end() - 1);
        for (label f = 0; f < nFaces_; ++f) {
            byRow[fill[hLower_[f]]++] = f;   // row owner: upper coefficient
            byRow[fill[hUpper_[f]]++] = ~f;  // row neighbour: lower coefficient
        }
    }
    hRowCols_.assign(nnz, 0);
    hRowEntries_.assign(nnz, 0);
    std::vector<label> fill(hRowOffsets_.begin(), hRowOffsets_.end() - 1);
    for (label j = 0; j < nCells_; ++j) {
        for (label k = hRowOffsets_[j]; k < hRowOffsets_[j + 1]; ++k) {
            const label e = byRow[k];
            const label r = e >= 0 ? hUpper_[e] : hLower_[~e];
            hRowCols_[fill[r]] = j;
            hRowEntries_[fill[r]++] = ~e;
        }
    }

    lower_.assign(hLower_);
    upper_.assign(hUpper_);
    rowOffsets_.assign(hRowOffsets_);
    rowCols_.assign(hRowCols_);
    rowEntries_.assign(hRowEntries_);
}

LduAddressing LduAddressing::fromMesh(const PolyMesh& mesh) {
    std::vector<label> l(mesh.owner.begin(), mesh.owner.begin() + mesh.nInternalFaces());
    return LduAddressing(mesh.nCells, l, mesh.neighbour);
}

LduAddressingView LduAddressing::view() const {
    LduAddressingView v;
    v.nCells = nCells_;
    v.nFaces = nFaces_;
    v.lowerAddr = lower_.data();
    v.upperAddr = upper_.data();
    v.rowOffsets = rowOffsets_.data();
    v.rowCols = rowCols_.data();
    v.rowEntries = rowEntries_.data();
    return v;
}

const Coloring& LduAddressing::coloring() const {
    if (!coloring_) {
        auto col = std::make_unique<Coloring>();
        std::vector<label> color(nCells_, -1);
        std::vector<char> used;
        label nColors = 0;
        for (label c = 0; c < nCells_; ++c) {
            used.assign(nColors + 1, 0);
            for (label k = hRowOffsets_[c]; k < hRowOffsets_[c + 1]; ++k) {
                const label cc = color[hRowCols_[k]];
                if (cc >= 0) used[cc] = 1;
            }
            label pick = 0;
            while (used[pick]) ++pick;
            color[c] = pick;
            nColors = std::max(nColors, pick + 1);
        }
        col->nColors = nColors;
        col->hostOffsets.assign(nColors + 1, 0);
        for (label c = 0; c < nCells_; ++c) ++col->hostOffsets[color[c] + 1];
        for (label k = 0; k < nColors; ++k) col->hostOffsets[k + 1] += col->hostOffsets[k];
        std::vector<label> cells(nCells_);
        std::vector<label> fill(col->hostOffsets.begin(), col->hostOffsets.end() - 1);
        for (label c = 0; c < nCells_; ++c) cells[fill[color[c]]++] = c;
        col->offsets.assign(col->hostOffsets);
        col->color.assign(color);
        col->cells.assign(cells);
        coloring_ = std::move(col);
    }
    return *coloring_;
}

}  // namespace vela::linalg
