// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/ldu_addressing.hpp"

#include <algorithm>
#include <numeric>
#include <stdexcept>

#include "vela/mesh/poly_mesh.hpp"

namespace vela::linalg {

LduAddressing::LduAddressing(label nCells, const std::vector<label>& lowerAddr,
                             const std::vector<label>& upperAddr)
    : nCells_(nCells), nFaces_(static_cast<label>(lowerAddr.size())),
      hLower_(lowerAddr), hUpper_(upperAddr) {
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

    const label nnz = hRowOffsets_[nCells_];
    hRowCols_.assign(nnz, 0);
    hRowEntries_.assign(nnz, 0);
    std::vector<label> fill(hRowOffsets_.begin(), hRowOffsets_.end() - 1);
    for (label f = 0; f < nFaces_; ++f) {
        const label l = hLower_[f], u = hUpper_[f];
        hRowCols_[fill[l]] = u;
        hRowEntries_[fill[l]++] = f;   // upper coefficient
        hRowCols_[fill[u]] = l;
        hRowEntries_[fill[u]++] = ~f;  // lower coefficient
    }
    for (label c = 0; c < nCells_; ++c) {
        const label b = hRowOffsets_[c], e = hRowOffsets_[c + 1];
        std::vector<label> idx(e - b);
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](label i, label j) {
            return hRowCols_[b + i] < hRowCols_[b + j];
        });
        std::vector<label> cols(e - b), ents(e - b);
        for (label i = 0; i < e - b; ++i) {
            cols[i] = hRowCols_[b + idx[i]];
            ents[i] = hRowEntries_[b + idx[i]];
        }
        std::copy(cols.begin(), cols.end(), hRowCols_.begin() + b);
        std::copy(ents.begin(), ents.end(), hRowEntries_.begin() + b);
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
        col->color.assign(color);
        col->cells.assign(cells);
        coloring_ = std::move(col);
    }
    return *coloring_;
}

}  // namespace vela::linalg
