// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// LES test filters. The simple filter is an atomic-free cell gather over
// each cell's faces in ascending face order (OpenFOAM's surfaceSum order:
// internal faces, then boundary faces), with OpenFOAM's linear
// interpolation form w (P - N) + N.
#include "vela/models/les_filter.hpp"

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"

namespace vela::models {

namespace {

template <class T>
void simpleFilterKernel(const fv::FvView v, const T* cells, const T* boundary, const scalar* sumMagSf, T* out) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            T s{};
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                if (f < v.m.nInternalFaces) {
                    const T& P = cells[v.m.owner[f]];
                    const T& N = cells[v.m.neighbour[f]];
                    s += v.m.magSf[f] * (v.m.weights[f] * (P - N) + N);
                } else {
                    const label b = f - v.m.nInternalFaces;
                    if (v.boundaryActive[b] != 0) s += v.m.magSf[f] * boundary[b];
                }
            }
            out[c] = s / sumMagSf[c];
        });
}

template <class T>
void boundaryFromCellsKernel(const fv::FvView v, const T* cells, T* out) {
    parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { out[b] = cells[v.m.owner[v.m.nInternalFaces + b]]; });
}

// sum_f |Sf| over the cell's faces (empty patches excluded).
void sumMagSfKernel(const fv::FvView v, scalar* out) {
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                if (f < v.m.nInternalFaces || v.boundaryActive[f - v.m.nInternalFaces] != 0) s += v.m.magSf[f];
            }
            out[c] = s;
        });
}

}  // namespace

SimpleFilter::SimpleFilter(const fv::FvContext& ctx, const std::string& model) : ctx_(ctx) {
    const fv::FvView v = ctx.view();
    if (v.m.nGhosts > 0) {
        io::refuse("LESfilter", model +
                                    ": the simple LES filter does not support coupled (cyclic or processor) "
                                    "patches yet");
    }
    sumMagSf_.resize(v.m.nCells);
    sumMagSfKernel(v, sumMagSf_.data());
}

void SimpleFilter::meshMoved() { sumMagSfKernel(ctx_.view(), sumMagSf_.data()); }

template <class T>
Array<T> SimpleFilter::operator()(const T* cells, const T* boundary) const {
    Array<T> out(ctx_.nCells());
    simpleFilterKernel(ctx_.view(), cells, boundary, sumMagSf_.data(), out.data());
    return out;
}

template <class T>
Array<T> boundaryFromCells(const fv::FvContext& ctx, const T* cells) {
    Array<T> out(ctx.nBoundaryFaces());
    boundaryFromCellsKernel(ctx.view(), cells, out.data());
    return out;
}

void checkLESFilter(const io::Dictionary& coeffs, const std::string& model) {
    const auto filter = coeffs.get<std::string>("filter");
    if (filter != "simple") {
        io::refuse("LESfilter", model + ": LES filter '" + filter + "' is not supported yet (only simple)");
    }
}

template Array<scalar> SimpleFilter::operator()(const scalar*, const scalar*) const;
template Array<Vec3> SimpleFilter::operator()(const Vec3*, const Vec3*) const;
template Array<SymmTensor> SimpleFilter::operator()(const SymmTensor*, const SymmTensor*) const;
template Array<scalar> boundaryFromCells(const fv::FvContext&, const scalar*);
template Array<Vec3> boundaryFromCells(const fv::FvContext&, const Vec3*);
template Array<SymmTensor> boundaryFromCells(const fv::FvContext&, const SymmTensor*);

}  // namespace vela::models
