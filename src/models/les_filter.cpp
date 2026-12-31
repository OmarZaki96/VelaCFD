// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// LES test filters. The simple filter is an atomic-free cell gather over
// each cell's faces in ascending face order (OpenFOAM's surfaceSum order:
// internal faces, then boundary faces), with OpenFOAM's linear
// interpolation form w (P - N) + N.
#include "vela/models/les_filter.hpp"

#include <cmath>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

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
    (void)model;
    const fv::FvView v = ctx.view();
    sumMagSf_.resize(v.m.nCells);
    sumMagSfKernel(v, sumMagSf_.data());
}

void SimpleFilter::meshMoved() { sumMagSfKernel(ctx_.view(), sumMagSf_.data()); }

template <class T>
Array<T> SimpleFilter::operator()(const T* cells, const T* boundary) const {
    Array<T> out(ctx_.nCells());
    // Coupled patches (cyclic, processor) are internal faces whose
    // neighbour is a ghost cell: interpolate across them from a copy with
    // the ghost values filled (OpenFOAM's patchNeighbourField, transformed
    // on rotational cyclics).
    if (ctx_.nGhosts() > 0 || parallel::active()) {
        Array<T> g(ctx_.nCellsWithGhosts());
        T* gd = g.data();
        parallel_for(ctx_.nCells(), VELA_LAMBDA(label c) { gd[c] = cells[c]; });
        ctx_.fillGhosts(gd);
        simpleFilterKernel(ctx_.view(), static_cast<const T*>(gd), boundary, sumMagSf_.data(), out.data());
        return out;
    }
    simpleFilterKernel(ctx_.view(), cells, boundary, sumMagSf_.data(), out.data());
    return out;
}

template <class T>
Array<T> boundaryFromCells(const fv::FvContext& ctx, const T* cells) {
    Array<T> out(ctx.nBoundaryFaces());
    boundaryFromCellsKernel(ctx.view(), cells, out.data());
    return out;
}

namespace {
// coeff = V^(2/3)/widthCoeff (a free function: CUDA device lambdas cannot sit
// in a constructor).
void laplaceCoeffKernel(const fv::FvView v, scalar rw, scalar* ci) {
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ci[c] = std::pow(v.m.V[c], scalar(2.0 / 3.0)) / rw; });
}
}  // namespace

LESFilter::LESFilter(const fv::FvContext& ctx, const fv::FvSchemes& schemes, const io::Dictionary& coeffs,
                     const std::string& model)
    : kind_(Kind::Simple), ctx_(ctx), schemes_(schemes), simple_(ctx, model) {
    const auto filter = coeffs.get<std::string>("filter");
    if (filter == "simple") return;
    if (filter != "laplace") {
        io::refuse("LESfilter", model + ": LES filter '" + filter +
                                    "' is not supported (simple and laplace are; OpenFOAM v1912's "
                                    "anisotropic coefficient is infinite in the empty direction of 2D meshes)");
    }
    kind_ = Kind::Laplace;
    // widthCoeff from laplaceCoeffs (OpenFOAM 14: laplace { }), or from the
    // model's coefficients.
    const double w = io::modelTypeDict(coeffs, "laplace").get<double>("widthCoeff");
    coeff_ = std::make_unique<fv::volScalarField>(ctx, "laplaceFilterCoeff", scalar(0), "calculated");
    laplaceCoeffKernel(ctx.view(), static_cast<scalar>(w), coeff_->internal().data());
}

template <class T>
CellBoundary<T> LESFilter::operator()(const T* cells, const T* boundary, const std::string& name) const {
    CellBoundary<T> out;
    const fv::FvView v = ctx_.view();
    if (kind_ == Kind::Simple) {
        out.cells = simple_(cells, boundary);
        out.boundary = boundaryFromCells(ctx_, out.cells.data());
        return out;
    }
    // f + fvc::laplacian(coeff, f): the laplacian's boundary is extrapolated
    // (owner cell), the sum keeps f's boundary values plus it.
    fv::VolField<T> f(ctx_, name, typename fv::VolField<T>::Unset{}, "calculated");
    {
        T* fi = f.internal().data();
        T* fb = f.boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { fi[c] = cells[c]; });
        parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { fb[b] = boundary[b]; });
    }
    const auto lap = fv::fvc::laplacian(*coeff_, f, schemes_.laplacian("laplacian(laplaceFilterCoeff," + name + ")"),
                                        schemes_.grad("grad(" + name + ")"));
    out.cells.resize(v.m.nCells);
    out.boundary.resize(v.nBoundaryFaces);
    const T* li = lap.internal().data();
    T* oc = out.cells.data();
    T* ob = out.boundary.data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { oc[c] = cells[c] + li[c]; });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) { ob[b] = boundary[b] + li[v.m.owner[v.m.nInternalFaces + b]]; });
    return out;
}

template Array<scalar> SimpleFilter::operator()(const scalar*, const scalar*) const;
template Array<Vec3> SimpleFilter::operator()(const Vec3*, const Vec3*) const;
template Array<SymmTensor> SimpleFilter::operator()(const SymmTensor*, const SymmTensor*) const;
template CellBoundary<scalar> LESFilter::operator()(const scalar*, const scalar*, const std::string&) const;
template CellBoundary<Vec3> LESFilter::operator()(const Vec3*, const Vec3*, const std::string&) const;
template CellBoundary<SymmTensor> LESFilter::operator()(const SymmTensor*, const SymmTensor*, const std::string&) const;
template Array<scalar> boundaryFromCells(const fv::FvContext&, const scalar*);
template Array<Vec3> boundaryFromCells(const fv::FvContext&, const Vec3*);
template Array<SymmTensor> boundaryFromCells(const fv::FvContext&, const SymmTensor*);

}  // namespace vela::models
