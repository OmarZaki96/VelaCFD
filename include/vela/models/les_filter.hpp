// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// LES test filters (OpenFOAM LESfilter) over scalar, vector and symmTensor
// cell data, for the dynamic LES models.
//
// A field to filter is given as its cell values plus one value per boundary
// face (the boundary values OpenFOAM's expression would carry). The filtered
// field has the cell values only: OpenFOAM's filtered fields are
// extrapolated, so their boundary value is the adjacent cell's
// (boundaryFromCells).

#include <memory>
#include <string>

#include "vela/core/memory.hpp"
#include "vela/core/tensor.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::models {

// Cell values and boundary-face values of one field expression.
template <class T>
struct CellBoundary {
    Array<T> cells;     // [nCells]
    Array<T> boundary;  // [nBoundaryFaces]
};

// simple (OpenFOAM simpleFilter): the face-area weighted mean of the linearly
// interpolated face values, sum_f(|Sf| f_f)/sum_f(|Sf|), over the cell's
// faces (empty patches excluded). Coupled patches are not supported: the
// constructor refuses meshes with ghost cells.
class SimpleFilter {
public:
    SimpleFilter(const fv::FvContext& ctx, const std::string& model);
    // After the mesh moved: the face-area sums.
    void meshMoved();

    template <class T>
    Array<T> operator()(const T* cells, const T* boundary) const;
    template <class T>
    Array<T> operator()(const CellBoundary<T>& f) const {
        return (*this)(f.cells.data(), f.boundary.data());
    }

private:
    const fv::FvContext& ctx_;
    Array<scalar> sumMagSf_;  // [nCells]
};

// The LES filter of a model's `filter` entry (OpenFOAM LESfilter::New):
// `simple`, or `laplace` (f + laplacian(V^(2/3)/widthCoeff, f), the
// coefficient zero on boundary faces). `anisotropic` is refused.
//
// The result carries OpenFOAM's boundary values: simple gives each boundary
// face its owner cell's filtered value; laplace gives f_b + the owner cell's
// laplacian. Both results have extrapolated patch types, which a later
// filter evaluates (to the owner cell values) when it gets an expression
// that reused them.
class LESFilter {
public:
    LESFilter(const fv::FvContext& ctx, const fv::FvSchemes& schemes, const io::Dictionary& coeffs,
              const std::string& model);
    // After the mesh moved: the simple filter's face-area sums. OpenFOAM's
    // laplace coefficient is computed once, in the constructor, so it stays.
    void meshMoved() { simple_.meshMoved(); }
    // `name` is the name of OpenFOAM's expression, for the scheme lookups.
    template <class T>
    CellBoundary<T> operator()(const T* cells, const T* boundary, const std::string& name) const;
    template <class T>
    CellBoundary<T> operator()(const CellBoundary<T>& f, const std::string& name) const {
        return (*this)(f.cells.data(), f.boundary.data(), name);
    }

private:
    enum class Kind { Simple, Laplace };
    Kind kind_;
    const fv::FvContext& ctx_;
    const fv::FvSchemes& schemes_;
    SimpleFilter simple_;
    std::unique_ptr<fv::volScalarField> coeff_;  // laplace: V^(2/3)/widthCoeff, 0 on the boundary
};

// The boundary values of an extrapolated (filtered) field: each boundary face
// takes its owner cell's value.
template <class T>
Array<T> boundaryFromCells(const fv::FvContext& ctx, const T* cells);

}  // namespace vela::models
