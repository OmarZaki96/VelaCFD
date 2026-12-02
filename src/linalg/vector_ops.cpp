// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/linalg/vector_ops.hpp"

#include "vela/core/exec.hpp"

namespace vela::linalg {

void fill(Span<scalar> x, scalar value) {
    scalar* p = x.data();
    parallel_for(x.size(), VELA_LAMBDA(label i) { p[i] = value; });
}

void copy(Span<scalar> dst, Span<const scalar> src) {
    scalar* d = dst.data();
    const scalar* s = src.data();
    parallel_for(dst.size(), VELA_LAMBDA(label i) { d[i] = s[i]; });
}

void axpy(Span<scalar> y, scalar a, Span<const scalar> x) {
    scalar* py = y.data();
    const scalar* px = x.data();
    parallel_for(y.size(), VELA_LAMBDA(label i) { py[i] += a * px[i]; });
}

void xpby(Span<scalar> y, Span<const scalar> x, scalar b) {
    scalar* py = y.data();
    const scalar* px = x.data();
    parallel_for(y.size(), VELA_LAMBDA(label i) { py[i] = px[i] + b * py[i]; });
}

void scale(Span<scalar> y, scalar a, Span<const scalar> x) {
    scalar* py = y.data();
    const scalar* px = x.data();
    parallel_for(y.size(), VELA_LAMBDA(label i) { py[i] = a * px[i]; });
}

scalar dot(Span<const scalar> x, Span<const scalar> y) {
    const scalar* px = x.data();
    const scalar* py = y.data();
    return parallel_sum<scalar>(x.size(), VELA_LAMBDA(label i) { return px[i] * py[i]; });
}

scalar sumMag(Span<const scalar> x) {
    const scalar* px = x.data();
    return parallel_sum<scalar>(x.size(), VELA_LAMBDA(label i) {
        return px[i] < 0 ? -px[i] : px[i];
    });
}

scalar sum(Span<const scalar> x) {
    const scalar* px = x.data();
    return parallel_sum<scalar>(x.size(), VELA_LAMBDA(label i) { return px[i]; });
}

scalar maxMag(Span<const scalar> x) {
    const scalar* px = x.data();
    return parallel_max<scalar>(
        x.size(), VELA_LAMBDA(label i) { return px[i] < 0 ? -px[i] : px[i]; }, scalar(0));
}

}  // namespace vela::linalg
