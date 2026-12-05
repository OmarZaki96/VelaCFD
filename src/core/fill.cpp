// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/fill.hpp"

#include "vela/core/exec.hpp"
#include "vela/core/tensor.hpp"
#include "vela/core/vector.hpp"

namespace vela {

template <class T>
void fillArray(Array<T>& a, label n, const T& value) {
    a.resize(n);
    T* p = a.data();
    const T v = value;
    parallel_for(n, VELA_LAMBDA(label i) { p[i] = v; });
}

template void fillArray(Array<label>&, label, const label&);
template void fillArray(Array<scalar>&, label, const scalar&);
template void fillArray(Array<Vec3>&, label, const Vec3&);
template void fillArray(Array<Tensor>&, label, const Tensor&);
template void fillArray(Array<SymmTensor>&, label, const SymmTensor&);
template void fillArray(Array<SymmTensorGrad>&, label, const SymmTensorGrad&);

}  // namespace vela
