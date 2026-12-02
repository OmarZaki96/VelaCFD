// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Helpers shared by the RAS model sources (internal to the models library).

#include <string>

#include "vela/core/tensor.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models::detail {

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// Reads <startTime>/<name> and makes the device field from it.
inline fv::volScalarField readModelField(const ModelContext& mc, const std::string& name, io::FieldData& data) {
    data = mc.caseRef.readField(name, mc.startTime);
    return solvers::makeVolField<scalar>(mc.U.context(), data);
}

inline scalar coeff(const io::Dictionary& d, const char* key, scalar def) {
    double v = def;
    d.readIfPresent(key, v);
    return static_cast<scalar>(v);
}

// dev(twoSymm(g)) && g
VELA_HD inline scalar devTwoSymmDdot(const Tensor& g) {
    Tensor t = g + transpose(g);
    const scalar d = tr(t) / scalar(3);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    scalar s = 0;
    for (int i = 0; i < 9; ++i) s += t[i] * g[i];
    return s;
}

}  // namespace vela::models::detail
