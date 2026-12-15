// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// Crank-Nicolson helpers shared by the Euler-Euler solvers.
#pragma once

#include <cstddef>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/io/values.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers::euler {

// Crank-Nicolson ddt0 update with the products of OpenFOAM's term:
// d = a*(x0*y0*z0 - x00*y00*z00) - oc*d (x, y null: 1).
template <class T>
void cnAdvanceProduct(Array<T>& d, label n, scalar a, scalar oc, const scalar* x0, const scalar* y0, const T* z0,
                      const scalar* x00, const scalar* y00, const T* z00) {
    T* o = d.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            T now = z0[i], old = z00[i];
            if (x0) {
                now = (x0[i] * y0[i]) * z0[i];
                old = (x00[i] * y00[i]) * z00[i];
            } else if (y0) {
                now = y0[i] * z0[i];
                old = y00[i] * z00[i];
            }
            o[i] = a * (now - old) - oc * o[i];
        });
}

// Dimensions of OpenFOAM's ddt0(a,b,...) or ddtCorrDdt0(a): the product of
// its arguments' over time.
inline io::DimensionSet ddt0Dimensions(const std::string& key) {
    const std::size_t a = key.find('('), e = key.rfind(')');
    const std::string args = key.substr(a + 1, e - a - 1);
    io::DimensionSet out;
    std::size_t b = 0;
    while (b <= args.size()) {
        std::size_t c = args.find(',', b);
        if (c == std::string::npos) c = args.size();
        const std::string n = args.substr(b, c - b);
        io::DimensionSet d;
        if (n.rfind("thermo:rho.", 0) == 0 || n.find("*thermo:rho.") != std::string::npos) d = dimensions(1, -3, 0);
        if (n.rfind("U.", 0) == 0) d = dimensions(0, 1, -1);
        if (n.rfind("phi.", 0) == 0) d = dimensions(0, 3, -1);
        if (n.rfind("e.", 0) == 0 || n.rfind("h.", 0) == 0 || n.rfind("K.", 0) == 0) d = dimensions(0, 2, -2);
        if (n == "p" || n == "p_rgh") d = dimensions(1, -1, -2);
        for (std::size_t i = 0; i < out.exponents.size(); ++i) out.exponents[i] += d.exponents[i];
        b = c + 1;
    }
    out.exponents[2] -= 1;
    return out;
}

}  // namespace vela::solvers::euler
