// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// Kernel launches over cells or boundary faces with the thermophysical
// properties at each one. Include only from CUDA sources (it launches).

#include "vela/core/exec.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::thermo {

// Runs body(c, properties) for cells [0, n) on the device. A pure mixture
// gets its own kernel that reads the properties in place: copying the
// large ThermoProperties into each thread, as MixtureView::cell does,
// spills to local memory on the GPU.
template <class Body>
void forThermoCells(const FluidThermo::MixtureView& mv, label n, Body body) {
    if (mv.zones) {
        const ThermoProperties* zp = mv.zones;
        const int* zc = mv.zoneC;
        parallel_for(n, VELA_LAMBDA(label c) { body(c, zp[zc[c]]); });
    } else if (mv.pureDev) {
        const ThermoProperties* pp = mv.pureDev;
        parallel_for(n, VELA_LAMBDA(label c) { body(c, *pp); });
    } else {
        const FluidThermo::MixtureView v = mv;
        parallel_for(
            n, VELA_LAMBDA(label c) {
                const ThermoProperties tp = v.cell(c);
                body(c, tp);
            });
    }
}

// The same for boundary faces b0 + [0, n): body(b, properties).
template <class Body>
void forThermoFaces(const FluidThermo::MixtureView& mv, label b0, label n, Body body) {
    if (mv.zones) {
        const ThermoProperties* zp = mv.zones;
        const int* zb = mv.zoneB;
        parallel_for(n, VELA_LAMBDA(label k) { body(b0 + k, zp[zb[b0 + k]]); });
    } else if (mv.pureDev) {
        const ThermoProperties* pp = mv.pureDev;
        parallel_for(n, VELA_LAMBDA(label k) { body(b0 + k, *pp); });
    } else {
        const FluidThermo::MixtureView v = mv;
        parallel_for(
            n, VELA_LAMBDA(label k) {
                const ThermoProperties tp = v.face(b0 + k);
                body(b0 + k, tp);
            });
    }
}

}  // namespace vela::thermo
