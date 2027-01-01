// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2312+ (localConsistency, added in ESI v2312): after a field function the result's
// cyclic and cyclicAMI patches are evaluated again from the result's cell
// values (GeometricField::correctLocalBoundaryConditions; processor
// patches keep the function of their patch values). v1912 and v2412-era
// function objects that compute a field from other fields' patch values
// call this for v2312+ cases.

#pragma once

#include <string>

#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"

namespace vela::functionObjects {

template <class T>
void correctLocalCoupled(fv::VolField<T>& f) {
    if (!io::esiSince(2312)) return;
    bool any = false;
    for (label i = 0; i < f.nPatches(); ++i) {
        const std::string t = f.patchField(i).type();
        any = any || t == "cyclic" || t == "cyclicAMI";
    }
    if (!any) return;
    f.updateGhosts();  // (collective: every process has the same patches)
    for (label i = 0; i < f.nPatches(); ++i) {
        const std::string t = f.patchField(i).type();
        if (f.patchField(i).size() > 0 && (t == "cyclic" || t == "cyclicAMI"))
            f.patchField(i).evaluate(f.internal().data(), f.boundary().data());
    }
}

}  // namespace vela::functionObjects
