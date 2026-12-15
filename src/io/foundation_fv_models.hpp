// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <functional>
#include <string>

#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::io {

// A Foundation `cellZone { type <generator>; ... }` selection (box, sphere,
// cylinder, containsPoints, lookup; select inside|outside) as fvOptions
// selection entries in `text`. False, with the reason in `why`, for the
// generators VelaCFD cannot express.
bool foundationZoneSelection(const Dictionary& zone, std::string& text, std::string& why);

// Appends the fvOptions text of Foundation fvModel/fvConstraint `name` of
// `type` to r.text: buoyancyForce, porosityForce, actuationDisk, rotorDisk,
// fixedTemperature, phaseLimitStabilisation and fixedValue. `selection`
// gives the option's selection entries. False for the other types.
bool translateFoundationModel(const std::string& name, const std::string& type, const Dictionary& model,
                              const std::string& caseDir, const std::string& region, FoundationOptions& r,
                              const std::function<std::string(const Dictionary&)>& selection);

}  // namespace vela::io
