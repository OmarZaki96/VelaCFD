// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela chemkinToFoam`: OpenFOAM's chemkinToFoam utility.
#pragma once

#include <string>
#include <vector>

namespace vela::utilities {

// The foamChemistryReader `reactions` and `thermo` files OpenFOAM's
// chemkinReader builds from CHEMKIN III mechanism and thermodynamics files
// (`thermoFile` may be empty) and an OpenFOAM-format transport dictionary.
// `exact`: numbers at full precision and the JANAF coefficients as read, so
// that reading the files back gives the values OpenFOAM's chemkinReader
// holds in memory (chemkinToFoam itself writes 10 digits). `foundation`:
// OpenFOAM 13's layout (species list in the thermo file, no "Reaction"
// suffix on reaction types, Tlow/Thigh after the reactions).
struct ChemkinConversion {
    std::string reactions, thermo;
};
ChemkinConversion convertChemkin(const std::string& chemkinFile, const std::string& thermoFile,
                                 const std::string& transportFile, bool newFormat, double imbalanceTolerance,
                                 bool exact, bool foundation = false);

// Arguments after "chemkinToFoam". Returns the process exit code.
int runChemkinToFoam(const std::vector<std::string>& args);

}  // namespace vela::utilities
