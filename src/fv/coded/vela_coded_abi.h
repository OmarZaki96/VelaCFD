// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Binary interface between VelaCFD and a compiled codedFixedValue library.
// Shared by VelaCFD and the generated code (written next to it in
// <case>/dynamicCode/<name>/). Change VELA_CODED_ABI with any change here.
#pragma once

// Interface between VelaCFD and the compiled library (plain C layout).
extern "C" {
struct VelaCodedContext {
    int abiVersion;   // VELA_CODED_ABI
    int nComponents;  // 1 (scalar field) or 3 (vector field)
    long nFaces;
    const double* Cf;        // 3 per face
    const double* Sf;        // 3 per face
    const double* magSf;     // 1 per face
    const double* internal;  // nComponents per face: adjacent cell values
    double* value;           // nComponents per face: in current, out new values
    double time, deltaT, deltaT0;
    long long timeIndex;
    const char* timeName;
    const char* patchName;
    const char* fieldName;
    void (*log)(const char* text);
    // op 0 sum, 1 min, 2 max over all processes, element-wise, in place.
    void (*reduce)(double* values, int n, int op);
    char* error;  // set on failure (nul-terminated, errorSize bytes)
    int errorSize;
};
}
#define VELA_CODED_ABI 1
