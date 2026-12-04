// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Binary interface between VelaCFD and a compiled codedFixedValue library.
// Shared by VelaCFD and the generated code (written next to it in
// <case>/dynamicCode/<name>/). Change VELA_CODED_ABI with any change here.
#pragma once

// Interface between VelaCFD and the compiled library (plain C layout).
extern "C" {
// What the library is asked to do.
enum VelaCodedKind {
    VELA_CODED_FIXED_VALUE = 0,  // codedFixedValue: updateCoeffs()
    VELA_CODED_MIXED = 1,        // codedMixed: updateCoeffs()
    VELA_CODED_ADD_SUP = 2,      // codedSource: addSup(eqn, fieldi)
    VELA_CODED_CONSTRAIN = 3,    // codedSource: setValue/constrain(eqn, fieldi)
    VELA_CODED_CORRECT = 4       // codedSource: correct(field)
};

struct VelaCodedContext {
    int abiVersion;   // VELA_CODED_ABI
    int kind;         // VelaCodedKind
    int nComponents;  // 1 (scalar field) or 3 (vector field)

    // Boundary conditions: the patch (nComponents values per face unless
    // stated).
    long nFaces;
    const double* Cf;           // 3 per face
    const double* Sf;           // 3 per face
    const double* magSf;        // 1 per face
    const double* deltaCoeffs;  // 1 per face
    const double* internal;     // adjacent cell values
    double* value;              // in current boundary values; out (fixedValue)
    double* refValue;           // mixed: in/out
    double* refGrad;            // mixed: in/out
    double* valueFraction;      // mixed: in/out, 1 per face

    // Sources: the mesh and the equation (nComponents values per cell
    // unless stated).
    long nCells;
    const double* C;  // 3 per cell
    const double* V;  // 1 per cell
    double* psi;      // field values; in/out for correct
    double* source;   // equation source (right-hand side): in/out
    double* diag;     // equation diagonal, 1 per cell: in/out
    long nSelected;
    const int* cells;  // selected cells
    double selectionVolume;
    int fieldIndex;

    double time, deltaT, deltaT0;
    long long timeIndex;
    const char* timeName;
    const char* patchName;  // or the option's name for sources
    const char* fieldName;
    void (*log)(const char* text);
    // op 0 sum, 1 min, 2 max over all processes, element-wise, in place.
    void (*reduce)(double* values, int n, int op);
    char* error;  // set on failure (nul-terminated, errorSize bytes)
    int errorSize;
};
}
#define VELA_CODED_ABI 2
