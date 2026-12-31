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
    VELA_CODED_CORRECT = 4,      // codedSource: correct(field)
    // coded function object: the object is created by FO_READ (its
    // constructor runs codeRead), kept in *instance, and deleted by
    // FO_DESTROY.
    VELA_CODED_FO_READ = 5,
    VELA_CODED_FO_EXECUTE = 6,
    VELA_CODED_FO_WRITE = 7,
    VELA_CODED_FO_END = 8,
    VELA_CODED_FO_DESTROY = 9,
    VELA_CODED_STREAM = 10,  // #codeStream in a dictionary
    // coded Function1: value(x) of the argument x into value[0..nComponents)
    VELA_CODED_FUNCTION1 = 11,  // value(x), x = time for a time Function1
    // coded PatchFunction1: value(x) on the patch (nFaces values)
    VELA_CODED_PATCH_FUNCTION1 = 12,
    VELA_CODED_MOTION = 13,  // coded motion solver: curPoints()
    // OpenFOAM 14 coded field function: evaluate() on nCells locations C
    // (cell or face centres) into psi (nComponents per location)
    VELA_CODED_FIELD_FUNCTION = 14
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

    // Function objects: the mesh (C and V above), its boundary and the
    // fields of the run, through VelaCFD callbacks on `host`.
    void* host;
    void** instance;
    long nBoundaryFaces;
    const double* boundaryCf;  // 3 per boundary face
    const double* boundarySf;  // 3 per boundary face
    int nPatches;
    const char* const* patchNames;
    const char* const* patchTypes;
    const long* patchStart;  // offset in the boundary faces
    const long* patchSize;
    // A field of the run: 0 if absent; else nComponents (1, 3), the cell
    // values (nCells), the boundary values (nBoundaryFaces) and the 7
    // dimension exponents. The pointers stay valid until the call returns.
    int (*lookupField)(void* host, const char* name, int* nComponents, const double** cells, const double** boundary,
                       const double** dims);
    // Writes a volume field to the current time directory (calculated
    // patches, constraint patches keep their type); 0 on failure.
    // runField 1: a field of the run, stored there (cells and boundary)
    // and written with its own boundary conditions.
    int (*writeField)(void* host, const char* name, int nComponents, const double* cells, const double* boundary,
                      const double* dims, int runField);
    // Stores cell values in a field of the run and evaluates its boundary
    // conditions; the new boundary values (nBoundaryFaces) go to boundary.
    // 0 if there is no such field.
    int (*storeField)(void* host, const char* name, int nComponents, const double* cells, double* boundary);
    void (*setDeltaT)(void* host, double deltaT);
    // Time to user time (toUser 1) or back (0): crank angle in engines.
    double (*userTime)(void* host, double t, int toUser);
    // Text of an entry of the function object's dictionary (codeRead's
    // dict), or null.
    const char* (*dictEntry)(void* host, const char* key);
    double endTime;

    // #codeStream: the text written to os, and the digits of its scalars.
    void (*streamOut)(void* host, const char* text);
    int streamPrecision;

    // Function objects: the cell zones of the mesh (OpenFOAM's
    // mesh.cellZones()), in the order of constant/polyMesh/cellZones; the
    // cells of zone i are cellZoneCells[cellZoneStart[i]..cellZoneStart[i+1]).
    int nCellZones;
    const char* const* cellZoneNames;
    const long* cellZoneStart;  // nCellZones + 1 offsets
    const long* cellZoneCells;
    // Registers a volume field made by the code (OpenFOAM's store()), for
    // the code's later calls and the function objects after it: its cell
    // values, the 7 dimension exponents and the type of its patches
    // (calculated or zeroGradient; constraint patches keep theirs). 0 if a
    // field of that name exists or the type is not supported.
    int (*registerField)(void* host, const char* name, int nComponents, const double* cells, const double* dims,
                         const char* patchType);

    // coded Function1 / PatchFunction1: the argument of value(x).
    double x;
    // coded PatchFunction1: the patch's index in the boundary (for the
    // boundary values that lookupField gives), -1 when unknown.
    int patchIndex;
    // coded PatchFunction1: value at x of a Function1 entry of the coded
    // entry's dictionary (OpenFOAM's Function1<T>::New(key, dict) in the
    // code); nComponents 1 or 3; 0 if there is no such entry.
    int (*function1Value)(void* host, const char* key, int nComponents, double x, double* value);
    // Function objects: ends the run after this time step, writing
    // (OpenFOAM's Time::writeAndEnd).
    void (*writeAndEnd)(void* host);
    // Digits of scalars in Info/Pout (0: 6). OpenFOAM 13 prints at
    // writePrecision.
    int infoPrecision;
    // Function objects: the gradient of the field of the run of that name
    // (OpenFOAM's fvc::grad with the grad(<name>) scheme, boundary values
    // corrected by the patch normal gradient): 3 components per value for
    // a scalar field, 9 (xx xy xz yx ... zz) for a vector field. 0 if
    // there is no such field.
    int (*gradField)(void* host, const char* name, int* nComponents, const double** cells, const double** boundary);
    // Function objects, in OpenFOAM's (polyMesh) face numbering: the
    // internal faces, then each patch's faces in order (empty patches too).
    long nAllFaces;
    long nInternalFaces;
    const double* magSfAll;  // 1 per face
    int nFaceZones;
    const char* const* faceZoneNames;
    const long* faceZoneStart;  // nFaceZones + 1 offsets into faceZoneFaces
    const long* faceZoneFaces;  // face labels
    const char* faceZoneFlip;   // 1 where the zone's flipMap is set
    const char* caseDir;        // absolute path of the case
    int rank;                   // this process (0: the master)
    int writePrecision;         // controlDict writePrecision (OpenFOAM's IOstream default)
    const double* g;            // constant/g (3 values), or null
    // A face field of the run: op 0 interpolates the volume scalar field of
    // that name linearly to the faces, op 1 looks up the face-flux field.
    // nAllFaces values (zero on empty patches) and the 7 dimension
    // exponents; 0 if there is no such field.
    int (*surfaceField)(void* host, const char* name, int op, const double** faces, const double** dims);
    int writeTime;  // function objects: 1 when the run writes at this time
    // Function objects: the gradient of a field the code made (values of
    // nComponents 1 or 3 per cell and per boundary face), with the
    // grad(<name>) scheme of fvSchemes, its patches taken as calculated.
    int (*gradValues)(void* host, const char* name, int nComponents, const double* cells, const double* boundary,
                      const double** gradCells, const double** gradBoundary);
    // Function objects: writes a plain list of n values of nComponents
    // (1, 3 or 9) as <instance>/<name> (OpenFOAM's scalar/vector/tensor
    // IOField; instance "" is the current time). 0 on failure.
    int (*writeIOField)(void* host, const char* instance, const char* name, int nComponents, long n,
                        const double* values);
    // Coded motion solver: the initial points (3 per point) and the
    // current ones; curPoints() writes the new points.
    long nPoints;
    const double* points0;
    const double* points;
    double* newPoints;
    // Function objects: each patch's first face in OpenFOAM's face
    // numbering (surfaceScalarField::boundaryField()); null elsewhere.
    const long* patchFaceStart;
};
}
#define VELA_CODED_ABI 12
