// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM case directory: system/controlDict, fvSchemes, fvSolution,
// constant/transportProperties (or physicalProperties),
// momentumTransport (or turbulenceProperties), time directories, and
// writing results back as time directories that ParaView and OpenFOAM
// utilities read.
#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::io {

// ---- system/controlDict ------------------------------------------------------

struct ControlDict {
    std::string application;
    std::string startFrom = "startTime";  // firstTime | startTime | latestTime
    double startTime = 0;
    std::string stopAt = "endTime";  // endTime | writeNow | noWriteNow | nextWrite
    double endTime = 0;
    double deltaT = 1;
    std::string writeControl = "timeStep";  // timeStep | runTime | adjustableRunTime | cpuTime | clockTime
    double writeInterval = 1;
    int purgeWrite = 0;
    std::string writeFormat = "ascii";
    int writePrecision = 6;
    bool writeCompression = false;
    std::string timeFormat = "general";  // general | fixed | scientific
    int timePrecision = 6;
    // timePrecision as the controlDict gives it, before a restart raises it
    // (OpenFOAM 13/14 keep this one for the time-name tolerance).
    int dictTimePrecision = 6;
    bool runTimeModifiable = true;
    bool adjustTimeStep = false;
    double maxCo = 1;
    double maxDeltaT = 1e300;
    Dictionary dict;   // everything, including function objects
    std::string file;  // the controlDict read

    // Write options matching writeFormat / writePrecision / writeCompression.
    WriteOptions writeOptions() const;
};

ControlDict readControlDict(const std::string& caseDir);

// Time directory name for time `t`, following timeFormat/timePrecision as
// OpenFOAM does ("0.1", "1e-05", "100").
std::string timeName(double t, const ControlDict& control);
std::string timeName(double t, const std::string& timeFormat = "general", int timePrecision = 6);

struct TimeDir {
    double value;
    std::string name;
};

// Numeric time directories in the case, sorted by value ("constant" excluded).
std::vector<TimeDir> listTimes(const std::string& caseDir);

// Directory to start from according to controlDict startFrom, or the one
// set by setStartTimeOverride (post-processing of existing times).
TimeDir startTimeDir(const std::string& caseDir, const ControlDict& control);
// Solver runs: startFrom startTime with no directory of that time is an
// error, as in OpenFOAM (utilities keep using the closest time).
void setRequireStartTime(bool require);
// Makes startTimeDir return the time directory `name` (empty: no override).
void setStartTimeOverride(const std::string& name);

// The case is an OpenFOAM Foundation (v11+) case run through its solver
// module (controlDict `solver`): where Foundation and ESI behave
// differently, Foundation's rules apply.
void setFoundationDialect(bool on);
bool foundationDialect();
// VELA_FOUNDATION_CN_V1912=1 (validation only): Crank-Nicolson in OpenFOAM
// 13/14 cases with v1912's rules (ddt0 advanced at every use, dpdt's ddt0(p)
// started before the first step).
bool foundationCnV1912();
// The file a solver's restart field is written to and read from first:
// OpenFOAM 13/14 name the Crank-Nicolson old-time fields by the scheme
// ("CrankNicolson:ddt0(U)", "CrankNicolson:ddtCorrDdt0(phi)",
// "CrankNicolson:meshPhi0" for v1912's meshPhiCN_0) and the old cell
// volumes Vc0 and Vc00 (v1912: V0, V00). Other names, and v1912/v2412
// cases, keep their own name.
std::string restartFileName(const std::string& name);
// A legacy application on an OpenFOAM Foundation case (no foamRun module):
// OpenFOAM 13's libraries (geometry, number reading, fvModels and
// fvConstraints files) without the solver modules' forms.
void setFoundationLegacy(bool on);
// An OpenFOAM 14 case run by a legacy application that keeps its own
// (v1912-like) equations (rhoPorousSimpleFoam, ...): the case is read in
// the Foundation dialect, but the solver forms are not the modules'.
void setFoundationLibraryOnly(bool on);
// Whether setFoundationLibraryOnly is on (an OpenFOAM 14 legacy application).
bool foundationLibraryOnly();
bool foundationLegacy();
// OpenFOAM Foundation libraries (boundary conditions, models) apply: a
// Foundation case run by its solver module or by a legacy application.
inline bool foundationLibraries() { return foundationDialect() || foundationLegacy(); }
// True for an OpenFOAM Foundation case (controlDict with the Foundation's
// banner, application foamRun/foamMultiRun or a `solver` entry): utilities
// then read and write in OpenFOAM 13's dialect.
bool isFoundationCase(const std::string& caseDir);
// The ESI release in the banner of the case's controlDict ("Version:
// v2412" gives 2412); 0 without such a banner. Utilities whose v2412
// output differs from v1912 by round-off follow v2412 from 2412 on.
int esiBannerVersion(const std::string& caseDir);
// The OpenFOAM Foundation release in the banner of the case's controlDict
// (openfoam.org, "Version: 14" gives 14); 0 without such a banner. Vela
// reads OpenFOAM 14 cases with OpenFOAM 13's solver forms.
int foundationBannerVersion(const std::string& caseDir);
// A model's coefficient dictionary inside <d>: in an OpenFOAM 14 case
// (banner of the running case) OpenFOAM 14's optionalTypeDict, i.e. the
// sub-dictionary <type>, else <type>Coeffs, else <d> itself (an entry
// <type> that is not a dictionary also gives <d>); otherwise
// <type>Coeffs, else <d> (optionalSubDict, all other releases).
const Dictionary& modelTypeDict(const Dictionary& d, const std::string& type);
// foundationBannerVersion(notices().caseDir()) >= 14, remembered per case
// directory (cheap to call while setting up fields and models).
bool foundation14Case();
// The Foundation release whose forms apply (set from the banner when a
// utility starts: 14 for OpenFOAM 14 cases; 0 otherwise).
void setFoundationVersion(int version);
int foundationVersion();
// The head of an OpenFOAM warning: OpenFOAM 14 writes "Warning:" (no space
// before the colon), earlier releases and ESI "Warning :".
inline const char* foamWarningHead() {
    return foundationVersion() >= 14 ? "--> FOAM Warning: " : "--> FOAM Warning : ";
}
// Decomposing or reconstructing utilities keep OpenFOAM 14's atmospheric
// boundary layer patch conditions as written (with their profile as the
// value) instead of reading them as the solver's equivalent conditions.
void setKeepOf14PatchForms(bool on);
bool keepOf14PatchForms();
// OpenFOAM 13/14 Time::beginTime of this run (user time), written to every
// <time>/uniform/time (per thread, as the start-time override). Unset: the
// start time directory's value.
void setFoundationBeginTime(double t);
void clearFoundationBeginTime();
// The begin time set by the last solver of this run, if any.
bool foundationBeginTime(double& t);
// hexRef8's level0Edge file class: OpenFOAM 14 keeps it as a
// localUniformDimensionedScalarField, earlier releases (and ESI) as a
// uniformDimensionedScalarField.
inline const char* level0EdgeClass() {
    return foundationVersion() >= 14 ? "localUniformDimensionedScalarField" : "uniformDimensionedScalarField";
}

// The combustion-model file of <constantDir> (suffix ".<phase>" or empty):
// combustionProperties, else in the Foundation dialect OpenFOAM 14's
// reactionProperties (its renamed form); only the latter in an OpenFOAM 14
// case. Empty when it does not exist.
std::string combustionPropertiesFile(const std::string& constantDir, const std::string& suffix = "");
// The model of such a file: combustionModel, else OpenFOAM 14's reactionModel.
std::string combustionModelName(const Dictionary& d, const std::string& fallback);
// The ESI release whose forms apply (set from the banner when a command
// starts; 0: v1912's).
void setEsiVersion(int version);
// OptimisationSwitches of the case's controlDict that change v2412 results:
// useCombinedWallPatch (cellDistFuncs, default 1). Read when a command
// starts.
void readOptimisationSwitches(const std::string& caseDir);
bool useCombinedWallPatch();
int esiVersion();
// The steady OpenFOAM Foundation run maps to a solver that runs every
// PIMPLE nCorrectors pressure corrector of an iteration as OpenFOAM 13's
// SIMPLE mode does (buoyant fluids); otherwise one corrector is run, with
// a notice.
void setFoundationSteadyCorrectors(bool on);
bool foundationSteadyCorrectors();
// The OpenFOAM Foundation isothermalFluid module: no energy equation (the
// thermo is corrected with the energy as read).
void setFoundationIsothermal(bool on);
bool foundationIsothermal();
// v2412's rules apply where v2412 computes something differently from
// v1912: for a case whose banner names v2412 or later (esiVersion(), not a
// Foundation case), or that uses a keyword only v2412 has (interIsoFoam's
// reconstructionScheme, ...; setV2412Dialect).
void setV2412Dialect(bool on);
// v2412 pimpleControl's PIMPLE/finalOnLastPimpleIterOnly (default off): the
// pressure takes its Final solver settings in the last outer iteration only,
// in every solver built on pimpleControl. Read with the case's ESI version.
void setFinalOnLastPimpleIterOnly(bool on);
bool finalOnLastPimpleIterOnly();
bool v2412Dialect();
// A rule an ESI release changed: on for a non-Foundation case written by
// that release or a later one (esiVersion()), and wherever v2412's rules
// apply without a banner of v2306 or later (VELA_OPENFOAM_DIALECT=v2412, a
// v2412-only keyword). Rules dated this way follow the release that
// changed them, not the v2306 cut of v2412Dialect().
bool esiSince(int release);
// The OpenFOAM version in a file's banner comment ("Version:  v2412" ->
// 2412), 0 when it has none or the file cannot be read. ESI tutorials and
// the files their utilities write carry it.
int bannerVersion(const std::string& path);
// OpenFOAM 13's own discretisation of a Foundation case (its viscous stress
// form, its pressure work div(phi, p/rho), SMALL, the VoF interface
// correction after mesh motion): on unless the
// environment sets VELA_V1912_FORMS (validation gates that check a
// Foundation layout against the same case in v1912 layout).
bool foundationCompressibleForms();
// OpenFOAM 13/14's library forms (thermophysical models, momentum transport,
// SMALL): as foundationCompressibleForms(), and also for OpenFOAM 14's legacy
// applications (foundationLibraryOnly()) and OpenFOAM 13's on OpenFOAM 13
// cases (foundationLegacy()), which keep their own equations but are built
// on OpenFOAM 13/14's libraries.
bool foundationLibraryForms();
// OpenFOAM's SMALL for the case's forms: 1e-15 in v1912, DBL_EPSILON in
// OpenFOAM 13 (e.g. the ddtCorr coupling coefficient |phiCorr|/(|phi| + SMALL)).
inline double openfoamSmall() { return foundationLibraryForms() ? 2.2204460492503131e-16 : 1e-15; }
// A Foundation case's fvModels and fvConstraints (constant/ or system/ of
// `region`) in the OpenFOAM.com fvOptions form, for the types with an
// equivalent: semiImplicitSource (one option per field), meanVelocityForce
// and limitTemperature (their cellZone/cellSet/points selection mapped to
// selectionMode). limitPressure becomes the pMin/pMax(Factor) controls of
// the SIMPLE/PIMPLE dictionary (`pressureControls`), and radiation is
// handled by the applications when constant/radiationProperties exists.
// `untranslated` names the entries with no equivalent.
struct FoundationOptions {
    std::string text;                                                   // fvOptions dictionary text (empty: none)
    std::string source;                                                 // the files read, for messages
    std::vector<std::pair<std::string, std::string>> pressureControls;  // keyword, value
    // fvConstraints `bound` (Foam::bound(field, min)): field, min. Only
    // OpenFOAM Foundation compressibleVoF (p) applies them.
    std::vector<std::pair<std::string, double>> bounds;
    // fvModels `phaseTurbulenceStabilisation` (OpenFOAM 13 multiphaseEuler):
    // phase, alphaInversion. Only that solver applies them.
    std::vector<std::pair<std::string, double>> phaseTurbulenceStabilisation;
    // fvModels `compressible::VoFCavitation`: entry name, file. Only
    // OpenFOAM Foundation compressibleVoF applies them.
    std::vector<std::pair<std::string, std::string>> vofCavitation;
    std::vector<std::string> vofCavitationTypes;  // the type of each vofCavitation entry
    // fvModels `VoFFilmTransfer` of a foamMultiRun compressibleVoF region:
    // entry name, file (the region solver applies it with its film).
    std::vector<std::pair<std::string, std::string>> vofFilmTransfer;
    // fvModels `VoFClouds` of a foamMultiRun compressibleVoF region: entry
    // name, file.
    std::vector<std::pair<std::string, std::string>> vofClouds;
    // fvModels bXiIgnited / constantbXiIgnition: entry name, file. Only
    // OpenFOAM Foundation XiFluid applies them.
    std::vector<std::pair<std::string, std::string>> bXiIgnition;
    // OpenFOAM 14 bXiKernelCorr: entry name, file.
    std::vector<std::pair<std::string, std::string>> bXiKernelCorr;
    // OpenFOAM 14 viscousHeating with a `phase` (XiFluid's unburnt or burnt
    // gas): entry name, phase.
    std::vector<std::pair<std::string, std::string>> phaseViscousHeating;
    // fvModels `radiation` (with constant/radiationProperties): OpenFOAM 13
    // corrects the radiation model while it assembles the energy equation.
    bool radiation = false;
    // fvModels parcelCloud (the OpenFOAM 13 Lagrangian library's coupled
    // parcel cloud): entry names. Only OpenFOAM Foundation `fluid`
    // (single region, transient) applies them.
    std::vector<std::string> parcelClouds;
    std::vector<std::string> untranslated;
};
FoundationOptions foundationFvOptions(const std::string& caseDir, const std::string& region = "");
// constant/dynamicMeshDict, with an OpenFOAM Foundation `mover { type
// motionSolver; ... }` in its v1912 dynamicMotionSolverFvMesh form.
Dictionary readDynamicMeshDict(const std::string& file, const ParseOptions& po);
// constant/phaseProperties of a multiphase Euler case; in an OpenFOAM
// Foundation case without a phase system `type`, the v1912
// reactingMultiphaseEulerFoam form (basicMultiphaseSystem) of it and of
// constant/momentumTransfer and constant/heatTransfer.
Dictionary readFoundationPhaseProperties(const std::string& constantDir, const ParseOptions& po);
// An in-memory start time that replaces the case's files for the solvers
// built while it is set: adaptive mesh refinement rebuilds the solver on
// the changed mesh from the mapped fields. startTimeDir returns its time,
// Case::readMesh its mesh and Case::readField / hasField read the fields of
// that time from `fieldDir`.
struct CaseOverlay {
    TimeDir time;
    PolyMesh mesh;
    MeshExtras extras;
    std::string fieldDir;
};
void setCaseOverlay(std::shared_ptr<const CaseOverlay> overlay);
const CaseOverlay* caseOverlay();

// Makes readControlDict replace the controlDict functions with these
// entries (case-file text, as -postProcess -func builds; empty: none).
void setFunctionsOverride(const std::string& entries);
// postProcess -dict <file>: the function objects are the file's `functions`
// (path relative to the case); "" for controlDict's.
void setFunctionsDictFile(const std::string& path);

// ---- system/fvSchemes, system/fvSolution --------------------------------------

// Scheme for `term` in sub-dictionary `section` ("divSchemes", "div(phi,U)"),
// falling back to the section's "default" entry. Throws if neither exists.
const TokenList& schemeFor(const Dictionary& fvSchemes, const std::string& section, const std::string& term);

// Solver settings for a field in fvSolution/solvers (regex keys honoured,
// e.g. "(U|k|epsilon)Final"). Throws if not found.
const Dictionary& solverDict(const Dictionary& fvSolution, const std::string& field);

// Relaxation factor for a field or equation: relaxationFactors/{fields,equations}/<name>,
// then the old flat layout relaxationFactors/<name>, then the section's "default".
// Returns `deflt` if none is set.
double relaxationFactor(const Dictionary& fvSolution, const std::string& kind /* "fields"|"equations" */,
                        const std::string& name, double deflt = 1.0);

// ---- constant/ -------------------------------------------------------------------

struct TransportProperties {
    std::string model = "Newtonian";  // transportModel / viscosityModel
    double nu = 0;                    // kinematic viscosity [m^2/s]
    std::string file;                 // file it was read from
    Dictionary dict;
};

// constant/physicalProperties (OpenFOAM.org 10+) or constant/transportProperties.
TransportProperties readTransportProperties(const std::string& caseDir);

// A multiphase solver's constant/transportProperties. OpenFOAM Foundation
// cases (foundationDialect) keep it as constant/phaseProperties (phases,
// sigma, ...) with one constant/physicalProperties.<phase> per phase; those
// are read into the v1912 layout: a sub-dictionary per phase (or, with
// phasesAsDicts, multiphaseInterFoam's `phases ( <name> { ... } ... )`),
// viscosityModel given as transportModel. `file` is set to the file read.
Dictionary readPhaseTransportProperties(const std::string& caseDir, const ParseOptions& po, std::string& file,
                                        bool phasesAsDicts = false);

struct TurbulenceProperties {
    std::string simulationType = "laminar";  // laminar | RAS | LES
    std::string model;                       // "kEpsilon", "kOmegaSST", ... (empty if laminar)
    bool turbulence = true;
    bool printCoeffs = false;
    Dictionary coeffs;  // <model>Coeffs if present
    // OpenFOAM 13 nonUnityLewisEddyDiffusivity: the turbulent Schmidt
    // number (0: unity Lewis number).
    double Sct = 0;
    // OpenFOAM 13 eddyDiffusivity, nonUnityLewisEddyDiffusivity and Fourier:
    // the heat flux is -fvc::laplacian(kappaEff, T) with an implicit
    // laplacianCorrection(alphaEff, he), not fvm::laplacian(alphaEff, he).
    bool temperatureGradientHeatFlux = false;
    std::string file;
    Dictionary dict;
};

// constant/momentumTransport (OpenFOAM.org 8+) or constant/turbulenceProperties.
// Returns laminar if neither file exists.
// constant/<region>/... in a region of a multi-region case.
TurbulenceProperties readTurbulenceProperties(const std::string& caseDir, const std::string& region = "");
// The same from a given file (an Euler-Euler phase's
// constant/turbulenceProperties.<phase>); laminar when file is empty.
TurbulenceProperties readTurbulencePropertiesFile(const std::string& file, const std::string& caseDir);

// ---- whole case -------------------------------------------------------------------

class Case {
public:
    explicit Case(std::string caseDir, std::string region = "");

    // Case root: system/ and constant/ dictionaries.
    const std::string& dir() const { return dir_; }
    // Where the mesh and time directories live: the case root, or
    // <case>/processor<rank> in a decomposed (-parallel) run.
    const std::string& dataDir() const { return dataDir_; }
    // Region of a multi-region case ("" for a single-region case) and its
    // constant/ directory (constant/<region>).
    const std::string& region() const { return region_; }
    std::string constantDir() const { return region_.empty() ? dir_ + "/constant" : dir_ + "/constant/" + region_; }
    const ParseOptions& parseOptions() const { return parse_; }

    const ControlDict& control() const { return control_; }
    // OpenFOAM raises timePrecision at run time when a write-time name would
    // not tell neighbouring times apart (Time::operator++).
    void setTimePrecision(int p) { control_.timePrecision = p; }
    // Time::readDict turns compression off for binary output (solvers; the
    // utility gates expect compressed binary files).
    void setWriteCompression(bool c) { control_.writeCompression = c; }
    // User time units per second (crank-angle engine time: 6 rpm): time
    // directory names, and the value and time steps of uniform/time, are in
    // user time; the times passed to writeTime are in seconds.
    void setUserTimeScale(double s) { userScale_ = s; }
    double userTimeScale() const { return userScale_; }
    const Dictionary& fvSchemes() const { return fvSchemes_; }
    const Dictionary& fvSolution() const { return fvSolution_; }
    // Re-read system/ files (runTimeModifiable).
    void reloadSystem();

    // Reads constant/polyMesh. Patch metadata is kept for field reading.
    const PolyMesh& readMesh(bool validate = true);
    // The mesh readMesh read.
    const PolyMesh& polyMesh() const { return mesh_; }
    // The polyMesh directory readMesh read (constant/polyMesh unless the
    // mesh is in a time directory, see io::meshInstanceDir).
    const std::string& meshDir() const { return meshDir_; }
    const MeshExtras& meshExtras() const { return extras_; }

    // Read <time>/<name>; the mesh must have been read first.
    FieldData readField(const std::string& name, const std::string& time) const;
    // A field file's dimensions alone: no check against the current mesh,
    // whose size a refined run has changed since the file was written.
    DimensionSet readFieldDimensions(const std::string& name, const std::string& time) const;
    bool hasField(const std::string& name, const std::string& time) const;

    // Write fields into <case>/<timeName>/ plus uniform/time, using the
    // controlDict write options unless `opts` is given. deltaT0: the
    // previous time step (<= 0: deltaT), written as OpenFOAM's Time does.
    void writeTime(double t, const std::vector<const FieldData*>& fields, long long timeIndex = 0, double deltaT = 0,
                   double deltaT0 = 0) const;
    void writeTime(double t, const std::vector<const FieldData*>& fields, const WriteOptions& opts,
                   long long timeIndex = 0, double deltaT = 0, double deltaT0 = 0) const;

    // Write fields into <case>/<timeName>/<sub>/ (location "<timeName>/<sub>"),
    // e.g. v2412's finite-area/ subdirectory; no uniform/time.
    void writeSubFields(double t, const std::string& sub, const std::vector<const FieldData*>& fields) const;

    // Delete old time directories beyond controlDict purgeWrite.
    void purgeOldTimes() const;

    // Create the empty "<case>.foam" file that ParaView uses to open a case.
    void writeParaViewStub() const;

private:
    std::string dir_;
    std::string dataDir_;
    std::string region_;
    ParseOptions parse_;
    ControlDict control_;
    double userScale_ = 1;
    Dictionary fvSchemes_;
    Dictionary fvSolution_;
    PolyMesh mesh_;
    MeshExtras extras_;
    std::vector<label> patchSizes_;
    bool meshRead_ = false;
    std::string meshDir_;
};

}  // namespace vela::io
