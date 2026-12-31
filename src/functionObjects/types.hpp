// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Function object types implemented in src/functionObjects (internal
// header; the public interface is vela/functionObjects/function_object.hpp).

#include <array>
#include <cmath>
#include <deque>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <set>

#include "../fv/coded/coded_library.hpp"
#include "cell_point_face.hpp"
#include "point_interpolation.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/lagrangian/cloud13.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/mesh_to_mesh.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/external_coupled.hpp"
#include "zone_sub_mesh.hpp"

namespace vela::utilities {
struct MeshSubset;
}  // namespace vela::utilities

namespace vela::functionObjects {

// forces / forceCoeffs (OpenFOAM forces and forceCoeffs, incompressible):
//   pressure force  sum (rhoInf p - pRef) Sf
//   viscous force   sum Sf & (-rhoInf nuEff dev(twoSymm(grad(U))))
//   moments         sum (Cf - CofR) x f
// forces writes force.dat and moment.dat, forceCoeffs coefficient.dat, every
// time they execute (as OpenFOAM v1912), with Cd, Cs, Cl along dragDir, liftDir x dragDir and liftDir,
// CmRoll, CmPitch, CmYaw about the same axes, and the front/rear split
// C(f) = C/2 + Cm, C(r) = C/2 - Cm.
class Forces : public FunctionObject {
public:
    // rigidBody: OpenFOAM 13's rigidBodyForces (the moments about the
    // current origin of the rigidBodyMotion body `body`).
    Forces(Host& host, std::string name, const io::Dictionary& dict, bool coeffs, bool rigidBody = false,
           const std::string& logType = "");
    std::string type() const override { return coeffs_ ? "forceCoeffs" : rigidBody_ ? "rigidBodyForces" : "forces"; }
    void execute() override;
    bool supportsMeshChange() const override { return true; }
    // OpenFOAM 13/14 forces, forceCoeffs and rigidBodyForces write a row at
    // the start time (functionObject executeAtStart defaults to yes).
    bool foundationExecuteAtStart() const override { return true; }
    void releaseMesh() override;
    void attachMesh() override;

    void write() override;

protected:
    void setFaces();
    void createFields();
    void calculate();
    void distribute();
    void addPorosity();
    void initialiseBins(const std::vector<Vec3>& porousCentres);
    label bin(const Vec3& d) const;
    void writeForces();
    void writeForcesFoundation(const Vec3& fp, const Vec3& fv, const Vec3& fo, const Vec3& mp, const Vec3& mv,
                               const Vec3& mo);
    void writeForces13();
    void writeBinsFoundation();
    Vec3 currentCofR() const;
    void writeBins();
    void writeCoefficients();
    void writeCoefficientsFoundation();
    io::FieldData vectorFieldData(const std::string& name, const std::vector<Vec3>& cells,
                                  const std::vector<Vec3>& faces, const io::DimensionSet& dims) const;

    bool coeffs_;
    // OpenFOAM 13 forces/rigidBodyForces: computed and written by the write
    // control (execute does nothing), one <type>.dat file.
    bool of13_ = false;
    bool rigidBody_ = false;
    std::string body_;
    std::vector<label> patches_;
    std::string pName_, UName_;
    // directForceDensity: the force per area is the field fDName_.
    bool direct_ = false;
    std::string fDName_ = "fD";
    scalar rhoInf_ = 1, pRef_ = 0;
    std::string rhoName_ = "rho";
    // Compressible: p in Pa, viscous stress from mu + rho nut.
    bool rhoField_ = false;
    bool mixture_ = false;  // interFoam: p in Pa, rho*nuEff of the mixture
    Array<scalar> muEffB_;
    Vec3 CofR_{};
    // OpenFOAM v2412 forces/forceCoeffs (rewritten after v1912): a
    // coordinate system (axes_ its columns e1 e2 e3, origin CofR_) in
    // which the sums are written, files written at write times, the
    // coefficient selection (sorted names), no bins.
    bool v2412_ = false;
    Vec3 axes_[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    bool coeffActive_[12] = {};
    Vec3 local(const Vec3& v) const;
    void readCoordinateSystem2412(const io::Dictionary& dict);
    void logForces2412();
    void writeForces2412();
    void coefficients2412(Vec3 out[12]) const;
    scalar magUInf_ = 1, lRef_ = 1, Aref_ = 1;
    Vec3 dragDir_{}, liftDir_{}, sideDir_{};
    Vec3 pitchAxis13_{};  // OpenFOAM 13/14 forceCoeffs: the pitchAxis entry
    Array<label> faces_;
    Array<scalar> sums_;  // device: force and moment sums, pressure then viscous
    Array<scalar> work_;  // device: per-face contributions, 12 per face
    Vec3 forceP_{}, forceV_{}, momentP_{}, momentV_{};
    bool headerWritten_[2] = {false, false};
    // porosity: the forces of the porosity models on the fluid in their
    // cells. Bins (binData nBin > 1) along binDir_ from binMin_ by binDx_;
    // force_[k][bin] and moment_[k][bin], k = pressure, viscous, porous.
    bool porosity_ = false;
    label nBin_ = 1;
    scalar binMin_ = 0, binMax_ = 0, binDx_ = 0;
    bool binMinSet_ = false, binMaxSet_ = false;
    Vec3 binDir_{1, 0, 0};
    bool binCumulative_ = false, binsReady_ = false, warnedNoPorosity_ = false;
    bool binHeaders_[2] = {false, false}, coeffBinHeaders_[6] = {false, false, false, false, false, false};
    std::vector<Vec3> force_[3], moment_[3];
    // writeFields: force and moment per cell (porous zones) and boundary
    // face (the patches), OpenFOAM's <name>:force and <name>:moment.
    bool writeFields_ = false;
    std::vector<Vec3> fieldForceCells_, fieldForceFaces_, fieldMomentCells_, fieldMomentFaces_;
    std::unique_ptr<fv::volVectorField> forceField_, momentField_;
    io::DimensionSet forceDims_, momentDims_;
    std::unique_ptr<fv::volVectorField> forceCoeffField_, momentCoeffField_;  // forceCoeffs only
    io::DimensionSet coeffDims_;
};

// propellerInfo (OpenFOAM v2412): the forces of the propeller patches as
// open-water coefficients (J, KT, 10 KQ, eta0) per execution in
// propellerPerformance.dat, and at write times the velocity on a sample
// disk (rings r1..r2, nTheta points each, in the cylindrical system of the
// rotation axis) as wake.dat, axialWake.dat and a vtk surface. URef may be
// functionObjectValue of this object's own UzMean (the disk's mean axial
// velocity of the same execution).
class PropellerInfo : public Forces {
public:
    PropellerInfo(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "propellerInfo"; }
    void execute() override;
    void write() override;

private:
    Vec3 local(const Vec3& v) const;   // Cartesian components in (e1, e2, e3)
    Vec3 global(const Vec3& v) const;  // the inverse, without the origin
    void setDisk();
    void findDiskCells();
    std::vector<Vec3> diskU() const;
    scalar meanOverDisk(const std::vector<scalar>& v) const;
    scalar URef() const;
    void writePerformance();
    void writeWakeFiles(const std::vector<Vec3>& U, const std::vector<Vec3>& Ur, scalar URef);

    scalar radius_ = 0, n_ = 0;
    Vec3 origin_{}, e1_{}, e2_{}, e3_{};
    std::unique_ptr<fv::Function1<scalar>> URefFn_;
    std::string URefResult_;  // functionObjectValue of this object: the result's name
    bool writePerformance_ = true, writeWake_ = true, errorOnNotFound_ = false;
    std::string interpolation_ = "cell", surfaceWriter_;
    bool surfaceAscii_ = false;
    scalar nanValue_ = scalar(-1e300);
    label nTheta_ = 0, nRadial_ = 0;
    scalar r1_ = 0, r2_ = 0;
    std::vector<Vec3> points_;
    std::vector<std::vector<label>> faces_;
    std::vector<label> cells_;
    std::vector<char> mask_;
    bool cellsFound_ = false;
    bool writeToFile_ = true;
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    std::map<std::string, scalar> resultsByName_;
};

// scalarTransport: a passive scalar s (field name `field`, default "s")
// carried by the flux, ddt(s) + div(phi, s) - laplacian(D, s) = 0, with a
// constant D or D = alphaD nu + alphaDt nut. Solved after each time step,
// nCorr times, with fvSolution/solvers/<field> and the case schemes.
class ScalarTransport : public FunctionObject {
public:
    ScalarTransport(Host& host, std::string name, const io::Dictionary& dict);
    ~ScalarTransport() override;
    std::string type() const override { return "scalarTransport"; }
    void execute() override;
    void write() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField& field() const { return *s_; }

private:
    io::FieldData ddt0Data() const;
    std::string fieldName_, phiName_, schemesField_;
    io::FieldData data_;
    std::unique_ptr<fv::volScalarField> s_;
    bool constantD_ = false;
    scalar D_ = 0, alphaD_ = 1, alphaDt_ = 1;
    label nCorr_ = 0;
    bool registered_ = false;  // s_ is in the field registry
    // OpenFOAM v2412 (v2412 banner): the object writes s itself after
    // executing, and the corrector loop stops below tol_ (default 1).
    bool v2412Write_ = false;
    bool v2412Tolerance_ = false;
    scalar tol_ = 1;
    // Two-phase form (phase keyword): the phase fraction field and the
    // compressed phase flux (v1912 interFoam's alphaPhiUn, always zero).
    std::string phaseName_ = "none", phasePhiName_ = "alphaPhiUn";
    // The object's own fvOptions (null when it has none).
    // OpenFOAM 13 (Foundation cases): the case's fvModels also act on s.
    fv::FvOptions* foundationOptions() const;
    std::unique_ptr<fv::FvOptions> fvOptions_;
};

// phaseScalarTransport (OpenFOAM 13/14): a phase-intensive passive scalar
// s.<phase> carried by the phase flux alphaPhi.<phase> of a two-phase VoF
// solver, ddt(alpha, s) + div(alphaPhi, s) - laplacian(alpha_f D_f, s) = 0
// with residualAlpha stabilisation; also writes alpha*s as alpha<S>.
class PhaseScalarTransport : public FunctionObject {
public:
    PhaseScalarTransport(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "phaseScalarTransport"; }
    void execute() override;
    void write() override {}
    std::vector<io::FieldData> writeData() const override { return {}; }

private:
    std::string fieldName_, phaseName_, alphaName_, alphaPhiName_, schemesField_, solverField_;
    io::FieldData data_;
    std::unique_ptr<fv::volScalarField> s_;
    int diffusivity_ = 2;  // 0 none, 1 constant, 2 viscosity
    scalar D_ = 0, alphal_ = 1, alphat_ = 1, residualAlpha_ = 0;
    bool writeAlphaField_ = true;
    Array<scalar> alpha0_;  // alpha at the start of the step
};

// electricPotential (OpenFOAM v2412): the electric potential V (default
// field electricPotential:V, read from the start time) of -laplacian(sigma,
// V) = 0 with sigma constant or the phase-fraction-weighted conductivity
// (phases), relaxed and solved nCorr times (stopping once the initial
// residual is below tolerance). Writes V, with writeDerivedFields the
// current density J = -sigma grad(V) and the free-charge density
// rho = div(epsilon0 epsilonr (-grad V)), with electricField E = -grad(V),
// and electrostaticDeposition:h when V has electrostaticDeposition walls.
// graphFunctionObject (OpenFOAM v2412): the results of other function
// objects against time, written as an SVG graph at every write.
// foamReport (OpenFOAM v2412): a text template filled with run information
// (built-ins, log matches, dictionary entries, results) at every write.
class FoamReport : public FunctionObject {
public:
    FoamReport(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "foamReport"; }
    void execute() override {}
    void write() override;

private:
    struct Model {
        std::string type, path, object, sectionSeparator, separator = " ";
        bool lastMatch = true;
        std::map<std::string, std::string> entries;  // cleaned key -> value
    };
    struct Key {
        std::string name;
        int model = -1;  // -1: a built-in
        std::vector<std::size_t> lines;
    };
    bool substitute(const Model& m, const std::string& key, std::string& line) const;
    std::string templateFile_, extension_;
    std::vector<Model> models_;
    std::vector<Key> keys_;
    std::vector<std::string> lines_;
    std::map<std::string, std::string> builtins_;
    int precision_ = 6;
    bool debugKeys_ = false;
};

class GraphFunctionObject : public FunctionObject {
public:
    GraphFunctionObject(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "graphFunctionObject"; }
    void execute() override;
    void write() override;

private:
    struct Curve {
        std::string object, entry, title, colour, dashes;
        std::vector<std::size_t> columns;  // into values_, one per component
    };
    static long long axis(bool logScale, double& lo, double& hi, double& tick);
    std::vector<Curve> curves_;
    std::vector<double> times_;
    std::vector<std::vector<double>> values_;
    double xMin_ = 0, xMax_ = 0, yMin_ = 0, yMax_ = 0;
    std::string xlabel_, ylabel_;
    label width_ = 800, height_ = 600, strokeWidth_ = 2, precision_ = 6;
    bool logScaleX_ = false, logScaleY_ = false, drawGrid_ = true;
};

class ElectricPotential : public FunctionObject {
public:
    ElectricPotential(Host& host, std::string name, const io::Dictionary& dict);
    ~ElectricPotential() override;
    std::string type() const override { return "electricPotential"; }
    void execute() override;
    std::vector<io::FieldData> writeData() const override;
    // Public for nvcc device lambdas.
    fv::volScalarField mixture(const std::vector<scalar>& values, scalar single, const std::string& name) const;

private:
    std::string Vname_, Ename_;
    io::FieldData data_;
    std::unique_ptr<fv::volScalarField> V_;
    std::vector<std::string> phases_;
    std::vector<scalar> sigmas_, epsilonrs_;
    scalar sigma_ = 1, epsilonr_ = 1, tol_ = 1;
    label nCorr_ = 1;
    bool writeDerived_ = false, electricField_ = false, registered_ = false;
    std::vector<std::string> registeredPhases_;  // added to the field registry here
};

// OpenFOAM 13 and v2412 age: the mean age of the fluid, div(phi, age) ==
// rho (or 1 for a volumetric flux), with optional laminar plus turbulent
// diffusion, solved to steady state at each execution from zero (or the age
// file of the current time). Walls are zeroGradient, other patches
// zeroInletOutlet (OpenFOAM 13) or inletOutlet with inletValue 0 (v2412).
class Age : public FunctionObject {
public:
    Age(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "age"; }
    void execute() override;
    void write() override;
    bool foundationExecuteAtStart() const override { return true; }

private:
    io::FieldData ageData(const std::vector<double>& internal) const;
    std::string phiName_, rhoName_, schemesField_;
    label nCorr_ = 5;
    bool diffusion_ = false;
    scalar tolerance_ = 1e-5;
    std::unique_ptr<fv::volScalarField> age_;
    io::FieldData data_;
};

// OpenFOAM 13 and v2412 comfort (EN ISO 7730): predicted mean vote PMV,
// predicted percentage of dissatisfied PPD and draught rating DR from T and
// U; v2412 also clamps the cloth temperature to [10, 40] degC at each
// iteration and writes the operative temperature Top.
class Comfort : public FunctionObject {
public:
    Comfort(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "comfort"; }
    void execute() override;
    void write() override;
    bool foundationExecuteAtStart() const override { return true; }

private:
    scalar clothing_ = 0, metabolicRate_ = 0.8, extWork_ = 0, relHumidity_ = 0.5, pSat_ = 0, Trad_ = 0;
    bool TradSet_ = false, meanVelocity_ = false;
    scalar tolerance_ = 1e-4;
    label maxClothIter_ = 100;
    scalar Icl_ = 0, fcl_ = 0;
    std::unique_ptr<fv::volScalarField> PMV_, PPD_, DR_, Top_;
};

// energyTransport (single phase, incompressible): rhoCp (ddt(T) +
// div(phi, T)) - laplacian(kappa + rhoCp nut/Prt, T) = 0 with rhoCp =
// rhoInf Cp, solved like scalarTransport.
class EnergyTransport : public FunctionObject {
public:
    EnergyTransport(Host& host, std::string name, const io::Dictionary& dict);
    // Multiphase form (phaseThermos, mass flux phi): rho Cp from the
    // mixture density and the phase-fraction-weighted Cp. Public only
    // because nvcc device lambdas cannot sit in private members.
    fv::volScalarField mixtureCp() const;
    void executeMultiphase();
    ~EnergyTransport() override;
    std::string type() const override { return "energyTransport"; }
    void execute() override;
    std::vector<io::FieldData> writeData() const override;
    // Public because nvcc does not allow device lambdas in private member
    // functions.
    void addViscousDissipation(fv::fvScalarMatrix& M, const std::string& UName, scalar rho) const;

private:
    std::string fieldName_, phiName_, schemesField_, rhoName_;
    io::FieldData data_;
    std::unique_ptr<fv::volScalarField> s_;
    scalar Cp_ = 0, kappa_ = 0, rhoInf_ = 0, Prt_ = 1;
    label nCorr_ = 0;
    // phaseThermos: phase-fraction field names with their Cp and kappa, in
    // dictionary order; rhoCp of the previous execution (OpenFOAM's
    // rhoCp_.oldTime()).
    std::vector<std::string> phaseNames_;
    std::vector<scalar> Cps_, kappas_;
    Array<scalar> rhoCp_;
    // fvOptions viscousDissipation (multiphase form only): the heating
    // rho nuEff dev(twoSymm(grad U)) && grad U, rho a field or rhoInf.
    bool viscousDissipation_ = false;
    std::string vdU_ = "U", vdRho_ = "none";
    scalar vdRhoInf_ = 0;
    // fvOptions viscousDissipation sources: their velocity name and rhoInf.
    std::vector<std::pair<std::string, scalar>> dissipation_;
    double relax_ = 0;         // the field's equation relaxation factor
    bool registered_ = false;  // s_ is in the field registry
};

// solverInfo (OpenFOAM v1912 solverInfo.dat: solver name, initial and final
// residuals, iterations and convergence of the first solve of each field in
// the time step) and residuals (residuals.dat with the initial residual of
// each field component, the OpenFOAM.org layout).
class SolverInfo : public FunctionObject {
public:
    SolverInfo(Host& host, std::string name, const io::Dictionary& dict, bool residualsOnly);
    std::string type() const override { return residualsOnly_ ? "residuals" : "solverInfo"; }
    bool supportsMeshChange() const override { return true; }
    bool foundationExecuteAtStart() const override { return residualsOnly_; }
    void execute() override;
    void write() override;

private:
    bool rowsAtExecute() const;
    void writeRow();
    void initialiseResiduals();

public:
    std::vector<io::FieldData> writeData() const override;

private:
    double storedDigits(double x) const;
    bool residualsOnly_;
    bool writeResidualFields_ = false;
    bool residualsInitialised_ = false;
    std::vector<std::string> residualFields_;  // registered "initialResidual:<field>" names
    std::vector<std::string> userFields_;      // as listed
    std::vector<std::string> fields_;
    bool headerWritten_ = false;
    std::vector<std::string> columnFields_;  // fields in the header
    // The Foundation's residuals: the columns of each listed field, in the
    // listed order, known before any solve.
    bool foundation_ = false;
    std::vector<std::vector<std::string>> columnNames_;
};

// yPlus (wall patches): from the nut wall function where there is one
// (nutkWallFunction: Cmu^0.25 y sqrt(k)/nu; nutUBlendedWallFunction:
// y u_tau/nu), else y sqrt(nuEff |snGrad(U)|)/nu, with y the near-wall
// distance. Writes the yPlus field and yPlus.dat (min, max, arithmetic
// average per patch).
// wallShearStress: -(Sf/|Sf|) & devReff on wall patches (or `patches`),
// written as a field plus min/max per patch in wallShearStress.dat.
// externalCoupled in single-region solvers: vela/solvers/external_coupled.hpp
// on the solver's own region (region0; no region level in the
// communications directory), run by the function object list's execute
// control. Stops the external program asks for end the run as v1912's
// Time::stopAt (after the next time step).
class ExternalCoupledFunctionObject : public FunctionObject {
public:
    ExternalCoupledFunctionObject(Host& host, std::string name, const io::Dictionary& dict);
    ~ExternalCoupledFunctionObject() override;
    std::string type() const override { return "externalCoupled"; }
    void execute() override;
    void end() override;

private:
    std::unique_ptr<solvers::ExternalCoupled> coupled_;
};

class WallFunctionObject : public FunctionObject {
public:
    enum class Kind { yPlus, wallShearStress, wallHeatFlux };
    WallFunctionObject(Host& host, std::string name, const io::Dictionary& dict, Kind kind);
    std::string type() const override {
        return kind_ == Kind::yPlus ? "yPlus" : kind_ == Kind::wallShearStress ? "wallShearStress" : "wallHeatFlux";
    }
    void execute() override;
    void write() override;
    // OpenFOAM 13 runs it at the start time too (0/wallShearStress, 0/yPlus
    // or 0/wallHeatFlux, the first rows of its file), before the function
    // objects that use it.
    bool foundationExecuteAtStart() const override { return true; }
    bool supportsMeshChange() const override { return kind_ != Kind::wallHeatFlux; }
    void releaseMesh() override;
    void attachMesh() override { makeFields(); }

private:
    void makeFields();
    void computeYPlus();
    void computeWallShearStress();
    void computeWallHeatFlux();
    void reportWallHeatFlux();
    // Compressible solvers: the wall kinematic viscosity mu/rho and the
    // effective dynamic viscosity mu + rho nut, per boundary face.
    void wallViscosities(std::vector<scalar>& nuW, std::vector<scalar>& muEff) const;

    Kind kind_;
    std::vector<label> patches_;
    Array<scalar> y_;                        // near-wall distance per boundary face
    std::vector<std::string> nutPatchType_;  // per patch
    std::unique_ptr<fv::volScalarField> yPlus_;
    std::unique_ptr<fv::volVectorField> tau_;
    std::unique_ptr<fv::volScalarField> q_;  // wallHeatFlux
    std::string qrName_ = "qr";
    bool writeFields_ = true;  // wallShearStress writeFields (OpenFOAM v2412)
    bool headerWritten_ = false;
    // wallHeatFlux in icoReactingMultiphaseInterFoam (OpenFOAM v2412): no
    // single thermo; q = kappaEff snGrad(T) with the phase mixture's kappaEff.
    bool multiphase_ = false;
    // The phase of OpenFOAM 13's multiphaseEuler yPlus(phase=...) (its y+)
    // or wallHeatFlux with "phase" (wallHeatFlux.<phase> from that phase's
    // transport).
    std::string phase_;
};

// The cell of each point on this processor: -1 if another processor holds
// it, -2 if no processor does (outside the mesh). See field_functions.cpp.
std::vector<label> findCells(const Host& host, const std::vector<Vec3>& points);

// A plane's point and normal from a pointAndNormal dictionary. Every
// OpenFOAM version also reads the older names basePoint and normalVector.
inline Vec3 planeEntry(const io::Dictionary& pn, const char* key, const char* old) {
    return !pn.found(key) && pn.found(old) ? pn.get<Vec3>(old) : pn.get<Vec3>(key);
}
inline Vec3 planePoint(const io::Dictionary& pn) { return planeEntry(pn, "point", "basePoint"); }
inline Vec3 planeNormal(const io::Dictionary& pn) { return planeEntry(pn, "normal", "normalVector"); }

// A faceZone's faces in FvMesh numbering (empty faces and the higher-ranked
// side of processor faces left out) and their flipMap signs (-1 flipped).
struct ZoneFaces {
    std::vector<label> faces;
    std::vector<double> signs;
};
ZoneFaces zoneFvFaces(const Host& host, const io::Zone& zone, const std::string& file, const std::string& scope,
                      const std::string& what);

// fieldMinMax: minimum and maximum of each field over the cells and the
// boundary faces (not empty patches; processor patches with the neighbour
// cells' values, as OpenFOAM), with their locations
// (cell or face centres). `mode magnitude` (default) reports mag() of
// vectors; `mode component` reports the vector itself, chosen as OpenFOAM
// v1912 does (the first value whose every component is below, or above,
// the current one). The scan for scalars and magnitudes runs on the device.
class FieldMinMax : public FunctionObject {
public:
    FieldMinMax(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "fieldMinMax"; }
    bool foundationExecuteAtStart() const override { return true; }
    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override {
        skipFace_ = Array<int>();
        procFace_ = Array<label>();
        procGhost_ = Array<label>();
        ghostOfBoundary_.clear();
    }
    void attachMesh() override { setSkipFaces(); }
    void execute() override {}
    void write() override;

private:
    void setSkipFaces();
    std::vector<std::string> fields_;
    bool component_ = false, location_ = true;
    Array<int> skipFace_;  // per boundary face: 1 on empty patches
    // Boundary faces of processor patches and their neighbour (ghost) cells.
    Array<label> procFace_, procGhost_;
    std::vector<label> ghostOfBoundary_;  // per boundary face: ghost index on processor patches, else -1
    bool headerWritten_ = false;
};

// probes: the cell value of each field at fixed points (the cell containing
// the point, as OpenFOAM's default `cell` interpolation), one file per field
// in OpenFOAM's probes layout. Points outside the mesh are written as
// -1e+300 and marked "# Not Found".
class Probes : public FunctionObject {
public:
    // patch: patchProbes (the nearest point on the `patches`, sampled with
    // that face's boundary value).
    Probes(Host& host, std::string name, const io::Dictionary& dict, bool patch = false);
    std::string type() const override { return patch_ ? "patchProbes" : "probes"; }
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override {}
    void write() override;
    // probes find their cells again on a new mesh (OpenFOAM v1912).
    bool supportsMeshChange() const override { return !patch_; }
    void releaseMesh() override;
    void attachMesh() override;

protected:
    // Rows of `field`: 0 the sampled values, 1 the values in `vals` (set
    // here, 3 per probe), 2 none (header only).
    virtual int rowMode(const std::string& field, std::vector<scalar>& vals) const {
        (void)field;
        (void)vals;
        return 0;
    }
    template <class T>
    std::vector<T> sample(const fv::VolField<T>& f) const;
    // Samples a field given as host cell and boundary-face values (probes
    // in cells only, not patchProbes).
    std::vector<scalar> sample(const std::vector<scalar>& cells, const std::vector<scalar>& boundary) const;
    void locate(bool newMesh);

    std::vector<std::string> fields_;
    std::vector<Vec3> points_;
    bool patch_ = false;
    // OpenFOAM fixedLocations (default true): on a moving mesh the probe
    // cells are found again after each motion; false keeps the start cells.
    bool fixedLocations_ = true;
    long long locatedAt_ = -1;        // time index of the last search on a moving mesh
    std::vector<label> cells_;        // -1 where this processor does not hold the point
    std::vector<label> faces_;        // patchProbes: boundary face index (FvMesh), -1 if not here
    std::vector<bool> found_;         // on any processor
    bool includeOutOfBounds_ = true;  // v2412: columns of probes found nowhere
    Array<label> deviceCells_;
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    std::vector<CellPointInterpolation::Weights> weights_;
    std::map<std::string, bool> headerWritten_;
    void openStartFiles();
    void writeEsiHeader(const std::string& f, std::ostream& os);
    std::set<std::string> laterFields_;  // made by other function objects
};

// thermoCoupleProbes: probes whose T is a thermocouple bead (diameter d,
// density rho, heat capacity Cp, emissivity epsilon) heated by convection
// from the fluid (Whitaker sphere correlation) and by the radiation field G,
// integrated over one time step whenever the object executes or writes (at
// most once a step), as OpenFOAM v1912. Other fields: header only.
class ThermoCoupleProbes : public Probes {
public:
    ThermoCoupleProbes(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "thermoCoupleProbes"; }
    void execute() override { advance(); }
    void write() override {
        advance();
        Probes::write();
    }
    // At a write time, after this step's heating (OpenFOAM writes the state
    // after the function objects run).
    void afterStep() override {
        if (host_.writeTime()) writeData();
    }
    std::string stateEntry() const override;

protected:
    int rowMode(const std::string& field, std::vector<scalar>& vals) const override;

private:
    void advance();
    void syncTc();
    void solveOde(const std::function<void(const std::vector<double>&, std::vector<double>&)>& f, double xStart,
                  double xEnd, double dxTry, std::vector<double>& y) const;
    struct OdeSettings {
        std::string solver;
        double absTol = 1e-15, relTol = 1e-4;
        int maxSteps = 10000;
        double safeScale = 0.9, alphaInc = 0.2, alphaDec = 0.25, minScale = 0.2, maxScale = 10;
    } ode_;
    double rho_ = 0, Cp_ = 0, d_ = 0, epsilon_ = 0;
    std::string radiationField_;
    std::vector<double> Tc_;
    double lastTime_ = 0;
};

// surfaceFieldValue on a patch: sum, sumMag, average, areaAverage,
// areaIntegrate, min, max, CoV, weightedSum, weightedAverage,
// weightedAreaAverage, weightedAreaIntegrate, areaNormalAverage,
// areaNormalIntegrate and none, of volume fields (patch values) or of phi,
// times scaleFactor. Writes surfaceFieldValue.dat.
class SurfaceFieldValue : public FunctionObject {
public:
    SurfaceFieldValue(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "surfaceFieldValue"; }
    void execute() override {}
    void write() override;
    // OpenFOAM 13: the first row is the start time's.
    bool foundationExecuteAtStart() const override { return true; }
    // Patches only; the header is written again after a mesh change, with
    // the new faces and area (OpenFOAM v1912).
    bool supportsMeshChange() const override { return disabled_ || (patch_ >= 0 && !sampled_); }
    void releaseMesh() override;
    void attachMesh() override;

private:
    void setPatchFaces();
    // Patch values of a field: 1 or 3 components per face, or empty if the
    // field does not exist.
    std::vector<double> patchValues(const std::string& field, int& nComponents) const;

    bool disabled_ = false;
    label patch_ = -1;              // -1: faceZone or sampledSurface
    std::vector<label> patches_;    // v2412 `names`: every selected patch, patch_ the first
    bool sampled_ = false;          // sampledSurface (cuttingPlane)
    bool of13_ = false;             // OpenFOAM 13 form (`patch <name>`): its log and file header
    std::vector<label> cutCells_;   // sampledSurface: cell of each triangle
    std::string region_;            // "patch <name>", "faceZone <name>", ...
    std::vector<label> zoneFaces_;  // faceZone: FvMesh faces
    std::unique_ptr<io::Zone> generatedZone_;  // OpenFOAM 13 faceZone generator
    std::vector<double> zoneSign_;  // faceZone: -1 where flipMap
    std::string operation_, weightField_;
    // OpenFOAM 13: weightField or weightFields, multiplied together and
    // applied to every summing operation.
    std::vector<std::string> foundationWeights_;
    std::vector<std::string> weightFields2412_;  // v2412 weightFields (product), more than one
    std::string weightHeader2412_;               // their header text (the list, comma-joined)
    std::vector<std::string> fields_;
    double scaleFactor_ = 1;
    std::vector<double> magSf_, Sf_;  // this processor's patch faces
    long long nFaces_ = 0;
    double area_ = 0;
    Array<label> deviceFaces_;  // boundary-face indices of the patch
    Array<label> deviceSurfaceFaces_;  // the same faces as surface-field indices (coupled patches: their coupled internal faces)
    bool headerWritten_ = false;
};

// fieldAverage: running time (or iteration) averages of fields (<field>Mean)
// and, for prime2Mean, the variance (<field>Prime2Mean: a scalar, or a
// symmTensor for vectors), updated on the device every time it executes
// and written at write times. Averaging starts at the first execution of
// the run (stored averages of an earlier run are not read; a notice says so
// on restarts).
class FieldAverage : public FunctionObject {
public:
    FieldAverage(Host& host, std::string name, const io::Dictionary& dict);
    ~FieldAverage() override;
    std::string type() const override { return "fieldAverage"; }
    void execute() override;
    void write() override;
    // The means are mapped to the new mesh like the solver's fields.
    bool supportsMeshChange() const override { return true; }
    std::vector<io::FieldData> mappedFields() const override;
    void releaseMesh() override;
    void setMappedFields(const std::vector<io::FieldData>& fields) override;
    // v1912/v2412: per field its totalIter and totalTime (and v2412 window
    // entries) in uniform/functionObjects/functionObjectProperties.
    std::string stateEntry() const override;

private:
    struct Item {
        std::string field;
        bool mean = true, prime2Mean = false, timeBase = true;
        bool vector = false;
        std::unique_ptr<fv::volScalarField> sMean, sPrime2;
        std::unique_ptr<fv::volVectorField> vMean, vPrime2Diag, vPrime2Off;  // symmTensor as xx yy zz / xy xz yz
        long long count = 0;
        double totalTime = 0;
        bool resolved = false, missing = false;  // field found / not found at the first execute
        bool published = false;                  // the means are fields of the run (first execute)
        // A restart continues this average (count and totalTime from the
        // stored state); meanRead: the mean was read from the start time.
        bool restarted = false, meanRead = false;
        std::vector<double> surfMean;            // subRegion: the mean on each face (nc per face)
        // Windowed averages (OpenFOAM v2412 fieldAverageItem): window > 0
        // with windowType approximate (beta = dt/window once the averaging
        // time exceeds it) or exact (the stored fields inside the window).
        double window = -1;
        enum class Window { none, approximate, exact } windowType = Window::none;
        std::string meanName, prime2MeanName;  // OpenFOAM names (<field>Mean[_<windowName>], prefixed)
        std::deque<double> windowTimes;        // exact: time since each stored field (oldest first)
        std::deque<std::pair<Array<scalar>, Array<scalar>>> windowS;  // exact: stored scalar fields
        std::deque<std::pair<Array<Vec3>, Array<Vec3>>> windowV;      // exact: stored vector fields
    };
    void executeWindowExact(Item& it, double dt);
    // OpenFOAM's fieldAverage::restart: every average starts again.
    void restartAverages();
    bool restartOnOutput_ = false, periodicRestart_ = false;
    double restartPeriod_ = 0, restartTime_ = 1e300;
    long long periodIndex_ = 1;
    bool resolve(Item& it);
    void readRestartFields(Item& it);
    void unregister(const Item& it) const;
    void executeSurface();
    void writeSurface() const;
    std::vector<Item> items_;
    std::string subRegion_;  // a stored surface (functionObjectSurface) instead of the mesh
    std::vector<label> surfCells_;
    bool surfReady_ = false;
    bool initLogged_ = false;  // initialize()'s log written
};

// vorticity (curl U) and Q (0.5 (tr(G)^2 - tr(G & G)), G = grad U), written
// at write times; the gradient uses the case's grad(U) scheme.
class VelocityGradientField : public FunctionObject {
public:
    VelocityGradientField(Host& host, std::string name, const io::Dictionary& dict, bool Q);
    std::string type() const override { return Q_ ? "Q" : "vorticity"; }
    void execute() override;
    void write() override;
    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override {
        q_.reset();
        curl_.reset();
    }

private:
    bool Q_;
    std::string UName_, resultName_;
    std::unique_ptr<fv::volScalarField> q_;  // computed at execute, published
    std::unique_ptr<fv::volVectorField> curl_;
};

// momentumError (OpenFOAM v2412): the steady momentum residual
// div(phi, U) + grad(p) + divDevRhoReff with the case's schemes, where
// divDevRhoReff = -div((rho nuEff) dev2(T(grad(U)))) - laplacian(rho nuEff, U)
// (rho = 1 for incompressible solvers). Written as momentError. The cellZones
// variant (a sub-mesh with nLayers) is refused.
class MomentumError : public FunctionObject {
public:
    MomentumError(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "momentumError"; }
    void execute() override;
    void write() override;
    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override {
        err_.reset();
        sub_.reset();
    }

    // momentError of U, p and phi on ctx (the base mesh or the sub-mesh).
    // Public only because it holds device lambdas (nvcc refuses them in
    // private member functions).
    std::unique_ptr<fv::volVectorField> compute(const fv::FvContext& ctx, const fv::volVectorField& U,
                                                const fv::volScalarField& p, const fv::surfaceScalarField& phi,
                                                const fv::volScalarField& g, const std::string& name) const;

private:
    std::unique_ptr<fv::volVectorField> err_;
    // cellZones: the zones' sub-mesh (v2412 zoneSubSet) and momentErrorMap.
    std::vector<std::string> zones_;
    label nLayers_ = 0;
    std::unique_ptr<ZoneSubMesh> sub_;
};

// exprField (OpenFOAM v2412 fvExpressionField): a cell field from an
// expression of the run's fields (action new, the default), or an existing
// field of an earlier exprField set from one where a logical fieldMask
// holds (action modify). The new field has zeroGradient patches (the
// expression driver's zero field); `dimensions`
// replaces the result's dimensions. Evaluated at execute and again at
// write times, as OpenFOAM.
class ExprField : public FunctionObject {
public:
    ExprField(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "exprField"; }
    void execute() override;
    void write() override;
    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override {
        s_.reset();
        v_.reset();
        faceCentres_.clear();
    }

private:
    void perform();
    std::string field_, expression_, mask_;
    bool modify_ = false, none_ = false, hasDims_ = false;
    io::DimensionSet dims_;
    std::vector<std::string> variables_;
    std::unique_ptr<fv::volScalarField> s_;
    std::unique_ptr<fv::volVectorField> v_;
    std::vector<std::vector<double>> faceCentres_;
};

// Derived fields, computed at execute times (for the function objects
// after them) and written at write times (OpenFOAM v1912 field function
// objects):
//  CourantNo  Co = 0.5 sum_f |phi| / V * deltaT (zeroGradient patches);
//  enstrophy  0.5 |curl U|^2;
//  pressure   static: rho p + pRef; total: rho (p + 0.5|U|^2) + pRef;
//             staticCoeff / totalCoeff: (that - pInf) / (0.5 rhoInf |UInf|^2),
//             with rho = rhoInf (incompressible solvers, `rho rhoInf`);
//             isentropic: p (1 + (gamma-1)/2 Ma^2)^(gamma/(gamma-1)) + pRef.
class DerivedField : public FunctionObject {
public:
    enum class Kind { CourantNo, enstrophy, pressure };
    DerivedField(Host& host, std::string name, const io::Dictionary& dict, Kind kind);
    std::string type() const override {
        return kind_ == Kind::CourantNo ? "CourantNo" : kind_ == Kind::enstrophy ? "enstrophy" : "pressure";
    }
    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override { result_.reset(); }
    void execute() override;
    void write() override;

private:
    Kind kind_;
    std::unique_ptr<fv::volScalarField> result_;  // computed at execute, published
    std::string resultName_, phiName_, UName_, pName_;
    bool total_ = false, coeff_ = false, isentropic_ = false;
    double rhoInf_ = 1, pRef_ = 0, pInf_ = 0;
    // ESI pressure hydrostaticMode: +1 add, -1 subtract (g & C - ghRef),
    // scaled by rho or rhoInf.
    int hydro_ = 0;
    Vec3 hydroG_{};
    double hydroGhRef_ = 0;
    bool rhoField_ = false;  // compressible: the dynamic pressure takes the field rho
    Vec3 UInf_{};
};

// Field operations (OpenFOAM v1912 field function objects), computed at
// execute times, published for the function objects after them and
// written at write times:
//  mag, magSqr       mag(<field>), magSqr(<field>)
//  components        <field>x, <field>y, <field>z of a vector field
//  add, subtract     add(<a>,<b>,...), subtract(<a>,<b>,...)
//  grad              grad(<field>) of a scalar or vector field (extrapolatedCalculated)
//  div               div(phi) (extrapolatedCalculated patches)
//  Lambda2           minus the middle eigenvalue of S&S + W&W of grad U
//  flowType          (|symm grad U| - |skew grad U|) / (|symm grad U| + |skew grad U|)
//  lambVector        (curl U) ^ U
//  MachNo            Ma = |U| / sqrt(gamma / psi) (compressible solvers)
//  derivedFields     rhoU = rho U and pTotal = p + 0.5 rho |U|^2 with the
//                    field rho, else rhoRef U and rhoRef (p + 0.5 |U|^2)
//  writeCellCentres  C, Cx, Cy, Cz (face centres on patches)
//  writeCellVolumes  V (0 on patches)
//  cylindrical       (OpenFOAM Foundation) a vector field in the local
//                    (radial, tangential, axial) frame about origin/axis at
//                    each cell and face centre, or back (toCartesian)
//  log, pow          (OpenFOAM v2412+) scale log(max(<field>, clip)) + offset
//                    and scale pow(<field>, n) + offset of a scalar field;
//                    checkDimensions false keeps the field's dimensions
//                    (log) or raises them to n (pow)
class FieldOperation : public FunctionObject {
public:
    enum class Kind {
        mag,
        magSqr,
        components,
        add,
        subtract,
        grad,
        div,
        Lambda2,
        cellCentres,
        cellVolumes,
        flowType,
        lambVector,
        MachNo,
        derivedFields,
        cylindrical,
        log,
        pow,
        scale
    };
    FieldOperation(Host& host, std::string name, const io::Dictionary& dict, Kind kind);
    std::string type() const override { return type_; }
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override;
    void write() override;

    // Results are made again on the new mesh after a refinement.
    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override {
        results_.clear();
        done_ = false;
    }

private:
    struct Result {
        std::unique_ptr<fv::volScalarField> s;
        std::unique_ptr<fv::volVectorField> v;
        std::unique_ptr<fv::VolField<Tensor>> t;  // grad of a vector field
        io::DimensionSet dims;
        std::string patchType = "calculated";
    };
    Kind kind_;
    std::string type_, resultName_;
    std::vector<std::string> fields_;
    std::vector<Result> results_;
    double rhoRef_ = 1;              // derivedFields
    Vec3 origin_{}, axis_{0, 0, 1};  // cylindrical
    bool toCartesian_ = false;       // cylindrical
    // log, pow: scale f(<field>) + offset (log: of max(<field>, clip))
    double scale_ = 1, offset_ = 0, clip_ = 0, n_ = 1;
    bool checkDimensions_ = true;
    bool done_ = false;              // results made and published
    bool gradOfFace_ = false;        // grad of a face field (v2412)
};

// turbulenceFields (OpenFOAM v1912): turbulenceProperties:<field> for k,
// epsilon, omega, nuTilda, nut, nuEff, R, devReff, L and I of the RAS
// model. Fields the model has keep their boundary types; omega and
// nuTilda of k-epsilon models (eps/(Cmu k), k/omega) take epsilon's;
// R = 2/3 k I - nut dev(twoSymm(grad U)) takes k's; devReff =
// -nuEff dev(twoSymm(grad U)), L = Cmu^0.75 k^1.5/epsilon and I =
// sqrt(2/3 k)/max(|U|, sqrt(2/3 k)) are calculated (Cmu = 0.09).
class TurbulenceFields : public FunctionObject {
public:
    TurbulenceFields(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "turbulenceFields"; }
    void execute() override;
    void write() override;

private:
    struct Item {
        std::string field;    // k, epsilon, ..., R
        std::string typesOf;  // field whose boundary types it keeps ("" = calculated)
        io::DimensionSet dims;
        std::unique_ptr<fv::volScalarField> s;
        std::vector<double> tensorInternal, tensorBoundary;  // R, devReff (6 per value)
    };
    std::vector<Item> items_;
    bool done_ = false;
};

// volFieldValue (OpenFOAM v1912, regionType all): sum, sumMag, average,
// volAverage, volIntegrate, min, max (component-wise), CoV and the weighted
// forms of volume fields over all cells. Writes volFieldValue.dat.
// PecletNo: the face Peclet number |phi| / (|Sf| nuEff_f deltaCoeff), with
// nuEff linearly interpolated (surfaceScalarField "Pe"); compressible
// solvers: the mass flux over muEff = mu + rho nut.
// OpenFOAM v2412 ObukhovLength (atmospheric stability): fields
// ObukhovLength and Ustar from nut, alphat, T and U (see obukhov_length.cpp).
class ObukhovLength : public FunctionObject {
public:
    ObukhovLength(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "ObukhovLength"; }
    void execute() override;
    void write() override;

private:
    std::string UName_, resultName1_, resultName2_;
    scalar rhoRef_ = 1, kappa_ = 0.4, beta_ = 3e-3;
    Vec3 g_{0, 0, 0};
    std::unique_ptr<fv::volScalarField> L_, Ustar_;
};

class PecletNo : public FunctionObject {
public:
    PecletNo(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "PecletNo"; }
    void execute() override;
    void write() override;

    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override { Pe_.reset(); }

private:
    std::string resultName_;
    std::unique_ptr<fv::surfaceScalarField> Pe_;
};

class VolFieldValue : public FunctionObject {
public:
    VolFieldValue(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "volFieldValue"; }
    void execute() override {}
    void write() override;
    // OpenFOAM 13: the first row is the start time's.
    bool foundationExecuteAtStart() const override { return true; }
    // The header keeps the starting mesh's cells and volume (OpenFOAM
    // v1912); the values are of the current mesh.
    bool supportsMeshChange() const override { return true; }
    void attachMesh() override;

private:
    void setCells();
    void writeRegionFields() const;
    bool writeFields_ = false;
    std::vector<std::string> fields_;
    std::string operation_, weightField_, region_;
    // OpenFOAM 13 cell selection (cellZone <name|all>): the header's
    // Selection line, empty for v1912's Region.
    std::string selection_;
    std::vector<label> cells_;
    double scaleFactor_ = 1, volume_ = 0;
    long long nCells_ = 0;
    bool headerWritten_ = false;
    bool writeLocation_ = false;
};

// writeObjects: writes the listed fields at write times (those the solver
// writes anyway, or those other function objects of this run made).
class WriteObjects : public FunctionObject {
public:
    WriteObjects(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "writeObjects"; }
    bool supportsMeshChange() const override { return true; }
    void execute() override {}
    void write() override;

private:
    std::vector<std::string> objects_;
};

// A point of a cuttingPlane surface: on the edge between nodes a and b
// (cell centre: cell index; mesh point p: -(p+1); centre of boundary face
// b, counted from the first boundary face: -(nPoints+b+1)), at fraction t
// from a.
struct CutEdgePoint {
    label a, b;
    double t;
};

// A cuttingPlane as OpenFOAM v1912 cuts the mesh (see tetCut in sets.cpp):
// cut points with their edges, triangles and the cell of each triangle.
struct TetCut {
    std::vector<Vec3> points;
    std::vector<CutEdgePoint> edges;  // per point (its last raw corner's edge)
    std::vector<std::array<label, 3>> triangles;
    std::vector<label> cells;  // per triangle
    // Every raw triangle corner merged into each point (isoSurfacePoint):
    // sources[sourceStart[p] .. sourceStart[p+1]); a point's field value is
    // their average.
    std::vector<label> sourceStart;
    std::vector<CutEdgePoint> sources;
};
TetCut tetCut(const PolyMesh& mesh, const MeshGeometry& geo, const Vec3& p0, const Vec3& n, bool regularise = false,
              double mergeTol = 1e-6);
// The `regularise` entry of cuttingPlane and isoSurface (v1912
// isoSurfaceBase::getFilterType for the point algorithm): a switch, or a
// filter name (none, or cell, diagcell, partial, full: regularised);
// default true.
bool readRegularise(const io::Dictionary& d);

// The iso field of isoSurfacePoint: cell values, values at the boundary
// faces (counted from the first boundary face; on processor faces the
// neighbour cell's) and point values.
struct IsoSurfaceValues {
    std::vector<double> cells, boundary, points;
};
// OpenFOAM v1912's isoSurface (point algorithm, iso_surface.cpp): the
// triangles of the iso-surface on the tetrahedra of faces and cells,
// regularised (snapped) or not, points merged within mergeTol of the mesh
// bounding-box diagonal. geo's face centres are the boundary nodes.
TetCut isoSurfacePoint(const PolyMesh& mesh, const MeshGeometry& geo, const IsoSurfaceValues& values, double iso,
                       bool regularise, double mergeTol = 1e-6);
// The geometry tetCut takes in a run: the polyMesh geometry, with the
// neighbouring cell centre in place of the face centre on processor faces,
// as OpenFOAM v1912 builds the tetrahedra of processor faces from it (both
// processors cut the tetrahedra between the two cells, so their triangles
// overlap; matched black-box).
MeshGeometry cutGeometry(Host& host);

// sets: cell values of fields at the points of line sets (uniform, face,
// midPoint, midPointAndFace) and point clouds, written in OpenFOAM's raw
// format, one file for the scalar fields and one for the vector fields of
// each set.
class Sets : public FunctionObject {
public:
    Sets(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "sets"; }
    void execute() override {}
    void write() override;

    // The sets are sampled again on each refined mesh, as OpenFOAM does
    // (cellPoint values at hanging points are not those of v1912 yet).
    bool supportsMeshChange() const override { return disabled_ || !cellPointScheme_ || cellPointFace_; }
    void releaseMesh() override;
    void attachMesh() override;

private:
    void buildSets();
    std::shared_ptr<io::Dictionary> setsDict_;
    std::string file_, scope_;
    bool cellPointScheme_ = false, built_ = false;
    struct Set {
        std::string name, type, axis;
        Vec3 start{};
        bool cumulative = false;   // distance along the points (cloud)
        bool keyDistance = false;  // distance = the sample key (cellCentre: global cell index)
        std::vector<double> keys;  // order along the set
        std::vector<Vec3> points;
        std::vector<label> cells;
        std::vector<int> priority;
        std::vector<CellPointInterpolation::Weights> weights;  // cellPoint
        std::vector<CellPointFaceWeights> faceWeights;         // cellPointFace (uniform and cloud sets)
        Array<label> deviceCells;
    };
    std::vector<std::string> fields_;
    std::vector<Set> sets_;
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    bool cellPointFace_ = false;  // interpolationScheme cellPointFace
    bool disabled_ = false;
    bool vtk_ = false;  // setFormat vtk (else raw)
    bool csv_ = false;  // setFormat csv (v1912/v2412)
};

// interfaceHeight (OpenFOAM v2006+): along a line through each location in
// the gravity (or given) direction, the integral of alpha (liquid true) or
// 1 - alpha over a midPointAndFace sample set, interpolated with
// interpolationScheme (cell or cellPoint): height.dat (hB above the
// boundary, hL above the location) and position.dat (the interface point).
// As OpenFOAM, the file entries (writePrecision, writeToFile, useUserTime)
// are not read.
class InterfaceHeight : public FunctionObject {
public:
    InterfaceHeight(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "interfaceHeight"; }
    void execute() override {}
    void write() override;

private:
    struct Sample {
        Vec3 x;
        label cell = -1, segment = 0;
    };
    std::vector<Sample> lineSamples(const Vec3& start, const Vec3& end) const;
    std::string alphaName_ = "alpha";
    bool liquid_ = true, cellPointScheme_ = true;
    std::vector<Vec3> locations_;
    Vec3 gHat_{};
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    MeshGeometry geo_;
    scalar boundsMag_ = 0;
};

// sets in OpenFOAM 13's form (sets_of13.cpp): particle-tracked line sets,
// one raw <set>.xy file per set with a header.
class SetsOF13 : public FunctionObject {
public:
    SetsOF13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "sets"; }
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override {}
    void write() override;

private:
    struct Set {
        std::string name, type, axis;
        Vec3 start{}, end{};
        label nPoints = 0;
        std::vector<Vec3> points;  // points set
        bool ordered = false;      // points: tracked from point to point (distances)
    };
    std::shared_ptr<io::Dictionary> setsDict_;
    std::vector<std::string> fields_;
    std::string interp_;
    bool csv_ = false;  // setFormat csv: comma-separated, unaligned
    std::vector<Set> sets_;
};

// interfaceHeight in OpenFOAM 13's form: at each location, a lineCellFace
// set along gravity through the whole mesh; the integral of alpha
// (cellPoint by default) along it gives the interface height above the
// boundary (hB) and above the location (hL), and the interface position.
// postProcessing/<name>/<start>/height.dat and position.dat, written at the
// start and at every write.
class InterfaceHeightOF13 : public FunctionObject {
public:
    InterfaceHeightOF13(Host& host, std::string name, const io::Dictionary& dict);
    ~InterfaceHeightOF13() override;
    std::string type() const override { return "interfaceHeight"; }
    void execute() override {}
    void write() override;
    bool foundationExecuteAtStart() const override { return true; }

private:
    struct Cache;
    std::string alpha_, interp_;
    bool liquid_ = true;
    std::vector<Vec3> locations_;
    Vec3 g_{};
    std::unique_ptr<DatFile> height_, position_;
    std::unique_ptr<Cache> cache_;
};

// streamlines in OpenFOAM 13's form: particles seeded on a set are tracked
// forward and/or backward through the tetrahedral decomposition along the
// cellPoint-interpolated velocity, sampling the fields at every step, and
// the tracks are written as VTK polylines (postProcessing/<name>/<time>/
// tracks.vtk). Serial, lineUniform seeds, vtk ascii.
class StreamlinesOF13 : public FunctionObject {
public:
    StreamlinesOF13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "streamlines"; }
    // OpenFOAM 13 tracks at the start time too (functionObjectList::start).
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override {}
    void write() override;

private:
    std::vector<std::string> fields_;
    std::string U_, interp_;
    bool writeAge_ = true, forward_ = true, both_ = false;
    label lifeTime_ = 0, nSubCycle_ = 1;
    double trackLength_ = 0;
    Vec3 start_{}, end_{};
    label nPoints_ = 0;
    // seedSampleSet: lineUniform, or boundaryRandom over these patches.
    bool boundaryRandom_ = false;
    std::vector<label> seedPatches_;
    std::vector<std::string> missingSeedPatches_;
    // A decomposed run: the tracks on the undecomposed mesh (decomposePar's
    // addressing), as OpenFOAM 13 tracks across the processors.
    struct Decomposed;
    std::shared_ptr<Decomposed> decomposed_;
};

// surfaces: patch values of fields on `type patch` surfaces, written in
// OpenFOAM's raw format (<field>_<surface>.raw, face centres and values).
// One surface's collated EnSight series (v1912 ensightSurfaceWriter): the
// times written, which of them carry a new geometry, and the fields in the
// order they were first written (name, components).
struct EnsightSurfaceSeries {
    std::vector<double> times;
    std::vector<bool> meshes;
    std::vector<std::pair<std::string, std::size_t>> fields;
    bool read = false;          // fieldsDict of an earlier run looked at
    long long geometryOf = -1;  // build count of the last geometry written
};

struct VtpArray;
// One collated EnSight write of cell values on a surface (the series of
// `surface` under foDir); v2412: OpenFOAM v2412's state file (fieldsDict).
void writeEnsightSurfaceSeries(const std::filesystem::path& foDir, const std::string& surface,
                               const std::string& timeName, double time, int P, bool binary, bool collate,
                               bool meshChanged, EnsightSurfaceSeries& series, const std::vector<Vec3>& points,
                               const std::vector<label>& conn, const std::vector<label>& offsets,
                               const std::vector<VtpArray>& arrays, bool v2412);
struct TopoIsoSurface;

class Surfaces : public FunctionObject {
public:
    Surfaces(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "surfaces"; }
    void execute() override {}
    void write() override;
    // OpenFOAM 13 sampledSurfaces writes at the start too (executeAtStart).
    bool foundationExecuteAtStart() const override { return true; }
    // A topology change (refinement) cuts every surface again on the new
    // mesh, invariant ones too (sampledSurface::topoChange clears them).
    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override;
    void attachMesh() override;

private:
    // A surface's writer: the function object's surfaceFormat, or the
    // surface's own, with formatOptions of both levels merged.
    struct Format {
        enum Kind { Raw, Vtk, Ensight, BoundaryData, None, Unknown };
        Kind kind = Raw;
        bool vtpAscii = false;       // vtk { format ascii; }
        bool ensightBinary = false;  // ensight { format binary; }
        bool ensightCollate = true;  // ensight { collateTimes; }
        // v2412 surfaceWriter scale and transform (adjustSurface): rotate
        // about rotationCentre and move by the origin, then scale.
        double scale = 1;
        bool rotate = false, translate = false;
        Vec3 origin{}, centre{};
        double R[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
        bool written() const { return kind != None && kind != Unknown; }
        bool polyData() const { return kind == Vtk || kind == Ensight; }
    };
    struct Surface {
        std::string name;
        std::string type;
        Format fmt;
        // invariant true: once cut at a write, not cut again when the mesh
        // moves (kept: cut at an earlier write and kept since).
        bool invariant = false, fixed = false, kept = false;
        long long builtGen = 0;        // build the geometry comes from (ensight)
        std::vector<label> pointFace;  // patch: per surface point, the first face using it
        Array<label> faces;            // boundary-face indices, or cells (onCells)
        bool onCells = false;          // plane: one face per cut cell
        std::vector<Vec3> centres;
        bool interpolate = false;              // point values (POINT_DATA)
        std::vector<label> points;             // mesh points, in order of first use by the faces
        std::vector<CutEdgePoint> edgePoints;  // cuttingPlane with interpolate
        std::vector<Vec3> cutPoints;           // their positions
        std::vector<label> cutSourceStart;     // cuttingPlane: raw corners of each point (averaged)
        std::vector<CutEdgePoint> cutSources;
        // isoSurface: cut anew from the iso field at every write.
        bool iso = false;
        // v2412 interface: the VoF solver's reconstructed interface.
        bool isoInterface = false;
        std::string isoField;
        double isoValue = 0, isoMergeTol = 1e-6;
        bool isoRegularise = true;
        bool isoCell = false;  // isoSurfaceCell: the cell algorithm, cell values only
        // v2412 isoSurface with isoMethod topo: the iso values, filter,
        // snapping and the cells outside bounds (blocked).
        bool isoTopo = false;
        std::vector<double> isoValues;
        int topoFilter = 0;
        bool topoSnap = true;
        std::vector<char> topoBlocked;
        // OpenFOAM 13 isoSurface: cutPolyIsoSurface of the iso field's
        // volPointInterpolation (as cutPlane), within isoZone if set.
        bool iso13 = false;
        std::vector<double> isoValues13;
        std::string isoZone13;
        long long generation = 0;          // iso geometry version (ensight series)
        std::vector<Vec3> geomPoints;      // vtk: the surface's points
        std::vector<label> conn, offsets;  // vtk: its polygons
        // patchInternalField with interpolate: per face, the cellPoint
        // weights (cell, 3 points, 4 weights) at the sample point of the
        // last face sampled in the same cell; per surface point, the faces
        // around it with inverse-distance weights (faceToPointInterpolate).
        std::vector<label> pifCell, pifP;
        std::vector<scalar> pifW;
        // OpenFOAM 13 cutPlane with interpolate: per point, the cellPoint
        // weights (cell, 3 points, 4 weights).
        std::vector<label> cpCell, cpP;
        std::vector<scalar> cpW;
        std::vector<label> pifPointOffsets, pifPointFaces;
        std::vector<scalar> pifPointWeights;
        // v2412 topological cuts with interpolate: per surface point (in
        // cutPoints), the cellPoint weights in the cell of the first face
        // using it (sampledSurface::sampleOnPoints).
        std::vector<CellPointInterpolation::Weights> pointCellWeights;
        // v2412 meshedSurface with maxDistance: faces (and, with interpolate,
        // points) farther than it from their nearest cell centre take the
        // field's defaultValue entry (zero when it has none).
        std::vector<char> faceDefault, pointDefault;
        std::map<std::string, std::vector<double>> defaultValues;
    };
    std::vector<std::string> fields_;
    void build();
    void samplePatchInternal(Surface& s, const std::vector<label>& faces, const io::Dictionary& d);
    void buildTriSurface(const std::string& name, const io::Dictionary& d);
    void buildDistanceSurface(const std::string& name, const io::Dictionary& d);
    void buildTopoDistanceSurface(const std::string& name, const io::Dictionary& d);
    void fillTopo(Surface& s, const TopoIsoSurface& t, bool interpolate);
    void buildTopoCuttingPlane(Surface& s, const io::Dictionary& d, const Vec3& point, const Vec3& normal,
                               const std::string& file, const std::string& key);
    void cutIso(Surface& s);
    long long isoCuts_ = 0;
    std::vector<Surface> surfaces_;
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    io::Dictionary surfacesDict_;  // the surfaces, cut again on moving meshes
    std::string scheme_;
    long long builtAt_ = -1;
    bool disabled_ = false;
    bool noFormat_ = false;  // a surface with surfaceFormat none: sampled, never written
    // OpenFOAM 13 writes no empty surface (any type) unless writeEmpty;
    // v1912 skips only empty iso-surfaces.
    bool foundation_ = false;
    bool writeEmpty_ = false;
    std::string topFormat_;  // the function object's surfaceFormat
    Format readFormat(const io::Dictionary& surfDict, const std::string& key) const;
    std::vector<label> tetBasePtIs_;  // polyMesh::tetBasePtIs, found once (kept surfaces)
    // PolyMesh-numbered geometry for faceTriangleWeights (the FvMesh's
    // numbers faces differently with coupled patches), of the time triGeoTime_.
    MeshGeometry triGeo_;
    double triGeoTime_ = -1e300;
    void faceTriangleWeights(label face, const Vec3& x, label tri[3], double w[3]);
    void writeBoundaryData(const std::string& surface, const std::string& field, const std::vector<double>& rows,
                           std::size_t width, int precision) const;
    void writeSymmTensor(const std::string& field, const Host::HostSymmTensorField& t, const std::filesystem::path& dir,
                         int precision) const;
    std::map<std::string, EnsightSurfaceSeries> ensightSeries_;
    long long builds_ = 0;  // times the surfaces were cut
};

// streamLine: tracks of particles moving along the velocity from seed
// points (uniform or cloud seed sets), sampled with cellPoint, written in
// raw or vtk format to postProcessing/sets/<name>/<time>/.
// Track direction of streamLine/wallBoundedStreamLine: the v1912
// trackForward switch, or v2412's direction (forward | backward |
// bidirectional); 0, 1, 2.
int streamLineDirection(const io::Dictionary& dict);

class StreamLine : public FunctionObject {
public:
    StreamLine(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "streamLine"; }
    void execute() override {}
    void write() override;

private:
    std::vector<std::string> fields_;
    std::string U_, format_, axis_;
    int direction_ = 0;  // 0 forward, 1 backward, 2 bidirectional (v2412 'direction')
    label lifeTime_ = 0, nSubCycle_ = 1;
    double trackLength_ = 0;   // > 0: fixed step length
    std::vector<Vec3> seeds_;  // the seeds this processor holds
    std::vector<label> seedCells_, seedIds_;
    long long nSeeds_ = 0;  // on all processors
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    std::vector<parallel::ProcessorPatch> procPatches_;
    bool disabled_ = false;
};

// wallBoundedStreamLine: tracks of particles moving over wall faces along
// the velocity projected onto them, seeded at patch face centres
// (patchSeed), written like streamLine.
class WallBoundedStreamLine : public FunctionObject {
public:
    WallBoundedStreamLine(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "wallBoundedStreamLine"; }
    void execute() override {}
    void write() override;

private:
    std::vector<std::string> fields_;
    std::string U_, format_, axis_;
    int direction_ = 0;  // 0 forward, 1 backward, 2 bidirectional (v2412 'direction')
    label lifeTime_ = 0;
    std::vector<label> seedFaces_;
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    bool disabled_ = false;
};

// ddt (field) and ddt2 (fields; magSqr or mag of the derivative).
class TimeDerivative : public FunctionObject {
public:
    TimeDerivative(Host& host, std::string name, const io::Dictionary& dict, bool ddt2);
    std::string type() const override { return ddt2_ ? "ddt2" : "ddt"; }
    void execute() override;
    void write() override;
    void afterStep() override;

private:
    struct Item {
        std::string field, result;
        std::unique_ptr<fv::volScalarField> s, s0, s00, m;
        std::unique_ptr<fv::volVectorField> v, v0, v00;
        io::DimensionSet dims, mDims;
        bool dimsSet = false, published = false;
    };
    bool ddt2_, mag_ = false, warned_ = false;
    std::vector<Item> items_;
};

class ZeroGradient : public FunctionObject {
public:
    ZeroGradient(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "zeroGradient"; }
    void execute() override;
    void write() override;

    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override { results_.clear(); }

private:
    struct Result {
        std::string field;
        std::unique_ptr<fv::volScalarField> s;
        std::unique_ptr<fv::volVectorField> v;
        io::DimensionSet dims;
    };
    std::vector<std::string> fields_;
    bool patterns_ = false;  // fields has regular expressions
    std::string pattern_;
    std::vector<Result> results_;
};

// relativeVelocity (v2606): U minus the frame velocity Omega x (C - origin)
// in rotating cells, a background value elsewhere; zeroGradient walls.
class RelativeVelocity : public FunctionObject {
public:
    RelativeVelocity(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "relativeVelocity"; }
    void execute() override;
    void write() override;

    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override { result_.reset(); }

private:
    void initSolidBody(const io::Dictionary& dict);
    struct Spec {
        Vec3 origin, omega;
        std::string zone;  // empty: every cell
    };
    enum class Background { zero, specified, copy } background_ = Background::zero;
    bool mrf_ = false;
    Vec3 refVelocity_{};
    std::string UName_, resultName_;
    std::vector<Spec> specs_;
    // rotationMode solidBodyRotation: the solidBody rotatingMotion of
    // constant/dynamicMeshDict (origin, unnormalised axis, omega(t)) and the
    // cellZones it moves (moveAllCells: every cell).
    bool solidBody_ = false;
    std::unique_ptr<io::Dictionary> meshDict_;
    std::unique_ptr<fv::Function1<scalar>> sbOmega_;
    Vec3 sbOrigin_{}, sbAxis_{};
    bool sbAllCells_ = false;
    std::vector<std::size_t> sbZones_;
    std::unique_ptr<fv::volVectorField> result_;
    io::DimensionSet dims_;
};

class SurfaceInterpolate : public FunctionObject {
public:
    SurfaceInterpolate(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "surfaceInterpolate"; }
    void execute() override;
    void write() override;

    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override {
        for (Result& r : results_) {
            r.s.reset();
            r.v.reset();
        }
        executed_ = false;
    }

private:
    struct Result {
        std::string field, result;
        std::unique_ptr<fv::surfaceScalarField> s;
        std::unique_ptr<fv::surfaceVectorField> v;
        io::DimensionSet dims;
    };
    std::vector<Result> results_;
    bool executed_ = false;
};

// flux: interpolate(U) & Sf of a vector field.
class Flux : public FunctionObject {
public:
    Flux(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "flux"; }
    void execute() override;
    void write() override;

    bool supportsMeshChange() const override { return true; }
    void releaseMesh() override { flux_.reset(); }

private:
    std::string field_, resultName_;
    std::unique_ptr<fv::surfaceScalarField> flux_;
    io::DimensionSet dims_;
};

// filmFlux (v2412): the surface film's mass flux per unit film height,
// phi/interpolate(V/magSf), registered on the film mesh as `result`
// (default filmFlux:filmFlux... as v2412 scopedName) and written there.
// Runs on the film region's host.
class FilmFlux : public FunctionObject {
public:
    FilmFlux(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "filmFlux"; }
    void execute() override;
    void write() override;

private:
    std::string resultName_;
    std::unique_ptr<fv::volScalarField> height_;
    std::unique_ptr<fv::surfaceScalarField> result_;
};

class ContinuityError : public FunctionObject {
public:
    ContinuityError(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "continuityError"; }
    bool supportsMeshChange() const override { return true; }
    void execute() override;
    void write() override;
    std::string stateEntry() const override;
    std::string resultsEntry() const override;

private:
    double local_ = 0, global_ = 0, cumulative_ = 0;
    bool headerWritten_ = false, written_ = false;
};

// pointHistory (interface tracking library): the position of the mesh
// point nearest refHistoryPoint every time step, in
// history/<startTime>/<fileName> (precision 12).
class PointHistory : public FunctionObject {
public:
    PointHistory(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "pointHistory"; }
    void execute() override;

private:
    void writeRow(std::ostream& f, double t) const;
    label point_ = -1;
    std::string fileName_, path_;
};

// writeFreeSurface (interface tracking library): the free-surface control
// points as legacy VTK vertices, <time>/freeSurfaceControlPoints.vtk, at
// write times (writePrecision).
class WriteFreeSurface : public FunctionObject {
public:
    WriteFreeSurface(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "writeFreeSurface"; }
    void execute() override;
    void write() override;
};

class TimeInfo : public FunctionObject {
public:
    // foundation: OpenFOAM 13's "time" (file time.dat, a "# time" header,
    // columns cpu and clock, values unformatted).
    TimeInfo(Host& host, std::string name, const io::Dictionary& dict, bool foundation = false);
    std::string type() const override { return foundation_ ? "time" : "timeInfo"; }
    bool foundationExecuteAtStart() const override { return true; }
    bool supportsMeshChange() const override { return true; }
    void execute() override;
    void write() override;

private:
    double cpu0_ = 0, wall0_ = 0;
    bool headerWritten_ = false;
    // perTimeStep: also the cpu and clock time since the previous row.
    bool perTimeStep_ = false;
    double cpuPrev_ = 0, clockPrev_ = 0;
    bool foundation_ = false;
};

// OpenFOAM 13/14 timeStep: the time step of each step (file timeStep.dat,
// a "# Time step" header, one deltaT column), from the start time on.
class TimeStep13 : public FunctionObject {
public:
    TimeStep13(Host& host, std::string name, const io::Dictionary& dict)
        : FunctionObject(host, std::move(name), dict) {}
    std::string type() const override { return "timeStep"; }
    bool foundationExecuteAtStart() const override { return true; }
    bool supportsMeshChange() const override { return true; }
    void execute() override {}
    void write() override;

private:
    bool headerWritten_ = false;
};

// phaseForces (reactingEulerFoam function objects): the interfacial force
// densities a phase receives (drag, virtual mass, lift, wall lubrication,
// turbulent dispersion), computed by the solver and written as
// <model>Force.<phase> fields at write times.
class PhaseForces : public FunctionObject {
public:
    PhaseForces(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "phaseForces"; }
    void execute() override {}
    void write() override;

private:
    std::string phase_;
};

// wallBoilingProperty (OpenFOAM 13 multiphaseEuler): one property of the
// wallBoiling fvModel (wetFraction, dDeparture, ...) as a field that is
// zero in the cells and on the other patches. removeObjects drops
// registered objects after the other function objects have written them,
// so here it only reads its list.
class WallBoilingProperty13 : public FunctionObject {
public:
    WallBoilingProperty13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "wallBoilingProperty"; }
    void execute() override {}
    void write() override;

private:
    std::string field_;
};

// phaseMap (OpenFOAM 13 multiphaseEuler): writes alpha.map, the phase
// index weighted by the phase fractions, at write times.
class PhaseMap13 : public FunctionObject {
public:
    PhaseMap13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "phaseMap"; }
    void execute() override {}
    void write() override;
};

class RemoveObjects13 : public FunctionObject {
public:
    RemoveObjects13(Host& host, std::string name, const io::Dictionary& dict)
        : FunctionObject(host, std::move(name), dict) {
        (void)dict.get<std::vector<std::string>>("objects");
    }
    std::string type() const override { return "removeObjects"; }
    void execute() override {}
    void write() override {}
};

// sizeDistribution (reactingEulerFoam function objects): the size-group
// number concentrations N_i = <f_i alpha / x_i> volume-averaged over a
// cellZone or all cells, written as a number density (N_i/delta_i),
// volume density (N_i x_i/delta_i), number concentration or moments,
// over diameter or volume, optionally normalised. As v1912 the two header
// lines are written again before every row.
class SizeDistribution : public FunctionObject {
public:
    SizeDistribution(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "sizeDistribution"; }
    void execute() override {}
    void write() override;

private:
    enum class Function { numberDensity, volumeDensity, numberConcentration, moments };
    Function function_ = Function::numberDensity;
    bool diameter_ = true;
    bool normalize_ = false;
    int momentOrder_ = 0;
    std::string popBal_;
    std::vector<label> cells_;
};

// populationBalanceSizeDistribution (OpenFOAM 13 multiphaseEuler): a
// population balance's size distribution over the mesh or a cell zone,
// written as a raw set per write time.
class PopulationBalanceSizeDistribution13 : public FunctionObject {
public:
    PopulationBalanceSizeDistribution13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "populationBalanceSizeDistribution"; }
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override {}
    void write() override;

private:
    enum class Fn {
        numberConcentration,
        numberDensity,
        volumeConcentration,
        volumeDensity,
        areaConcentration,
        areaDensity
    };
    enum class Coord { volume, area, diameter, projectedAreaDiameter };
    enum class Weight { numberConcentration, volumeConcentration, areaConcentration, cellVolume };
    double average(const PopulationBalanceView::SizeGroup& g, Coord c, const std::vector<scalar>& alpha,
                   const std::vector<scalar>& f) const;
    double zoneSum(const std::vector<double>& perCell) const;
    Fn fn_ = Fn::numberDensity;
    Coord coord_ = Coord::volume;
    Weight weight_ = Weight::numberConcentration;
    bool allCoordinates_ = false, normalise_ = false, logTransform_ = false;
    std::string popBal_;
    bool all_ = true;
    std::vector<label> cells_;
    double V_ = 0;
};

// runTimeControl: stops the run (writing the fields) when its conditions
// hold: equationInitialResidual, equationMaxIter, maxDuration, minTimeStep.
class RunTimeControl : public FunctionObject {
public:
    RunTimeControl(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "runTimeControl"; }
    void execute() override;

private:
    struct Condition {
        std::string name, type;
        int group = -1;
        std::vector<std::string> fields;
        double value = 0;
        bool maximum = false;
        // average: the results `fields` of function object `functionObject`
        // averaged over time (window none, approximate or exact).
        std::string functionObject;
        double window = -1;
        int windowType = 0;  // 0 none, 1 approximate, 2 exact
        long long nIterStartUp = 10, iter = -1;
        bool resetOnRestart = false;
        // maxDuration: the simulated time it started at (-1 until its first
        // check; kept in the state for a restart).
        double startTime = -1;
        double keptStart = -1;  // (the state keeps the last start after a reset)
        std::vector<double> totalTime;
        std::vector<std::vector<double>> mean;                       // per field
        std::vector<std::vector<double>> windowTimes;                // per field (exact)
        std::vector<std::vector<std::vector<double>>> windowValues;  // per field (exact)
    };
    bool applyAverage(Condition& c, std::string& detail);
    // OpenFOAM v2412 (valueAverageBase): the means are this object's
    // results, shared by its conditions (by field name); state in
    // functionObjectProperties, continued by a restart.
    bool applyAverage2412(Condition& c, std::string& detail);
    void readRestart2412();
    void resetCondition(Condition& c) const;
    std::string stateEntry() const override;
    std::string resultsEntry() const override;
    // (its conditions make their dictionaries at construction, every version)
    bool stateAtConstruction() const override { return true; }
    std::vector<Condition> conditions_;
    std::vector<std::pair<std::string, std::vector<double>>> means2412_;
    double wall0_ = 0;
    bool active_ = true, setTrigger_ = false, v2412_ = false, canRestart_ = false, stateSet_ = false;
    // (The values written: set with the trigger, not when canRestart
    // reactivates the control.)
    bool stateActive_ = true, stateCanRestart_ = false;
    long long trigger_ = 0;
};

// readFields: loads fields from the start time directory and registers
// them so that other parts of the run can look them up by name (for example
// the URef field of acousticDampingSource). Volume scalar and vector fields;
// a field without a file is skipped, as in OpenFOAM. The fields are not
// written.
class ReadFields : public FunctionObject {
public:
    ReadFields(Host& host, std::string name, const io::Dictionary& dict);
    ~ReadFields() override;
    std::string type() const override { return "readFields"; }
    // Fields that were missing reach the registry once their file exists
    // at the current time (written by a function object before this one,
    // as OpenFOAM's readFields::execute loads them).
    void execute() override { load(host_.timeName()); }

private:
    void load(const std::string& time);
    std::vector<std::string> fields_;
    std::vector<std::unique_ptr<fv::volScalarField>> scalars_;
    std::vector<std::unique_ptr<fv::volVectorField>> vectors_;
};

// fieldExtents: box of the cell (face) centres where the field (|U| for
// vectors) reaches
// `threshold`, relative to `referencePosition`, per field and patch.
class FieldExtents : public FunctionObject {
public:
    FieldExtents(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "fieldExtents"; }
    void execute() override;
    void write() override;

    bool supportsMeshChange() const override { return true; }
    void attachMesh() override;

private:
    std::vector<std::string> fields_;
    double threshold_ = 0;
    bool internal_ = true, headerWritten_ = false;
    Vec3 ref_{};
    std::vector<label> patches_;
    std::vector<Vec3> cellCentres_, faceCentres_;  // PolyMesh numbering
};

// histogram (setFormat raw): bin centres, volume fractions and cell counts.
class Histogram : public FunctionObject {
public:
    Histogram(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "histogram"; }
    void execute() override;
    void write() override;

    bool supportsMeshChange() const override { return true; }
    void attachMesh() override;

private:
    void writeV2412(const std::vector<scalar>& x);

    std::string field_;
    int nBins_ = 1;
    double min_ = 0, max_ = 0;
    bool hasMin_ = false, hasMax_ = false;
    std::vector<scalar> volumes_;
    // v2412: the histogram model (equalBinWidth, unequalBinWidth) and the
    // unequalBinWidth ranges.
    std::string model_;
    std::vector<std::pair<double, double>> ranges_;
    bool headerWritten_ = false;
};

// regionSizeDistribution: the regions of a phase fraction field (cells
// joined by faces that the threshold does not separate), split into the
// liquid core (regions touching `patches`), background (other regions
// larger than the largest droplet) and droplets, whose count, volume and
// field averages are binned by diameter, as OpenFOAM v1912 does.
class RegionSizeDistribution : public FunctionObject {
public:
    RegionSizeDistribution(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "regionSizeDistribution"; }
    void execute() override {}
    void write() override;

private:
    std::string field_;
    double threshold_ = 0, minDiameter_ = 0, maxDiameter_ = 0;
    int nBins_ = 1;
    std::vector<std::string> fields_;
    std::string format_ = "raw";     // setFormat: raw or (v2412) gnuplot
    std::vector<label> patchCells_;  // owner cells of the faces of `patches`
    std::vector<scalar> volumes_;
    std::vector<parallel::ProcessorPatch> procs_;  // decomposed runs
};

// stabilityBlendingFactor: a cell indicator (0..1) from mesh quality
// fields (checkMesh's nonOrthoAngle, skewness, faceWeight, read with
// readFields) and the gradient of the cell centres, as OpenFOAM v1912:
// counts per step in stabilityBlendingFactor.dat and the field
// blendedIndicator<field> at write times.
class StabilityBlendingFactor : public FunctionObject {
public:
    StabilityBlendingFactor(Host& host, std::string name, const io::Dictionary& dict);
    ~StabilityBlendingFactor() override;
    std::string type() const override { return "stabilityBlendingFactor"; }
    void execute() override;
    std::vector<io::FieldData> writeData() const override;

private:
    void update(bool first);
    struct Criterion {
        std::string field;    // quality field, or empty for the cell-centre gradient
        double lower, upper;  // indicator 0 at `lower`, 1 at `upper`
        const char* logText;  // v1912's first-call log line
        bool logMax;          // that line shows the maximum (else the minimum)
    };
    std::vector<Criterion> criteria_;
    std::vector<std::unique_ptr<fv::volScalarField>> quality_;  // read from constant/
    std::vector<scalar> magGradCc_;
    std::vector<scalar> indicator_;
    std::string field_;
    double tolerance_ = 0.001;
    bool residuals_ = false;
    bool writeToFile_ = true;
    std::string residualName_;
    double maxResidual_ = 10, P_ = 3, I_ = 0, D_ = 0.25;
    std::vector<double> error_, errorIntegral_;  // residual-mode PID state
    std::unique_ptr<fv::SurfaceField<scalar>> result_;
    long long one_ = 0, zero_ = 0, blended_ = 0;
};

// syncObjects (OpenFOAM v2412): exchanges the database values of the
// mappedMixedField conditions with sampleDatabase true between the worlds
// of a multi-world run, after each time step (a no-op in a single world).
class SyncObjects : public FunctionObject {
public:
    SyncObjects(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "syncObjects"; }
    void execute() override;
    void write() override {}
    bool supportsMeshChange() const override { return true; }
};

// adjustTimeStepToChemistry (OpenFOAM 13): nothing to run; the solver
// limits its time step to the chemistry's smallest deltaTChem when the
// case lists it (CompressibleSolver::adjustDeltaT).
class AdjustTimeStepToChemistry : public FunctionObject {
public:
    AdjustTimeStepToChemistry(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "adjustTimeStepToChemistry"; }
    void execute() override {}
    bool supportsMeshChange() const override { return true; }
};

// systemCall: shell commands run at each execute, each write and at the
// end, as OpenFOAM v1912 (which refuses to run them for root).
class SystemCall : public FunctionObject {
public:
    SystemCall(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "systemCall"; }
    void execute() override { run(executeCalls_); }
    void write() override { run(writeCalls_); }
    void end() override { run(endCalls_); }

    bool supportsMeshChange() const override { return true; }

private:
    void run(const std::vector<std::string>& calls) const;
    std::vector<std::string> executeCalls_, writeCalls_, endCalls_;
};

// energySpectrum: the kinetic energy spectrum E(kappa) of U on a uniform
// N x N x N box mesh (3D FFT), one table per write time (OpenFOAM v1912's
// binning).
class EnergySpectrum : public FunctionObject {
public:
    EnergySpectrum(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "energySpectrum"; }
    void execute() override {}
    void write() override;

private:
    std::string UName_;
    label N_ = 0;
    double L_ = 1;
    std::vector<label> index_;  // v1912 cellAddr: the cell gathered to FFT slot a
    std::vector<label> bin_;    // v1912's wave-number bin of FFT slot a
    bool parallel_ = false;     // decomposed: cells in processor order, scattered to their slots
};

// AMIWeights: per cyclicAMI pair (owner side), the min, max and average of
// the faces' AMI weight sums and neighbour counts on both sides, at each
// write (OpenFOAM v1912's table and log).
class AMIWeights : public FunctionObject {
public:
    AMIWeights(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "AMIWeights"; }
    void execute() override {}
    void write() override;

private:
    std::vector<std::pair<label, label>> pairs_;
    DatFile* file_ = nullptr;
    // v2412 writeFields: <patch>_src.vtp / <nbr>_tgt.vtp with the weight
    // sums of each face, in postProcessing/<name>/<time>/.
    bool writeToFile_ = true;
    bool writeFields_ = false;
    void writeWeightField(label patch, const std::vector<double>& weightSum, const std::string& side) const;
};

// sixDoFRigidBodyState (OpenFOAM's sixDoFRigidBodyState library): at each
// write, the sixDoFRigidBodyMotion body's centre of rotation, centre of
// mass, orientation as XYZ Euler angles, velocity and angular velocity
// (angleFormat radians or degrees).
class SixDoFRigidBodyState : public FunctionObject {
public:
    SixDoFRigidBodyState(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "sixDoFRigidBodyState"; }
    // (the body's state only: nothing of the mesh is kept)
    bool supportsMeshChange() const override { return true; }
    void execute() override {}
    void write() override;

private:
    void header();
    bool degrees_ = false;
    DatFile* file_ = nullptr;
};

// OpenFOAM 13's rigidBodyState (rigidBodyMotion bodies): see forces.cpp.
class RigidBodyState : public FunctionObject {
public:
    RigidBodyState(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "rigidBodyState"; }
    // (the bodies' state only: nothing of the mesh is kept)
    bool supportsMeshChange() const override { return true; }
    // OpenFOAM 13/14 write the state at the start time too.
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override {}
    void write() override;

private:
    double angleFactor_ = 1, omegaFactor_ = 1;
    std::string angleName_, omegaName_;
    std::set<std::string> headerDone_;
};

// multiValveEngineState (OpenFOAM 13): a row per write of the piston's
// position from TDC, speed, displacement and clearance, then each valve's
// lift, speed and displacement (the multiValveEngine mover's state).
class MultiValveEngineState13 : public FunctionObject {
public:
    MultiValveEngineState13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "multiValveEngineState"; }
    void execute() override {}
    bool foundationExecuteAtStart() const override { return true; }
    void write() override;

private:
    bool headerWritten_ = false;
};

// mapFields: fields mapped onto the mesh of another region of the case
// (constant/<mapRegion>/polyMesh) by cell overlap volumes (optionally with
// each source value extrapolated by its gradient to the overlap centroid),
// the patches by face overlap areas (OpenFOAM meshToMesh cellVolumeWeight or
// correctedCellVolumeWeight with faceAreaWeightAMI; consistent, or with
// patchMap and cuttingPatches), written to
// <time>/<mapRegion>/ at write times as calculated fields.
class MapFields : public FunctionObject {
public:
    MapFields(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "mapFields"; }
    void execute() override { run(false); }
    void write() override { run(true); }

private:
    struct PatchMap {
        std::string name;
        label size = 0;
        label start = 0;
        bool empty = false;
        bool cutting = false;    // values of the patch cells
        bool processor = false;  // values of the cells across (decomposed runs)
        label sourcePatch = -1;
        MeshOverlaps overlaps;  // weights: overlap area / face area
    };
    void run(bool doWrite);
    template <class T>
    io::FieldData map(const fv::VolField<T>& f, int nc) const;
    std::string region_;
    std::vector<std::string> fields_;
    PolyMesh targetMesh_;
    label tgtCells_ = 0;
    bool corrected_ = false;
    MeshOverlaps cells_;
    std::vector<double> srcCentres_;  // correctedCellVolumeWeight
    std::vector<PatchMap> patches_;
    std::vector<parallel::ProcessorPatch> tgtProc_;  // the mapped region's processor patches
    std::shared_ptr<MappedRegion> mapped_;           // the region's mapped fields (serial)
};

// fieldValueDelta: add, subtract, min, max or average of the results of two
// surfaceFieldValue/volFieldValue objects (region1, region2), by field.
class FieldValueDelta : public FunctionObject {
public:
    FieldValueDelta(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "fieldValueDelta"; }
    void execute() override;
    void write() override;

private:
    std::string operation_;
    std::unique_ptr<FunctionObject> regions_[2];
    bool headerWritten_ = false;
};

// multiFieldValue (OpenFOAM v2412): runs its `functions` (scalar or vector
// results) and combines their result entries entry by entry with
// `operation` (sum/add, subtract, divide, cmptDivide, min, max, average).
class MultiFieldValue : public FunctionObject {
public:
    MultiFieldValue(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "multiFieldValue"; }
    void execute() override {}
    void write() override;
    // (the functions' own state and results, under their scoped names)
    std::string stateEntry() const override {
        std::string s;
        for (const auto& f : functions_) {
            const std::string e = f->stateEntry();
            if (e.empty()) continue;
            if (!s.empty()) s += "\n";
            s += e;
        }
        return s;
    }
    std::string resultsEntry() const override {
        std::string s;
        for (const auto& f : functions_) s += f->resultsEntry();
        return s;
    }

private:
    std::string operation_;
    std::vector<std::unique_ptr<FunctionObject>> functions_;
    std::vector<std::vector<std::string>> resultFields_;
    bool headerWritten_ = false;
};

// limitFields: clips scalar fields (cells and boundary values) and the
// magnitude of vector cell values, in place.
class LimitFields : public FunctionObject {
public:
    LimitFields(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "limitFields"; }
    void execute() override;
    void write() override;

private:
    std::vector<std::string> fields_;
    bool lower_ = false, upper_ = false;
    double min_ = 0, max_ = 0;
};

// reference: scale*(field - sampled value + offset); the sample is taken
// at `position` (cell or cellPoint), zero without one.
class Reference : public FunctionObject {
public:
    Reference(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "reference"; }
    void execute() override;
    void write() override;

private:
    template <class T>
    T sampleValue(const fv::VolField<T>& f) const;
    template <class T>
    void compute(const fv::VolField<T>& f, std::unique_ptr<fv::VolField<T>>& out);
    std::string field_, result_;
    double scale_ = 1;
    bool sample_ = false;
    Vec3 position_{};
    label cell_ = -1;
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    CellPointInterpolation::Weights weights_{};
    std::unique_ptr<fv::volScalarField> scalarResult_;
    std::unique_ptr<fv::volVectorField> vectorResult_;
    io::DimensionSet dims_;
    // OpenFOAM v2412 refValue (a Function1); V1912: the v1912 rule.
    enum class RefKind { V1912, Sample, FunctionObject, Constant };
    RefKind refKind_ = RefKind::V1912;
    std::string refObject_, refResult_;
    bool refDefault_ = false;
    std::vector<double> refDefaultValue_, refConstant_;
};

// hydrostaticPressure (initialisationFunctionObjects): reads ph_rgh and, at
// the first time step (or with reInitialise), lets the buoyant solver set
// p_rgh, p and rho from it (see Host::hydrostaticPressure); ph_rgh is
// written at write times.
class HydrostaticPressure : public FunctionObject {
public:
    HydrostaticPressure(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "hydrostaticPressure"; }
    void execute() override {}
    std::vector<io::FieldData> writeData() const override;

private:
    io::FieldData phData_;
    std::unique_ptr<fv::volScalarField> ph_;
};

// OpenFOAM v1912 coordSystem::cylindrical: a base rotation (axes as
// columns) and, per point, the radial/tangential/axial axes.
struct CylindricalSystem {
    Vec3 origin{};
    Vec3 c0{1, 0, 0}, c1{0, 1, 0}, c2{0, 0, 1};  // columns of the base rotation

    static scalar magOf(const Vec3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
    static Vec3 crossOf(const Vec3& a, const Vec3& b) {
        return Vec3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    }
    // coordinateRotation::findOrthogonal
    static Vec3 findOrthogonal(const Vec3& a) {
        const scalar v[3] = {a.x, a.y, a.z};
        int maxCmpt = 0;
        scalar maxVal = std::abs(v[0]);
        for (int k = 1; k < 3; ++k) {
            if (maxVal < std::abs(v[k])) {
                maxVal = std::abs(v[k]);
                maxCmpt = k;
            }
        }
        const int cmpt = maxCmpt == 2 ? 0 : maxCmpt + 1;
        scalar d[3] = {0, 0, 0};
        d[cmpt] = v[maxCmpt] < 0 ? -1 : 1;
        return Vec3{d[0], d[1], d[2]};
    }
    // axes::rotation(axis1, axis2, order): order 0 E1_E2, 1 E2_E3, 2 E3_E1.
    void setAxes(const Vec3& axis1, const Vec3& axis2, int order, const std::string& where) {
        const scalar m1 = magOf(axis1);
        if (m1 < scalar(1e-150)) throw std::runtime_error(where + ": the dominant axis has zero length");
        const Vec3 ax1{axis1.x / m1, axis1.y / m1, axis1.z / m1};
        Vec3 ax2 = magOf(axis2) < scalar(1e-150) ? findOrthogonal(axis1) : axis2;
        auto removeColinear = [&](Vec3 a) {
            const scalar d = ax1.x * a.x + ax1.y * a.y + ax1.z * a.z;
            return Vec3{a.x - d * ax1.x, a.y - d * ax1.y, a.z - d * ax1.z};
        };
        ax2 = removeColinear(ax2);
        scalar m2 = magOf(ax2);
        if (m2 < scalar(1e-15)) {
            ax2 = removeColinear(findOrthogonal(axis1));
            m2 = magOf(ax2);
            if (m2 < scalar(1e-15)) throw std::runtime_error(where + ": no second axis");
        }
        ax2 = Vec3{ax2.x / m2, ax2.y / m2, ax2.z / m2};
        if (order == 0) {
            c0 = ax1, c1 = ax2, c2 = crossOf(ax1, ax2);
        } else if (order == 1) {
            c0 = crossOf(ax1, ax2), c1 = ax1, c2 = ax2;
        } else {
            c0 = ax2, c1 = crossOf(ax1, ax2), c2 = ax1;
        }
    }
    // origin and rotation (or coordinateRotation) of a coordinate-system
    // dictionary; rotation types cylindrical (axis) and axes.
    void read(const io::Dictionary& cs) {
        cs.readIfPresent("origin", origin);
        const io::Dictionary* rd = cs.findDict("rotation");
        if (!rd) rd = cs.findDict("coordinateRotation");
        if (!rd) throw std::runtime_error(cs.path() + ": no rotation entry for the cylindrical coordinate system");
        const std::string type = rd->getOrDefault<std::string>("type", "axes");
        if (type == "cylindrical" || type == "cylindricalRotation") {
            const Vec3 axis = rd->found("axis") ? rd->get<Vec3>("axis") : rd->get<Vec3>("e3");
            setAxes(axis, Vec3{}, 2, rd->path());
        } else if (type == "axes" || type == "axesRotation") {
            if (rd->found("e1") && rd->found("e2")) {
                setAxes(rd->get<Vec3>("e1"), rd->get<Vec3>("e2"), 0, rd->path());
            } else if (rd->found("e2") && rd->found("e3")) {
                setAxes(rd->get<Vec3>("e2"), rd->get<Vec3>("e3"), 1, rd->path());
            } else if (rd->found("e3") && rd->found("e1")) {
                setAxes(rd->get<Vec3>("e3"), rd->get<Vec3>("e1"), 2, rd->path());
            } else {
                setAxes(rd->get<Vec3>("axis"), rd->get<Vec3>("direction"), 2, rd->path());
            }
        } else {
            io::refuse("coordinateSystem",
                       rd->path() + ": rotation type " + type +
                           " of a cylindrical coordinate system (cylindrical and axes are supported)");
        }
    }
    // cylindrical::R(global): radial, tangential and axial columns.
    void R(const Vec3& p, Vec3& r0, Vec3& r1, Vec3& r2) const {
        const Vec3 ax1 = c2;
        Vec3 ax2{p.x - origin.x, p.y - origin.y, p.z - origin.z};
        const scalar d = ax1.x * ax2.x + ax1.y * ax2.y + ax1.z * ax2.z;
        ax2 = Vec3{ax2.x - d * ax1.x, ax2.y - d * ax1.y, ax2.z - d * ax1.z};
        const scalar m = magOf(ax2);
        r2 = c2;
        if (m < scalar(1e-15)) {
            r0 = c0;
            r1 = c1;
            return;
        }
        r0 = Vec3{ax2.x / m, ax2.y / m, ax2.z / m};
        r1 = crossOf(ax1, r0);
    }
    // invTransform(R(p), v) = R^T & v
    Vec3 toLocal(const Vec3& p, const Vec3& v) const {
        Vec3 r0, r1, r2;
        R(p, r0, r1, r2);
        return Vec3{r0.x * v.x + r0.y * v.y + r0.z * v.z, r1.x * v.x + r1.y * v.y + r1.z * v.z,
                    r2.x * v.x + r2.y * v.y + r2.z * v.z};
    }
    // localPosition: (r, theta, z) from the base rotation.
    Vec3 localPosition(const Vec3& p) const {
        const Vec3 q{p.x - origin.x, p.y - origin.y, p.z - origin.z};
        const scalar x = c0.x * q.x + c0.y * q.y + c0.z * q.z;
        const scalar y = c1.x * q.x + c1.y * q.y + c1.z * q.z;
        const scalar z = c2.x * q.x + c2.y * q.y + c2.z * q.z;
        return Vec3{std::hypot(x, y), std::atan2(y, x), z};
    }
};

// momentum: linear momentum sum(rho U V) of the whole mesh and its volume.
class Momentum : public FunctionObject {
public:
    Momentum(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "momentum"; }
    void execute() override;
    std::vector<io::FieldData> writeData() const override;

private:
    double rhoRef_ = 1, volume_ = 0;
    bool writeToFile_ = true, headerWritten_ = false;
    Vec3 momentum_{};
    std::vector<scalar> volumes_;
    // cylindrical true: angular momentum (and writePosition's cyl_* fields).
    bool cylindrical_ = false, writePosition_ = false;
    bool writeMomentum_ = false;  // v2412: the momentum field
    CylindricalSystem cs_;
    Vec3 angular_{};
    std::vector<Vec3> cellCentres_, faceCentres_;
    void report();  // log lines and the row of the momentum file
};

// checkMesh (OpenFOAM 13): the mesh checks of a changing mesh. Only
// written to the log in OpenFOAM unless stopAt is set: VelaCFD does not
// run the checks (a notice says so) and refuses a stopAt.
class CheckMesh13 : public FunctionObject {
public:
    CheckMesh13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "checkMesh"; }
    void execute() override {}
};

// stopAtTimeStep (OpenFOAM 13): ends the run (action, default writeNow)
// once the time step falls below minDeltaT (in user time units).
class StopAtTimeStep13 : public FunctionObject {
public:
    StopAtTimeStep13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "stopAtTimeStep"; }
    void execute() override;

private:
    double minDeltaT_ = 0;  // seconds
    Host::StopAt action_ = Host::StopAt::writeNow;
    bool stopped_ = false;
};

// norm (OpenFOAM v2412): the field divided by a norm (L1: sum of |x| over
// the cells; L2/Lp: |x| per value; max: the largest |x| of cells and
// boundary faces; composite: a Function1 of time; divisorField: a scalar
// field), each stabilised by SMALL as OpenFOAM's stabilise.
class Norm : public FunctionObject {
public:
    Norm(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "norm"; }
    void execute() override;
    void write() override;

private:
    std::string field_, result_, norm_, divisorField_;
    bool namedResult_ = false;
    std::string defaultResult(double t) const;
    double p_ = 2;
    std::unique_ptr<fv::Function1<scalar>> divisor_;
    std::unique_ptr<fv::volScalarField> s_;
    std::unique_ptr<fv::volVectorField> v_;
    io::DimensionSet dims_;
};

// abort: ends the run when its file appears (nextWrite, writeNow or
// noWriteNow, from the next time step), as OpenFOAM's Time::stopAt.
class Abort : public FunctionObject {
public:
    Abort(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "abort"; }
    void execute() override;
    void end() override;

    bool supportsMeshChange() const override { return true; }

private:
    void removeFile() const;
    std::string file_;
    Host::StopAt action_ = Host::StopAt::nextWrite;
    bool triggered_ = false;
};

// setTimeStep: deltaT (a Function1 of time) replaces the time step the
// solver sets each step (adjustTimeStep must be on), as OpenFOAM v1912.
class SetTimeStep : public FunctionObject {
public:
    SetTimeStep(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "setTimeStep"; }
    void execute() override {}
};

// setTimeStepFaRegion (v2412): shortens the step so that the finite-area
// films' Courant number stays below regionFaMaxCo (controlDict).
class SetTimeStepFaRegion : public FunctionObject {
public:
    SetTimeStepFaRegion(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "setTimeStepFaRegion"; }
    void execute() override {}
};

// OpenFOAM 13 fluidMaxDeltaT: the time step limited by a maxCo and a
// maxDeltaT given as Function1s of time (user time: crank-angle degrees
// under an engine userTime), min(maxDeltaT(t), maxCo(t)/Co dt).
class FluidMaxDeltaT : public FunctionObject {
public:
    FluidMaxDeltaT(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "fluidMaxDeltaT"; }
    void execute() override {}
    double maxDeltaT(double t, double co, double dt) const override;

private:
    std::shared_ptr<fv::Function1<scalar>> maxCo_, maxDeltaT_;
    double scale_ = 1;
};

// fieldCoordinateSystemTransform: vector fields in the axes of
// `coordinateSystem` (scalars copied), as <field>:Transformed.
class FieldCoordinateSystemTransform : public FunctionObject {
public:
    FieldCoordinateSystemTransform(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "fieldCoordinateSystemTransform"; }
    void execute() override;
    void write() override;

private:
    struct Result {
        std::string field;
        std::unique_ptr<fv::volScalarField> s;
        std::unique_ptr<fv::volVectorField> v;
        io::DimensionSet dims;
    };
    std::vector<std::string> fields_;
    Vec3 e1_{1, 0, 0}, e2_{0, 1, 0}, e3_{0, 0, 1};
    std::vector<Result> results_;
    // A cylindrical coordinate system: rotations per cell and boundary face.
    bool cylindrical_ = false;
    CylindricalSystem cs_;
    std::vector<Vec3> cellCentres_, boundaryCentres_;
    void transformCylindrical(const fv::volVectorField& x, fv::volVectorField& out);
};

// processorField: processorID, the rank of each cell's processor.
class ProcessorField : public FunctionObject {
public:
    ProcessorField(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "processorField"; }
    void execute() override;
    void write() override;

private:
    std::unique_ptr<fv::volScalarField> field_;
    io::DimensionSet dims_;
};

// blendingFactor: the blending factor of a field's convection scheme. For
// CoBlended, as OpenFOAM, 1 - the smallest face factor of each cell
// (evaluated at execute, with that step's deltaT and flux), and the cells
// below tolerance, above 1 - tolerance and between counted. For schemes
// that do not blend, as OpenFOAM, the factor stays 0 and every cell counts
// as "scheme 1". localBlended and DEShybrid are refused.
class BlendingFactor : public FunctionObject {
public:
    BlendingFactor(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "blendingFactor"; }
    void execute() override;
    void write() override;

private:
    std::string field_, scheme_, phiName_;
    fv::DivScheme div_;  // CoBlended: the convection scheme
    std::unique_ptr<fv::volScalarField> result_;
    io::DimensionSet dims_;
    bool headerWritten_ = false;
    // DEShybrid: the scheme. tolerance_: the count tolerance.
    std::shared_ptr<const fv::DesHybridScheme> des_;
    scalar tolerance_ = scalar(1e-3);
};

// nearWallFields: copies of fields whose values on the selected patches are
// the cellPoint-interpolated values a distance inside the domain, along the
// inward face normal from each face centre (tracked through the cells).
class NearWallFields : public FunctionObject {
public:
    NearWallFields(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "nearWallFields"; }
    void execute() override;
    void write() override;

private:
    struct Pair {
        std::string source, result;
        std::unique_ptr<fv::volScalarField> s;
        std::unique_ptr<fv::volVectorField> v;
        io::FieldData original;
    };
    std::vector<Pair> pairs_;
    std::vector<label> patchIds_;
    std::vector<label> bFaces_;  // boundary-array index of each sampled face
    // The tracks ending on this processor: the sampled face's processor and
    // entry in its bFaces_, and the interpolation weights at the end point.
    std::vector<long long> endOrigin_, endIndex_;
    std::vector<CellPointInterpolation::Weights> weights_;
    std::unique_ptr<CellPointInterpolation> cellPoint_;
};

// streamFunction: the 2-D stream function (point field, flux per unit
// depth), walked over the mesh edges from the first point of the first
// boundary face without flux (psi 0 there), as OpenFOAM v1912.
class StreamFunction : public FunctionObject {
public:
    StreamFunction(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "streamFunction"; }
    void execute() override;
    void write() override;

private:
    std::string phi_, result_;
    Vec3 normal_{};    // the empty direction
    int slabDir_ = 2;  // its coordinate axis
    std::vector<double> psi_;
    bool computed_ = false;
};

// vtkWrite: the mesh and fields as VTK XML files (internal.vtu, one .vtp per
// patch, .vtm blocks and a .vtm.series), laid out as OpenFOAM v1912.
class VtkWrite : public FunctionObject {
public:
    VtkWrite(Host& host, std::string name, const io::Dictionary& dict);
    ~VtkWrite() override;
    std::string type() const override { return "vtkWrite"; }
    void execute() override {}
    void write() override;

private:
    std::vector<std::string> fields_;
    std::vector<label> patches_;
    bool ascii_ = false, internal_ = true, boundary_ = true, interpolate_ = false, writeIds_ = false;
    int precision_ = 6;
    // Cell shapes: VTK type and point list of each cell.
    std::vector<std::uint8_t> types_;
    std::vector<std::int32_t> conn_, offsets_;
    std::vector<std::int32_t> faces_, faceOffsets_;  // polyhedra: face streams, end offsets (-1 other cells)
    std::unique_ptr<CellPointInterpolation> cellPoint_;
    std::vector<std::pair<std::string, std::string>> series_;  // time, file
    // OpenFOAM v2412 `regions` in a multi-region case: one vtkWrite per
    // region (vtkWriteRegion), all writing to postProcessing/<group>/<region>
    // and the group's <case>-regions files.
    std::string region_, group_;
    // `selection`: the written mesh is this subset of the cells.
    std::unique_ptr<utilities::MeshSubset> sub_;
    void makeSubset(const io::Dictionary& selection);
};

// setFlow, as OpenFOAM v1912. Modes:
//   function  U = scale(t) velocity(t) in the cells, phi its flux on every
//             face, fixedValue patches set to velocity(t) (unscaled, with
//             the reverse sign)
//   rotation  U = omega(t) (-z, 0, x) about origin (cells and raw patch
//             values at the face centres), U & R, phi = flux(U)
//   vortex2D  U = (-sin(2 pi z) sin^2(pi x), 0, sin(2 pi x) sin^2(pi z)) & R;
//             phi from the point stream function sin^2(pi x) sin^2(pi z)/pi
//             summed along each face's edges (times dy)
//   vortex3D  U = the 3-D deformation field & R; phi = the same field at
//             the face centres & Sf (relative to origin on internal faces,
//             absolute on boundary faces, as v1912)
// with R = (refDir, axis, refDir^axis) as rows, U and phi reversed after
// reverseTime and multiplied by scale(t). The rotation and vortex modes
// accept only zeroGradient and empty U patches.
class SetFlow : public FunctionObject {
public:
    SetFlow(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "setFlow"; }
    void execute() override;
    void write() override;

private:
    enum class Mode { function, rotation, vortex2D, vortex3D };
    void executeFunction(double t);
    Mode mode_ = Mode::function;
    std::unique_ptr<fv::Function1<scalar>> scale_;
    std::unique_ptr<fv::Function1<Vec3>> velocity_;
    std::unique_ptr<fv::Function1<scalar>> omega_;
    Vec3 origin_{};
    Tensor R_{};
    double reverseTime_ = -1;
    bool hasReverse_ = false;
};

// valueAverage: running averages of another function object's results
// (fieldMinMax, surfaceFieldValue, volFieldValue), as OpenFOAM v1912:
// mean = (1 - b) mean + b value with b = dt/Dt (Dt the summed time steps),
// or dt/window once Dt - dt reaches the window.
// binField (OpenFOAM v2412), binModel singleDirectionUniformBin: sums of a
// volume field over uniform bins along a direction, from the cells of the
// cellZones (internal) and the faces of the patches (patch, or its normal and
// tangential parts with decomposePatchValues; for non-vector fields that
// drops the patch values, as v2412 does), optionally cumulative. One
// postProcessing/<name>/<t0>/<field>Bin.dat per field, a row per execute.
class BinField : public FunctionObject {
public:
    BinField(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "binField"; }
    void execute() override;
    void write() override {}

private:
    void initialise();
    std::vector<std::string> fields_;
    std::vector<label> patches_;
    std::vector<std::vector<label>> zoneCells_;
    bool decompose_ = false, cumulative_ = false, headerWritten_ = false;
    int nBin_ = 1;
    double min_ = 1e300, max_ = 1e300, width_ = 0;
    Vec3 dir_{};
};

class ValueAverage : public FunctionObject {
public:
    ValueAverage(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "valueAverage"; }
    void execute() override;
    void write() override {}
    // v2412: each field's totalTime (and an exact window's stored times
    // and values), and the means as results; a restart continues them.
    std::string stateEntry() const override;
    std::string resultsEntry() const override;
    bool stateAtConstruction() const override { return v2412_; }

private:
    void readRestart();
    std::string source_;
    std::vector<std::string> fields_;
    std::vector<std::vector<double>> means_;
    // windowType exact: per field the (age, value) pairs inside the window.
    std::vector<std::deque<std::pair<double, std::vector<double>>>> windows_;
    std::vector<double> totalTime_;  // per field
    double window_ = -1;
    bool exact_ = false, headerWritten_ = false, v2412_ = false;
};

// writeDictionary: lists the monitored dictionaries in the log.
// Curle: the compact-source Curle acoustic analogy pressure
// p'(x) = r.dF/dt / (4 pi c0 |r|^2), r = x - x0, with F = sum of p Sf over
// the patches and x0 their area-weighted centre (OpenFOAM v1912: only the
// far-field term). dF/dt uses the ddt scheme on the old-time levels that
// p gets when first asked for, so the first value is zero.
class Curle : public FunctionObject {
public:
    Curle(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "Curle"; }
    void execute() override;
    void write() override;
    void afterStep() override;

private:
    Vec3 force() const;
    void compute();
    // OpenFOAM v2412 form: the acoustic pressure p(Curle) at observer
    // points (input point) or at the face centres of a surface file (input
    // surface), written per observer (output point, observer<i>.dat) or as
    // an EnSight surface series (output surface).
    void execute2412();
    std::vector<scalar> pBoundary() const;
    bool v2412_ = false;
    bool surfaceOut_ = false, ensightBinary_ = false, ensightCollate_ = true;
    std::string pName_ = "p";
    std::vector<Vec3> observers_;
    std::vector<Vec3> surfPoints_;
    std::vector<label> surfConn_, surfOffsets_;
    EnsightSurfaceSeries series_;
    std::vector<scalar> pb0_, pb00_;  // p's patch values at the old and old-old times
    std::vector<label> patchIds_;
    double c0_ = 0;
    std::string result_;
    Vec3 x0_{};
    Vec3 F0_{}, F00_{};
    bool have0_ = false, have00_ = false;
    bool published_ = false;  // the field exists from the first execute
    bool copied00_ = false;   // F00_ is a copy of F0_ (no old-old time yet)
    std::unique_ptr<fv::volScalarField> field_;
    io::DimensionSet dims_;
};

// randomise: <field>Random = field + magPerturbation * a random unit
// direction per cell (2u - 1 normalised, u uniform in [0, 1) from a fresh
// drand48 generator seeded 1234567 at every execution, each u from two
// 31-bit draws), as OpenFOAM v1912. Boundary values are copied.
class Randomise : public FunctionObject {
public:
    Randomise(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "randomise"; }
    void execute() override;
    void write() override;

private:
    std::string field_, result_;
    double mag_ = 0;
    bool done_ = false;
    io::DimensionSet dims_;
    std::unique_ptr<fv::volScalarField> s_;
    std::unique_ptr<fv::volVectorField> v_;
};

// columnAverage: the arithmetic mean of each field over the columns of
// cells extruded from the patches' faces (walking to the face opposite the
// one entered by until a boundary); cells in no column count to the first
// one, as OpenFOAM v1912.
class ColumnAverage : public FunctionObject {
public:
    ColumnAverage(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "columnAverage"; }
    void execute() override;
    void write() override;

private:
    struct Item {
        std::string field, result;
        std::unique_ptr<fv::volScalarField> s;
        std::unique_ptr<fv::volVectorField> v;
        std::unique_ptr<fv::VolField<SymmTensor>> t;
        io::FieldData original;
    };
    template <class T>
    void average(const fv::VolField<T>& src, fv::VolField<T>& out, const io::FieldData& original) const;
    std::vector<label> column_;
    std::vector<double> count_;
    std::vector<Item> items_;
};

// ensightWrite: EnSight Gold files of the cells and the patches (ascii or
// C binary), laid out as OpenFOAM v1912: postProcessing/<name>/<case>.case
// and data/<time index>/{geometry,<field>,time}.
class EnsightWrite : public FunctionObject {
public:
    EnsightWrite(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "ensightWrite"; }
    void execute() override {}
    void write() override;

private:
    struct PatchPart {
        std::string name;
        label fvStart = 0;
        std::vector<label> points;
        std::vector<Vec3> coords;                       // written points (merged in decomposed runs)
        std::vector<label> faces[3];                    // tria3, quad4, nsided (patch-local)
        std::vector<std::vector<label>> facePoints[3];  // written point numbers
    };
    void writeGeometry(const std::filesystem::path& file) const;
    std::vector<std::string> fields_;
    bool binary_ = false;
    bool nodeValues_ = false;
    std::unique_ptr<CellPointInterpolation> cellPoint_;  // nodeValues
    int width_ = 8;
    bool consecutive_ = false, overwrite_ = false, initialised_ = false;
    std::vector<Vec3> points_;                       // written points (merged in decomposed runs)
    std::vector<label> cells_[4];                    // tetra4, pyramid5, penta6, hexa8 (this processor's)
    std::vector<std::vector<label>> cellPoints_[4];  // the written elements' points (all processors')
    std::vector<label> polyCells_;
    std::vector<std::vector<std::vector<label>>> polyFaces_;
    std::vector<PatchPart> parts_;
    std::string geometryDir_;
    std::vector<std::pair<long long, double>> times_;
    std::map<std::string, int> variables_;
};

class WriteDictionary : public FunctionObject {
public:
    WriteDictionary(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "writeDictionary"; }
    bool supportsMeshChange() const override { return true; }
    void execute() override {}
    void write() override {}
};

// surfaceDistance: the distance from cell and boundary face centres to the
// nearest of the geometry surfaces (searchableBox, searchableSphere). As in
// OpenFOAM v1912 every surfaceDistance object shares one "surfaceDistance"
// field; calculateCells no leaves its cell values alone.
class SurfaceDistance : public FunctionObject {
public:
    SurfaceDistance(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "surfaceDistance"; }
    void execute() override;
    void write() override;

private:
    std::unique_ptr<fv::volScalarField> owned_;
    fv::volScalarField* field_ = nullptr;
    std::vector<scalar> cells_, faces_;
    bool calculateCells_ = true;
    io::DimensionSet dims_;
};

// timeActivatedFileUpdate: copies the timeVsFile entry whose time has been
// reached onto fileToUpdate (at the start and after time steps).
class TimeActivatedFileUpdate : public FunctionObject {
public:
    TimeActivatedFileUpdate(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "timeActivatedFileUpdate"; }
    void execute() override;

private:
    struct Entry {
        double time;
        std::string file;
    };
    void update();
    std::string target_;
    std::vector<Entry> entries_;
    std::size_t next_ = 0;
};

// removeRegisteredObject: nothing to do (VelaCFD keeps no object registry
// to trim).
class RemoveRegisteredObject : public FunctionObject {
public:
    RemoveRegisteredObject(Host& host, std::string name, const io::Dictionary& dict)
        : FunctionObject(host, std::move(name), dict) {
        (void)dict.get<std::vector<std::string>>("objects");
    }
    std::string type() const override { return "removeRegisteredObject"; }
    void execute() override {}
};

// heatTransferCoeff: q / (Tref - Tw) on the selected patches, q the wall
// heat flux, Tref a fixed TRef or the wall cell's T (compressible solvers).
// multiphaseInterHtcModel (OpenFOAM v2412, icoReactingMultiphaseInterFoam):
// the same with q = kappaEff snGrad(T) + qr from the phase mixture and
// q / (Tref - Tw + ROOTVSMALL), as multiphaseInterHtcModel(T).
class HeatTransferCoeff : public FunctionObject {
public:
    HeatTransferCoeff(Host& host, std::string name, const io::Dictionary& dict, bool multiphase = false);
    std::string type() const override { return multiphase_ ? "multiphaseInterHtcModel" : "heatTransferCoeff"; }
    void execute() override;
    void write() override;

private:
    std::string result_;
    std::vector<label> patches_;
    bool fixedReference_ = false, multiphase_ = false;
    double TRef_ = 0;
    std::string qrName_ = "qr";
    std::unique_ptr<fv::volScalarField> htc_, q_;
    io::DimensionSet dims_{{1, 0, -3, -1, 0, 0, 0}};
};

// proudmanAcousticPower: P_A = alphaEps rho epsilon (sqrt(2k)/a)^5 and
// L_P = 10 log10(P_A/1e-12), as <name>:P_A and <name>:L_P.
class ProudmanAcousticPower : public FunctionObject {
public:
    ProudmanAcousticPower(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "proudmanAcousticPower"; }
    void execute() override;
    void write() override;

private:
    double alphaEps_ = 0.1, rhoInf_ = 1, aRef_ = 1;
    std::unique_ptr<fv::volScalarField> PA_, LP_;
    io::DimensionSet dimsP_{{1, -1, -3, 0, 0, 0, 0}}, dimsL_{};
};

// DESModelRegions: 1 in the LES cells of a DES model, 0 elsewhere, and the
// LES / RAS shares of the volume.
class DESModelRegions : public FunctionObject {
public:
    DESModelRegions(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "DESModelRegions"; }
    void execute() override;
    void write() override;

private:
    std::string result_;
    std::unique_ptr<fv::volScalarField> field_;
    Array<char> wall_;
    std::vector<scalar> volumes_;
    io::DimensionSet dims_;
    bool headerWritten_ = false;
    bool noDes_ = false;  // no DES model: the field stays 0, execute only logs
    void writeHeader();
};

// fluxSummary: positive, negative, net and absolute flux through faceZones,
// oriented by flipMap (faceZone) or by a direction (faceZoneAndDirection).
class FluxSummary : public FunctionObject {
public:
    FluxSummary(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "fluxSummary"; }
    void execute() override;
    void write() override;

private:
    struct Zone {
        std::string name;
        std::vector<label> faces;
        std::vector<double> signs;
        Vec3 direction{};
        bool hasDirection = false, headerWritten = false;
        scalar area = 0;
        std::vector<Vec3> Sf;  // surface mode: area vectors (faces = cells)
    };
    void writeSurfaces();
    double scaleFactor_ = 1;
    std::vector<Zone> zones_;
    bool surfaceMode_ = false, surfacesReady_ = false;
    std::vector<std::string> surfaceNames_;
    std::string phiName_;
    // cellZoneAndDirection: the faceZones it builds, and their directions.
    std::vector<io::Zone> cellZoneParts_;
    std::vector<Vec3> cellZoneDirs_;
};

// psi/rhoReactionThermoMoleFractions: X_<specie> = W Y_k / W_k with W the
// local mixture's molecular weight, written with the solver's fields (the
// fractions of the previous time step, as OpenFOAM v1912).
class MoleFractions : public FunctionObject {
public:
    MoleFractions(Host& host, std::string name, const io::Dictionary& dict, bool rho);
    std::string type() const override {
        return rho_ ? "rhoReactionThermoMoleFractions" : "psiReactionThermoMoleFractions";
    }
    void execute() override;
    std::vector<io::FieldData> writeData() const override;

private:
    void calculate();
    bool rho_;
    std::vector<std::unique_ptr<fv::volScalarField>> X_;
    io::DimensionSet dims_;
};

// psi/rhoSpecieReactionRates: for every reaction r and specie k the
// volume average over the region (all cells or a cellZone) of omega_r W_k
// (v1912 calculateRR: the net molar rate of the reaction times the
// specie's molecular weight, whether or not the specie takes part), into
// <name>/<start>/<type>.dat at each write.
class SpecieReactionRates : public FunctionObject {
public:
    SpecieReactionRates(Host& host, std::string name, const io::Dictionary& dict, bool rho);
    std::string type() const override { return rho_ ? "rhoSpecieReactionRates" : "psiSpecieReactionRates"; }
    void execute() override {}
    void write() override;

private:
    bool rho_;
    bool all_ = true;
    std::string region_;
    std::vector<label> cells_;
    long long nCells_ = 0;
    double volume_ = 0;
};

// XiReactionRate (XiFoam): at each write, St = Xi Su and wdot = St |grad b|
// (scheme grad(b)) into the time directory.
class XiReactionRate : public FunctionObject {
public:
    XiReactionRate(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "XiReactionRate"; }
    void execute() override {}
    void write() override;

private:
    std::unique_ptr<fv::volScalarField> St_, wdot_;
    io::DimensionSet dimsSt_{{0, 1, -1, 0, 0, 0, 0}}, dimsW_{{0, 0, -1, 0, 0, 0, 0}};
};

// OpenFOAM 13 specieFlux / specieAdvectiveFlux / specieDiffusiveFlux: the
// flux of a specie per unit area (kg/m^2/s), registered and written as the
// surface field <type>(<specie>): flux(phi, Yi, "div(phi,<schemesField>)")
// /magSf and/or the diffusive flux j = -interpolate(DEff) snGrad(Yi).
class SpecieFlux13 : public FunctionObject {
public:
    SpecieFlux13(Host& host, std::string name, const io::Dictionary& dict, std::string type);
    ~SpecieFlux13() override;
    std::string type() const override { return type_; }
    void execute() override;
    bool foundationExecuteAtStart() const override { return true; }
    void write() override;

private:
    std::string type_, field_, schemesField_, resultName_;
    std::unique_ptr<fv::surfaceScalarField> result_;
    bool registered_ = false;
};

// OpenFOAM 13/14 heatFlux: the diffusive energy flux q magSf of the
// thermophysical transport model on every face, stored as the face field
// heatFlux (for patchFlux / surfaceFieldValue after it) and written at write
// times.
class HeatFlux13 : public FunctionObject {
public:
    HeatFlux13(Host& host, std::string name, const io::Dictionary& dict);
    ~HeatFlux13() override;
    std::string type() const override { return "heatFlux"; }
    void execute() override;
    void write() override;
    bool foundationExecuteAtStart() const override { return true; }

private:
    std::string resultName_;
    std::unique_ptr<fv::surfaceScalarField> result_;
    bool registered_ = false;
};

// OpenFOAM 13 bXiProgress: the volume average of 1 - b, written to
// bXiProgress.dat at every write.
class BXiProgress13 : public FunctionObject {
public:
    BXiProgress13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "bXiProgress"; }
    void execute() override {}
    bool foundationExecuteAtStart() const override { return true; }
    void write() override;

private:
    bool headerWritten_ = false;
};

// OpenFOAM 14 bXiQdot: the b-Xi heat release rate bSource (hf_b - hf_u),
// a volScalarField::Internal written as bXiQdot at write times. The XiFluid
// solver keeps the field (of the last corrector).
class BXiQdot14 : public FunctionObject {
public:
    BXiQdot14(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "bXiQdot"; }
    void execute() override {}
    void write() override;
};

// OpenFOAM 13 layerAverage: volume averages of fields over the cell layers
// extruded from patches (a layer is a cell entered by the face opposite the
// one its predecessor was entered by), written at write times as a raw set
// postProcessing/<name>/<time>/layerAverage.xy against the layer centres'
// axis coordinate (symmetric: the two halves folded together).
// OpenFOAM 13 power: the power fields of the stress, pressure and viscous
// forces (stressUSf ... tauDDotGradU), written at write times and visible to
// the function objects after it, and their domain integrals (scaled by
// `factor`) in postProcessing/<name>/<time>/power.dat. Incompressible
// single-phase solvers.
class Power13 : public FunctionObject {
public:
    Power13(Host& host, std::string name, const io::Dictionary& dict);
    ~Power13() override { unregister(); }
    std::string type() const override { return "power"; }
    void execute() override;
    void write() override;
    bool foundationExecuteAtStart() const override { return true; }
    void releaseMesh() override {
        unregister();
        vol_.clear();
        surf_.clear();
    }

private:
    // The face fields are registered for the function objects after this
    // one (surfaceFieldValue of stressUSf on a patch).
    void unregister();
    double factor_ = 1e9;
    // fields_ order: stressUSf, divStressU, divStressDotU, stressDDotGradU,
    // then the same for p and tau; every 4th (0, 4, 8) a face field.
    std::vector<std::unique_ptr<fv::volScalarField>> vol_;
    std::vector<std::unique_ptr<fv::surfaceScalarField>> surf_;
    std::unique_ptr<DatFile> file_;
};

class LayerAverage13 : public FunctionObject {
public:
    LayerAverage13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "layerAverage"; }
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override {}
    void write() override;

private:
    std::vector<label> cellLayer_;
    label nLayers_ = 0;
    std::vector<double> layerVolume_;
    std::vector<Vec3> layerCentre_;
    std::vector<std::string> fields_;
    std::string axis_ = "distance";
    bool symmetric_ = false;
};

// OpenFOAM 13 cutLayerAverage: volume averages of cell fields in slabs
// normal to a direction, the slab bounds graded (nOptimiseIter passes) so
// that each slab holds about the same number of cells; cells that span
// several slabs are cut by the slab planes and shared by volume. Written as
// a raw graph postProcessing/<name>/<time>/cutLayerAverage.xy.
// patchCutLayerAverage (OpenFOAM 13): area-weighted averages of patch face
// values in slabs along a direction, the slab bounds moved so each holds
// about the same number of faces (the direction form, slab averages).
class PatchCutLayerAverage13 : public FunctionObject {
public:
    PatchCutLayerAverage13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "patchCutLayerAverage"; }
    void execute() override {}
    void write() override;
    // OpenFOAM 13 writes the start time's graph too.
    bool foundationExecuteAtStart() const override { return true; }

private:
    struct Weight {
        label face;  // index in the patch
        label layer;
        double value;
    };
    void calcWeights();
    std::vector<Weight> layerWeights(const std::vector<double>& plot, bool normalise) const;
    std::vector<double> apply(const std::vector<double>& faceValues) const;

    std::string patchName_;
    label patchi_ = -1;
    Vec3 direction_{};
    label nLayers_ = 0;
    int nOptimiseIter_ = 2;
    std::vector<std::string> fields_;
    std::string axis_ = "default";
    bool calculated_ = false;
    std::vector<double> pointX_;  // all mesh points
    std::vector<double> faceMinX_, faceMaxX_, faceArea_;
    std::vector<Vec3> faceNormal_, faceCentre_;
    std::vector<label> faceOrder_;  // by faceMinX_
    std::vector<Weight> weights_;
    std::vector<double> distance_, thickness_;
    std::vector<Vec3> position_;
};

class CutLayerAverage13 : public FunctionObject {
public:
    CutLayerAverage13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "cutLayerAverage"; }
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override {}
    void write() override;

private:
    struct Weight {
        label cell;
        label layer;
        double value;
    };
    void calcWeights();
    // Volume of cell c on one side (below: x < iso) of the plane x = iso.
    double cutVolume(label c, double iso, bool below) const;
    std::vector<Weight> layerWeights(const std::vector<double>& plot, bool normalise) const;
    std::vector<double> apply(const std::vector<double>& cellValues) const;

    Vec3 direction_{};
    label nLayers_ = 0;
    int nOptimiseIter_ = 2;
    std::vector<std::string> fields_;
    std::string axis_ = "default";
    bool calculated_ = false;
    // Mesh data (PolyMesh numbering).
    std::vector<double> pointX_;
    std::vector<std::vector<label>> cellFaces_;
    std::vector<double> cellMinX_, cellMaxX_;
    std::vector<Vec3> faceCentre_;
    std::vector<double> cellVolume_;
    std::vector<Vec3> cellCentre_;
    // Results.
    std::vector<Weight> weights_;
    std::vector<double> distance_, thickness_;
    std::vector<Vec3> position_;
};

// OpenFOAM 13 uniform (a uniform volScalarField or volVectorField), tr (the
// trace of a tensor field) and multiply (the product of fields), written as
// calculated fields at write times and visible to the function objects after
// them.
class FieldExpression13 : public FunctionObject {
public:
    enum class Kind { uniform, tr, multiply, reconstruct };
    FieldExpression13(Host& host, std::string name, const io::Dictionary& dict, Kind kind);
    std::string type() const override;
    // OpenFOAM 13 fieldExpression: executed and written at the start time.
    bool foundationExecuteAtStart() const override { return true; }
    void execute() override;
    void write() override;

private:
    Kind kind_;
    std::vector<std::string> fields_;
    std::string resultName_;
    scalar sValue_ = 0;
    Vec3 vValue_{};
    bool vector_ = false;
    io::DimensionSet dims_;
    std::unique_ptr<fv::volScalarField> s_;
    std::unique_ptr<fv::volVectorField> v_;
    std::unique_ptr<fv::VolField<Tensor>> t_;  // multiply of two vectors
    // The start-time call: an input that does not exist yet (fieldAverage
    // creates its means at its first execute) gives no result, as OpenFOAM
    // 13's fieldExpression does; later calls refuse a missing input.
    bool first_ = true;
};

// OpenFOAM 13 Qdot: the combustion model's heat-release rate (W/m^3),
// written as the field Qdot.
class Qdot13 : public FunctionObject {
public:
    Qdot13(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "Qdot"; }
    void execute() override {}
    void write() override;

private:
    std::string field_ = "Qdot";
};

// extractEulerianParticles: particles of a phase crossing a faceZone,
// collected into lagrangian/eulerianParticleCloud (injectedParticle
// format). See extract_eulerian_particles.cpp.
class ExtractEulerianParticles : public FunctionObject {
public:
    ExtractEulerianParticles(Host& host, std::string name, const io::Dictionary& dict);
    ~ExtractEulerianParticles() override;
    std::string type() const override { return "extractEulerianParticles"; }
    void execute() override;
    void write() override;

private:
    struct Particle {
        label faceIHit = -1;
        Vec3 VC{}, VU{};
        double V = 0;
    };
    struct Injected {
        Vec3 position, U;
        label tag;
        double soi, d;
        label origId;
    };
    static Particle sumParticles(const Particle& a, const Particle& b);
    void collect(double time, label region);
    std::string stateEntry() const override;

    std::string zoneName_, alphaName_, UName_ = "U", rhoName_ = "rho", phiName_ = "phi";
    double alphaThreshold_ = 0.1, minDiameter_ = 1e-150, maxDiameter_ = 1e15;
    label nLocations_ = 0;
    std::vector<label> zoneFv_, patchId_, fineToCoarse_, regions0_;
    Array<label> zoneIdx_;
    std::vector<Vec3> Cf_;
    std::vector<std::vector<label>> edgeFaces_, faceEdges_;
    // Decomposed runs (v2412): zone faces before this processor's (all
    // processors' zones, as OpenFOAM's globalIndex), coarse faces before
    // this processor's, faces on the neighbour side of a processor patch
    // (never blocked), and per patch edge the global ids of its two points
    // when both are on processor patches (-1 otherwise).
    long long zoneOffset_ = 0, coarseOffset_ = 0;
    std::vector<char> procNeighbour_;
    std::vector<std::array<long long, 2>> edgeKey_;
    std::vector<Particle> particles_;
    std::map<label, label> regionToParticle_;
    std::vector<Injected> cloud_;
    label nCollected_ = 0, nDiscarded_ = 0;
    double collectedVolume_ = 0, discardedVolume_ = 0;
};

// Parcel selection of dataCloud and vtkCloud (v1912
// Detail::parcelSelection).
class ParcelSelection {
public:
    // Reads (and checks) the entries now, so that -strict sees them used.
    void setDict(const io::Dictionary* d);
    // True if a filter applies; selected() then flags the parcels.
    bool calculate(const lagrangian::KinematicCloud::Objects& o, std::ostream& log, bool doLog);
    const std::vector<char>& selected() const { return selected_; }
    bool active() const { return dict_ && !dict_->empty(); }

private:
    const io::Dictionary* dict_ = nullptr;
    std::vector<char> selected_;
};

// cloudInfo: per cloud, parcel count, mass, Dmax, D10 and D32 at each write
// (of the parcels a v2412 `selection` chooses, when it has one).
class CloudInfo : public FunctionObject {
public:
    CloudInfo(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "cloudInfo"; }
    void execute() override {}
    void write() override;

private:
    std::vector<std::string> clouds_;
    ParcelSelection selection_;  // v2412 `selection`: totals over chosen parcels
};

// dataCloud: "x y z value" of one parcel field per cloud and write.
class DataCloud : public FunctionObject {
public:
    DataCloud(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "dataCloud"; }
    void execute() override {}
    void write() override;

private:
    int precision_;
    std::vector<std::string> clouds_;
    std::string field_, dir_;
    ParcelSelection selection_;
};

// vtkCloud: the parcels and their fields as VTK poly data.
class VtkCloud : public FunctionObject {
public:
    VtkCloud(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "vtkCloud"; }
    void execute() override {}
    void write() override;
    std::string stateEntry() const override;

private:
    bool ascii_ = false, useVerts_ = false, prune_ = false;
    int precision_;
    std::vector<std::string> clouds_, fields_;
    std::string dir_;
    ParcelSelection selection_;
    struct Written {
        std::string file;
        std::vector<std::string> fields;
    };
    std::map<std::string, Written> props_;
    std::map<std::string, std::vector<std::pair<std::string, double>>> series_;
};

// particleDistribution: normalised histograms of parcel fields.
class ParticleDistribution : public FunctionObject {
public:
    ParticleDistribution(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "particleDistribution"; }
    void execute() override {}
    void write() override;

private:
    std::string cloud_, tagField_ = "none", format_;
    std::vector<std::pair<std::string, double>> bins_;
};

// icoUncoupledKinematicCloud: a kinematic cloud (constant/<name>Properties)
// evolved through the flow of an incompressible solver at every execute,
// with rho from transportProperties, mu = rho nu and g from constant/g.
class IcoUncoupledKinematicCloud : public FunctionObject {
public:
    IcoUncoupledKinematicCloud(Host& host, std::string name, const io::Dictionary& dict);
    ~IcoUncoupledKinematicCloud() override;
    std::string type() const override { return "icoUncoupledKinematicCloud"; }
    void execute() override;
    std::vector<io::FieldData> writeData() const override;

private:
    MeshGeometry geometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    std::unique_ptr<lagrangian::KinematicCloud> cloud_;
    std::unique_ptr<fv::volScalarField> rho_, mu_;
    Array<scalar> rhoP_, muP_;
    Array<Vec3> UP_;
};

// OpenFOAM 13's Lagrangian library: the kinematicParticleCloud function
// object (a one-way cloud moved by the carrier velocity, see
// vela/lagrangian/cloud13.hpp) and its cloudAge function (the particles'
// age field). The cloud is solved after each time step and written at the
// write times.
class KinematicParticleCloud : public FunctionObject {
public:
    KinematicParticleCloud(Host& host, std::string name, const io::Dictionary& dict);
    ~KinematicParticleCloud() override;
    std::string type() const override { return "kinematicParticleCloud"; }
    void execute() override;
    void write() override;
    lagrangian::Cloud13& cloud() { return *cloud_; }
    // The cloud of this name in this run (nullptr if none yet).
    static KinematicParticleCloud* find(const Host& host, const std::string& name);

private:
    MeshGeometry geometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<lagrangian::Cloud13> cloud_;
};

class CloudAge : public FunctionObject {
public:
    CloudAge(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "cloudAge"; }
    void execute() override {}
};

// OpenFOAM 13's LagrangianDistribution (the PDF and CDF of particle fields
// of a kinematicParticleCloud at the write times) and cloudSurfaceDistribution
// (the same of the particles crossing a patch, summed over the run),
// written as raw sets in postProcessing/<name>/<time>/<field>[_<cmpt>].xy.
class LagrangianDistribution : public FunctionObject {
public:
    LagrangianDistribution(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "LagrangianDistribution"; }
    void execute() override {}
    void write() override;

private:
    KinematicParticleCloud* cloud_ = nullptr;
    std::vector<std::string> fields_, weightFields_;
    int nBins_ = 0;
};

class CloudSurfaceDistribution : public FunctionObject {
public:
    CloudSurfaceDistribution(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "cloudSurfaceDistribution"; }
    void execute() override {}
    void write() override;

private:
    void add(const std::vector<lagrangian::Cloud13::Values>& particles);
    void readState(const std::string& file, const std::string& where);
    std::vector<std::string> fields_, weightFields_;
    int nBins_ = 0;
    label patch_ = -1;
    // Per field, per component: the bin sums and the range; per field the
    // number of samples.
    std::vector<std::vector<std::vector<scalar>>> sums_;
    std::vector<std::vector<std::pair<scalar, scalar>>> ranges_;
    std::vector<long long> nSamples_;
    std::string cloudName_, patchName_;
};

// dsmcFields: at write times, UMean, translationalT, internalT, overallT
// and p from the fieldAverage means of a dsmcFoam run (rhoNMean, rhoMMean,
// momentumMean, linearKEMean, internalEMean, iDofMean, fDMean); p on walls
// is the normal component of fDMean. Nothing is written while rhoNMean has
// a value <= VSMALL anywhere (cells or boundary faces).
class DsmcFields : public FunctionObject {
public:
    DsmcFields(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "dsmcFields"; }
    void execute() override {}
    void write() override;
};

// coded: codeData, codeRead, codeExecute, codeWrite and codeEnd compiled
// against VelaCFD's subset of the OpenFOAM interface (docs/coded.md).
class CodedFunctionObject : public FunctionObject {
public:
    CodedFunctionObject(Host& host, std::string name, const io::Dictionary& dict);
    ~CodedFunctionObject() override;
    std::string type() const override { return "coded"; }
    void execute() override;
    bool foundationExecuteAtStart() const override { return true; }
    void write() override;
    void end() override;

private:
    struct Buffers;
    void call(int kind);
    void updateGeometry();
    int lookup(const char* name, int* nc, const double** cells, const double** boundary, const double** dims);
    int write(const char* name, int nc, const double* cells, const double* boundary, const double* dims, int mode);
    static int lookupField(void* host, const char* name, int* nc, const double** cells, const double** boundary,
                           const double** dims);
    static int writeFieldCb(void* host, const char* name, int nc, const double* cells, const double* boundary,
                            const double* dims, int runField);
    static int storeFieldCb(void* host, const char* name, int nc, const double* cells, double* boundary);
    int store(const char* name, int nc, const double* cells, double* boundary);
    static void setDeltaTCb(void* host, double dt);
    static void writeAndEndCb(void* host);
    static double userTimeCb(void* host, double t, int toUser);
    static const char* dictEntryCb(void* host, const char* key);
    static int registerFieldCb(void* host, const char* name, int nc, const double* cells, const double* dims,
                               const char* patchType);
    int registerField(const char* name, int nc, const double* cells, const double* dims, const char* patchType);
    static int gradFieldCb(void* host, const char* name, int* nc, const double** cells, const double** boundary);
    static int surfaceFieldCb(void* host, const char* name, int op, const double** faces, const double** dims);
    int surfaceField(const char* name, int op, const double** faces, const double** dims);
    int gradient(const char* name, int* nc, const double** cells, const double** boundary);
    template <class F>
    int gradient(const F& field, int* nc, const double** cells, const double** boundary);
    static int gradValuesCb(void* host, const char* name, int nc, const double* cells, const double* boundary,
                            const double** gradCells, const double** gradBoundary);
    static int writeIOFieldCb(void* host, const char* instance, const char* name, int nc, long n, const double* values);
    int gradValues(const char* name, int nc, const double* cells, const double* boundary, const double** gradCells,
                   const double** gradBoundary);
    void releaseMesh() override;

    fv::coded::EntryFunction entry_ = nullptr;
    void* instance_ = nullptr;
    std::string libName_;
    Buffers* buffers_ = nullptr;
    bool geometryValid_ = false;
    std::vector<Vec3> points_;
    std::vector<double> C_, V_, Cf_, Sf_;
    std::vector<std::string> patchNames_, patchTypes_;
    std::vector<long> patchStart_, patchSize_, patchFaceStart_;
    std::vector<std::string> zoneNames_;
    std::vector<long> zoneStart_, zoneCells_;
    // OpenFOAM-numbered face data: magSf, faceZones; the case path; g.
    std::vector<double> magSfAll_;
    std::vector<std::string> faceZoneNames_;
    std::vector<long> faceZoneStart_, faceZoneFaces_;
    std::vector<char> faceZoneFlip_;
    std::string caseDirAbs_;
    std::vector<double> g_;
    // Fields the code stored (OpenFOAM's store()), published for the
    // function objects after this one.
    std::map<std::string, std::unique_ptr<fv::volScalarField>> storedScalars_;
    std::map<std::string, std::unique_ptr<fv::volVectorField>> storedVectors_;
};

// DMD (v2412 STDMD; dmd.cpp).
std::unique_ptr<FunctionObject> newDmd(Host& host, std::string name, const io::Dictionary& dict);
// propellerInfo (v2412; propeller_info.cpp).

}  // namespace vela::functionObjects
