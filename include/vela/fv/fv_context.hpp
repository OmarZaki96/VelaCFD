// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/core/tensor.hpp"
#include "vela/core/vector.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/mesh/fv_mesh.hpp"

namespace vela::io {
class Dictionary;
struct Zone;
struct FieldData;
}  // namespace vela::io

namespace vela::parallel {
class ProcessorHalo;
class AmiHalo;
}  // namespace vela::parallel

namespace vela::fv {

// Kernel view of the extra finite-volume data built on top of FvMeshView.
struct FvView {
    FvMeshView m;
    label nBoundaryFaces{0};
    // 1 for boundary faces that take part in the discretisation, 0 for
    // faces of "empty" patches (2D/1D cases), which OpenFOAM drops.
    const scalar* boundaryActive{nullptr};  // [nBoundaryFaces]
    // Faces before the trailing run of empty-patch faces (all of them when
    // the last patch is not empty). Face loops whose results are only read
    // on non-empty faces stop here; in a 2D case with the empty patch last
    // (the usual blockMesh layout) that is most of the boundary.
    label nActiveFaces{0};
    label nActiveBoundaryFaces{0};
    // Non-orthogonal correction vectors k = n - d * nonOrthDeltaCoeff
    // (zero on boundary faces, as OpenFOAM for non-coupled patches).
    const Vec3* corrVecs{nullptr};  // [nFaces]
    // Least-squares: inverse of sum(w d d^T) per cell, symmetric, stored
    // xx xy xz yy yz zz. Null until requested via FvContext::leastSquares().
    const scalar* lsInvDd{nullptr};  // [6*nCells]

    VELA_HD bool isBoundary(label f) const { return f >= m.nInternalFaces; }
    VELA_HD scalar active(label f) const {
        return f < m.nInternalFaces ? scalar(1) : boundaryActive[f - m.nInternalFaces];
    }
    // Owner-to-neighbour (or owner-to-face-centre) vector.
    VELA_HD Vec3 delta(label f) const {
        return f < m.nInternalFaces ? m.C[m.neighbour[f]] - m.C[m.owner[f]] : m.Cf[f] - m.C[m.owner[f]];
    }
};

// Least-squares weight of face f for cell c (OpenFOAM v1912
// leastSquaresVectors, without the 1/|d|^2): |Sf| times 1 - w_f for the
// owner and w_f for the neighbour of an internal or coupled face, |Sf| on a
// boundary face.
// Least-squares delta of face f seen from cell c: C_other - C_c across an
// internal or coupled face, OpenFOAM's fvPatch::delta() (the patch-normal
// part of Cf - C) on a boundary face.
VELA_HD inline Vec3 lsDelta(const FvView& v, label c, label f) {
    if (f < v.m.nInternalFaces) return v.m.C[v.m.otherCell(c, f)] - v.m.C[c];
    const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
    return n * dot(n, v.m.Cf[f] - v.m.C[c]);
}
VELA_HD inline scalar lsFaceWeight(const FvView& v, label c, label f) {
    if (f >= v.m.nInternalFaces) return v.m.magSf[f];
    return v.m.magSf[f] * (v.m.owner[f] == c ? scalar(1) - v.m.weights[f] : v.m.weights[f]);
}

template <class T>
class VolField;
template <class T>
class SurfaceField;
class FvSchemes;

// Fields and time that boundary conditions look up by name (the part of
// OpenFOAM's objectRegistry that patch fields use: totalPressure reads U and
// phi, turbulent inlet conditions read U or k, Function1 conditions read the
// time). Solvers and models register the fields they own; registered fields
// must outlive their registration (remove() before destroying them).
class Overset;

// An object that boundary conditions create on first use and share by name
// (OpenFOAM's objects stored on the mesh registry, such as a patch's wave
// model). Solvers write them with their fields.
class RegistryObject {
public:
    virtual ~RegistryObject() = default;
    // Writes the object's state for time directory timeDir (full path) of
    // time timeName, if it has any.
    virtual void write(const std::string& /*timeDir*/, const std::string& /*timeName*/, int /*precision*/) const {}
    // Fields the object adds to the solver's written fields (OpenFOAM's
    // auto-written fields that conditions create), if any.
    virtual void appendFieldData(std::vector<io::FieldData>& /*out*/) const {}
};

// The turbulence model's terms that OpenFOAM v2412's atmospheric fvOptions
// read (the model's <type>:GbyNu, :gamma and :beta objects and its
// coefficients). The options store it in the registry under
// turbulenceSourceTerms::registryName; the RAS models that publish these
// terms fill it before their epsilon/omega equation (model stays empty for
// the others).
struct TurbulenceSourceTerms : RegistryObject {
    static constexpr const char* registryName = "turbulenceSourceTerms";
    std::string model;              // kEpsilon or kOmegaSST once filled
    bool epsilon = true;            // the model solves epsilon (else omega)
    scalar Cmu = 0;                 // Cmu (kEpsilon) or betaStar (kOmegaSST)
    scalar C1 = 0, C2 = 0, C3 = 0;  // kEpsilon only
    Array<scalar> GbyNu;            // [nCells] gradU && dev(twoSymm(gradU)) as the epsilon/omega source uses it
    Array<scalar> gamma, beta;      // [nCells] kOmegaSST blended gamma and beta
};

class FieldRegistry {
public:
    // fvSolution's cache dictionary (OpenFOAM solution::cache): names of
    // results kept between uses; fvc::grad honours grad(<field>) entries.
    void setCachedNames(std::set<std::string> names) {
        cachedNames_ = std::move(names);
        gradCache_.clear();
    }
    bool cached(const std::string& name) const { return cachedNames_.count(name) != 0; }
    struct CachedGrad {
        const void* field = nullptr;
        long long eventNo = 0;
        int kind = 0;
        bool cellLimited = false;
        double limitCoeff = 1;
        std::uint64_t geometry = 0;  // FvMesh::geometryVersion()
        std::shared_ptr<const void> grad;
    };
    std::map<std::string, CachedGrad>& gradCache() { return gradCache_; }
    // OpenFOAM's rule exactly: a cached gradient outlives mesh motion until
    // its field changes (adjointOptimisationFoam, whose design update moves
    // the mesh between iterations). Otherwise a moving mesh recomputes.
    void setGradCacheAcrossMotion(bool b) { gradCacheAcrossMotion_ = b; }
    bool gradCacheAcrossMotion() const { return gradCacheAcrossMotion_; }

    void setTime(double t) { time_ = t; }
    double time() const { return time_; }
    // Time step data for conditions that expose it (codedFixedValue).
    void setTimeStep(double deltaT, double deltaT0, long long index, std::string name) {
        deltaT_ = deltaT;
        deltaT0_ = deltaT0;
        timeIndex_ = index;
        timeName_ = std::move(name);
        timeStepSet_ = true;
    }
    // Whether the solver passes its time step (setTimeStep) at all.
    bool hasTimeStep() const { return timeStepSet_; }
    double deltaT() const { return deltaT_; }
    double deltaT0() const { return deltaT0_; }
    long long timeIndex() const { return timeIndex_; }
    const std::string& timeName() const { return timeName_; }

    // Cmu of the momentum transport model's coefficient dictionary (0.09
    // when it has none), which OpenFOAM's turbulentMixingLength* inlet
    // conditions look up from the model.
    void setTurbulenceCmu(double c) { turbulenceCmu_ = c; }
    double turbulenceCmu() const { return turbulenceCmu_; }
    // The momentum transport model's laminar viscosity (OpenFOAM's
    // turbulenceModel::nu(patchi), read by porousBafflePressure): a field,
    // or the constant when the model has none. Set by the model.
    void setTurbulenceNu(const VolField<scalar>* field, double constant) {
        turbulenceNuField_ = field;
        turbulenceNu_ = constant;
        hasTurbulenceNu_ = true;
    }
    void clearTurbulenceNu() {
        hasTurbulenceNu_ = false;
        turbulenceNuField_ = nullptr;
    }
    bool hasTurbulenceNu() const { return hasTurbulenceNu_; }

    // A property of the fluid thermo on a patch's faces at the current
    // boundary p and T: "Cp" (OpenFOAM's basicThermo::Cp(p, T, patchi)) or
    // "gamma" (outletMachNumberPressure). Set by the thermo; host values. `owner` identifies the
    // setter, which alone may clear it.
    using PatchCpFn = std::function<std::vector<double>(label patchi, const std::string& property)>;
    void setThermoPatchCp(const void* owner, PatchCpFn f) {
        if (thermoCpOwner_ && thermoCpOwner_ != owner) return;
        thermoCpOwner_ = owner;
        thermoCp_ = std::move(f);
    }
    void clearThermoPatchCp(const void* owner) {
        if (thermoCpOwner_ != owner) return;
        thermoCpOwner_ = nullptr;
        thermoCp_ = nullptr;
    }
    const PatchCpFn& thermoPatchCp() const { return thermoCp_; }

    // Boundary values of a field at the old time level (OpenFOAM's
    // field.oldTime().boundaryField(), created from the current values at
    // the first request, as OpenFOAM does): a Vec3* for vector fields, a
    // scalar* for scalar ones, or null when the solver keeps no old level of
    // that field. Set by the solver that owns the old levels.
    using OldBoundaryFn = std::function<const void*(const std::string& name)>;
    void setOldTimeBoundary(OldBoundaryFn f) { oldBoundary_ = std::move(f); }
    const void* oldTimeBoundary(const std::string& name) const { return oldBoundary_ ? oldBoundary_(name) : nullptr; }
    const VolField<scalar>* turbulenceNuField() const { return turbulenceNuField_; }
    // Boundary values (all boundary faces, an Array<T> of the field's type)
    // of a field's old level read from a restart's <name>_0 file. Conditions
    // that keep their own old values (advective) start from them.
    void setRestartOldBoundary(const std::string& name, std::shared_ptr<const void> b) {
        restartOldBoundary_[name] = std::move(b);
    }
    const void* restartOldBoundary(const std::string& name) const {
        auto it = restartOldBoundary_.find(name);
        return it == restartOldBoundary_.end() ? nullptr : it->second.get();
    }
    double turbulenceNu() const { return turbulenceNu_; }

    // Gravity of the p_rgh solvers (constant/g and the reference level
    // ghRef = g & (|g_i|/|g|) hRef), which prghPressure looks up.
    void setGravity(const Vec3& g, double ghRef) {
        g_ = g;
        ghRef_ = ghRef;
        hasGravity_ = true;
    }
    bool hasGravity() const { return hasGravity_; }
    const Vec3& gravity() const { return g_; }
    double ghRef() const { return ghRef_; }
    // The case's fvSchemes, for conditions that depend on a field's ddt
    // scheme (advective, waveTransmissive). Null until a solver sets it.
    void setSchemes(const FvSchemes* s) { schemes_ = s; }
    const FvSchemes* schemes() const { return schemes_; }
    // The case's fvSolution, for the v2412 relaxed snGrad scheme (its factor
    // is relaxationFactors/fields/snGrad(<field>)). Null until a solver sets
    // it; the relaxed scheme is refused without it.
    void setFvSolution(const io::Dictionary* d) { fvSolution_ = d; }
    const io::Dictionary* fvSolution() const { return fvSolution_; }
    // The relaxed snGrad scheme's previous unrelaxed correction per field
    // (OpenFOAM's registered surface field <field>_0), as Array<T>.
    std::map<std::string, std::shared_ptr<void>>& snGradRelaxOld() { return snGradRelaxOld_; }
    // Cell values of the turbulence model's LES deltas by OpenFOAM field
    // name ("delta", "hmax"), which the DEShybrid scheme looks up. Set by
    // the model; null for a name the model does not have.
    using LesDeltaFn = std::function<const Array<scalar>*(const std::string& name)>;
    void setLesDelta(LesDeltaFn f) { lesDelta_ = std::move(f); }
    const Array<scalar>* lesDelta(const std::string& name) const { return lesDelta_ ? lesDelta_(name) : nullptr; }
    // v1912 per-cell initial residual fields ("initialResidual:<field>",
    // solverInfo writeResidualFields): a registered field takes b - A x of
    // the field's GAMG or PBiCGStab solves while the solution control's
    // firstIteration flag is set. Only solvers that keep that flag as v1912
    // does (firstIterationTracked) offer them.
    void setFirstIterationTracked(bool b) { firstIterationTracked_ = b; }
    bool firstIterationTracked() const { return firstIterationTracked_; }
    void setFirstIteration(bool b) { firstIteration_ = b; }
    bool firstIteration() const { return firstIteration_; }
    void addResidualField(const std::string& name, std::size_t nCells) {
        residualFields_.emplace(name, std::vector<scalar>(nCells, scalar(0)));
    }
    std::vector<scalar>* residualField(const std::string& name) {
        const auto it = residualFields_.find(name);
        return it == residualFields_.end() ? nullptr : &it->second;
    }
    bool hasResidualFields() const { return !residualFields_.empty(); }
    // Flux fields that are mass fluxes (kg/s; OpenFOAM tells them by their
    // dimensions): conditions divide them by the boundary density.
    void setMassFlux(const std::string& phiName) { massFluxes_.insert(phiName); }
    bool massFlux(const std::string& phiName) const { return massFluxes_.count(phiName) != 0; }

    void add(const VolField<scalar>& f);
    // Registers f under another name (a phase density as thermo:rho.<phase>).
    void add(const std::string& name, const VolField<scalar>& f) { scalars_[name] = &f; }
    // A field computed when it is looked up (OpenFOAM 13's stored thermo
    // fields that VelaCFD derives, kappa.<phase>): scalarField(name) calls
    // f when no field of that name is registered.
    void addComputed(const std::string& name, std::function<const VolField<scalar>*()> f) {
        computedScalars_[name] = std::move(f);
    }
    void add(const VolField<Vec3>& f);
    void add(const SurfaceField<scalar>& f);
    void add(const std::string& name, const SurfaceField<scalar>& f) { surfaces_[name] = &f; }
    void add(const VolField<Tensor>& f);
    void add(const VolField<SymmTensor>& f);
    void remove(const std::string& name);
    // OpenFOAM 13 fvModel sources (<model><field>Su, cell values only):
    // writeObjects writes them as OpenFOAM 13 does, "tmp<name>" of class
    // vol<Type>Field::Internal, with these dimension exponents.
    void setModelSource(const std::string& name, const std::array<double, 7>& dims) { modelSources_[name] = dims; }
    const std::array<double, 7>* modelSource(const std::string& name) const {
        const auto it = modelSources_.find(name);
        return it == modelSources_.end() ? nullptr : &it->second;
    }

    // Null if no field of that name and type is registered.
    const VolField<scalar>* scalarField(const std::string& name) const;
    const VolField<Vec3>* vectorField(const std::string& name) const;
    const SurfaceField<scalar>* surfaceScalar(const std::string& name) const;
    const VolField<Tensor>* tensorField(const std::string& name) const;
    const VolField<SymmTensor>* symmTensorField(const std::string& name) const;
    // Every registered field, by registered name (aliases included).
    const std::map<std::string, const VolField<scalar>*>& scalarFields() const { return scalars_; }
    const std::map<std::string, const VolField<Vec3>*>& vectorFields() const { return vectors_; }
    const std::map<std::string, const VolField<Tensor>*>& tensorFields() const { return tensors_; }

    // The flux of a coupled region on the patch sampled by a mapped patch
    // (mappedFlowRate's nbrPhi): one value per face of `patchi`, host
    // values. Set by the solver that owns the coupled region.
    using MappedFluxFn = std::function<std::vector<double>(label patchi, const std::string& nbrPhi)>;
    // A field of another region on the faces it couples to this region's
    // patch `patchi` (a surface film: the film's Tsf/Usf sampled by a
    // primary `mapped` condition, nearestPatchFace): device values, one per
    // face of the patch (scalar or Vec3 by the field), or null when the
    // owner of that region does not provide them. Set by the solver that
    // owns the region.
    using RegionPatchValuesFn =
        std::function<const void*(label patchi, const std::string& region, const std::string& field)>;
    void setRegionPatchValues(RegionPatchValuesFn f) { regionPatchValues_ = std::move(f); }
    const void* regionPatchValues(label patchi, const std::string& region, const std::string& field) const {
        return regionPatchValues_ ? regionPatchValues_(patchi, region, field) : nullptr;
    }
    void setMappedFlux(MappedFluxFn f) { mappedFlux_ = std::move(f); }
    const MappedFluxFn& mappedFlux() const { return mappedFlux_; }
    // The surface film over a pyrolysis region on a gas patch
    // (filmPyrolysisVelocityCoupled): `what` "alpha" (one value per face of
    // `patchi`) or "Us" (three per face), host values. Set by fireFoam.
    using FilmPatchFn = std::function<std::vector<double>(label patchi, const std::string& what)>;
    void setFilmPatchData(FilmPatchFn f) { filmPatchData_ = std::move(f); }
    const FilmPatchFn& filmPatchData() const { return filmPatchData_; }

    // The thermophysicalProperties dictionary of the solver's thermo, for
    // conditions that read it (smoluchowskiJumpT's Pr). Null without one.
    void setThermoDict(const io::Dictionary* d) { thermoDict_ = d; }
    const io::Dictionary* thermoDict() const { return thermoDict_; }
    // Cp of the solver's thermo at the boundary faces' p and T (all
    // boundary faces), for conditions that need it
    // (outletMappedUniformInletHeatAddition). Unset without a thermo.
    void setBoundaryCp(std::function<Array<scalar>()> f) { boundaryCp_ = std::move(f); }
    const std::function<Array<scalar>()>& boundaryCp() const { return boundaryCp_; }
    // Effective conductivity Cp (alpha + alphat) of the solver's thermo and
    // turbulence on all boundary faces (wallHeatTransfer). Unset without.
    void setBoundaryKappaEff(std::function<Array<scalar>()> f) { boundaryKappaEff_ = std::move(f); }
    const std::function<Array<scalar>()>& boundaryKappaEff() const { return boundaryKappaEff_; }
    // The wall heat flux of one phase of a multiphase solver (OpenFOAM 13's
    // multiphaseEuler wallHeatFlux with "phase"): q = coef snGrad(field) on
    // the boundary faces, the phase's thermophysical transport. Fills coef
    // (all boundary faces) and field; false for an unknown phase, throws for
    // a phase whose transport it does not cover. Unset without phases.
    using PhaseWallHeatFluxFn =
        std::function<bool(const std::string& phase, Array<scalar>& coef, const VolField<scalar>*& field)>;
    void setPhaseWallHeatFlux(PhaseWallHeatFluxFn f) { phaseWallHeatFlux_ = std::move(f); }
    const PhaseWallHeatFluxFn& phaseWallHeatFlux() const { return phaseWallHeatFlux_; }
    // Effective dynamic viscosity mu + rho*nut of the solver's thermo and
    // turbulence on all boundary faces (OpenFOAM's turbulence->muEff(patchi),
    // read by semiPermeableBaffleMassFraction). Unset without a thermo.
    void setBoundaryMuEff(std::function<Array<scalar>()> f) { boundaryMuEff_ = std::move(f); }
    const std::function<Array<scalar>()>& boundaryMuEff() const { return boundaryMuEff_; }
    // The mass fractions of the solver's multi-component mixture, in specie
    // order (OpenFOAM's composition().Y(), read by
    // semiPermeableBaffleVelocity). Unset without one.
    using SpeciesFieldsFn = std::function<std::vector<const VolField<scalar>*>()>;
    void setSpeciesFields(SpeciesFieldsFn f) { speciesFields_ = std::move(f); }
    const SpeciesFieldsFn& speciesFields() const { return speciesFields_; }
    // Specie properties of that mixture (OpenFOAM v2412 speciesSorption and
    // enthalpySorption): a specie's index (-1 if none) and molecular weight,
    // the mixture molecular weight thermo.W() at n cells, and a specie's
    // sensible enthalpy Hs(p, T) at n points (device arrays). Unset without
    // a multi-component mixture.
    struct SpecieThermo {
        std::function<label(const std::string&)> index;
        std::function<scalar(label)> W;
        std::function<void(label n, const label* cells, scalar* W)> cellW;
        std::function<void(label k, label n, const scalar* p, const scalar* T, scalar* Hs)> Hs;
    };
    void setSpecieThermo(SpecieThermo s) { specieThermo_ = std::move(s); }
    const SpecieThermo& specieThermo() const { return specieThermo_; }
    // Named boundary arrays (all boundary faces) of the solver's
    // thermophysical transport, for OpenFOAM 13's specieTransfer conditions:
    // "DEff" (specie diffusivity), "alphaEff", "kappaEff", and "hei"/"hsi"
    // (arg = specie index: the specie's energy and sensible enthalpy at the
    // boundary p and T). Null if the solver does not provide the name.
    using BoundaryArrayFn = std::function<Array<scalar>(label arg)>;
    void setBoundaryArray(const std::string& name, BoundaryArrayFn f) { boundaryArrays_[name] = std::move(f); }
    const BoundaryArrayFn* boundaryArray(const std::string& name) const {
        const auto it = boundaryArrays_.find(name);
        return it == boundaryArrays_.end() ? nullptr : &it->second;
    }

    // Shared objects by name (null if absent).
    std::shared_ptr<RegistryObject> object(const std::string& name) const {
        auto it = objects_.find(name);
        return it == objects_.end() ? nullptr : it->second;
    }
    void storeObject(const std::string& name, std::shared_ptr<RegistryObject> o) { objects_[name] = std::move(o); }
    void appendObjectFieldData(std::vector<io::FieldData>& out) const {
        for (const auto& [name, o] : objects_) o->appendFieldData(out);
    }
    void writeObjects(const std::string& timeDir, const std::string& timeName, int precision) const {
        for (const auto& [name, o] : objects_) o->write(timeDir, timeName, precision);
    }
    // The polyMesh at the current points (patch point coordinates and face
    // vertices, for conditions that need the patch's points) and the case's
    // data directory and start time name (restart state under
    // <start>/uniform). Set by the solvers that support such conditions.
    void setPolyMesh(const PolyMesh* m) { polyMesh_ = m; }
    const PolyMesh* polyMesh() const { return polyMesh_; }
    void setStartTime(std::string dataDir, std::string startTimeName) {
        dataDir_ = std::move(dataDir);
        startTimeName_ = std::move(startTimeName);
    }
    const std::string& dataDir() const { return dataDir_; }
    const std::string& startTimeName() const { return startTimeName_; }

private:
    std::set<std::string> cachedNames_;
    bool gradCacheAcrossMotion_ = false;
    std::map<std::string, CachedGrad> gradCache_;
    RegionPatchValuesFn regionPatchValues_;
    MappedFluxFn mappedFlux_;
    FilmPatchFn filmPatchData_;
    std::map<std::string, std::shared_ptr<RegistryObject>> objects_;
    const PolyMesh* polyMesh_ = nullptr;
    std::string dataDir_, startTimeName_;
    const io::Dictionary* thermoDict_ = nullptr;
    std::function<Array<scalar>()> boundaryCp_, boundaryKappaEff_, boundaryMuEff_;
    PhaseWallHeatFluxFn phaseWallHeatFlux_;
    SpeciesFieldsFn speciesFields_;
    SpecieThermo specieThermo_;
    std::map<std::string, BoundaryArrayFn> boundaryArrays_;
    double time_ = 0, deltaT_ = 1, deltaT0_ = 1;
    bool timeStepSet_ = false;
    double turbulenceCmu_ = 0.09;
    const VolField<scalar>* turbulenceNuField_ = nullptr;
    double turbulenceNu_ = 0;
    bool hasTurbulenceNu_ = false;
    const void* thermoCpOwner_ = nullptr;
    PatchCpFn thermoCp_;
    OldBoundaryFn oldBoundary_;
    std::map<std::string, std::shared_ptr<const void>> restartOldBoundary_;
    Vec3 g_{};
    double ghRef_ = 0;
    bool hasGravity_ = false;
    const FvSchemes* schemes_ = nullptr;
    const io::Dictionary* fvSolution_ = nullptr;
    std::map<std::string, std::shared_ptr<void>> snGradRelaxOld_;
    LesDeltaFn lesDelta_;
    bool firstIterationTracked_ = false;
    bool firstIteration_ = true;
    std::map<std::string, std::vector<scalar>> residualFields_;
    std::set<std::string> massFluxes_;
    long long timeIndex_ = 0;
    std::string timeName_ = "0";
    std::map<std::string, const VolField<scalar>*> scalars_;
    std::map<std::string, std::function<const VolField<scalar>*()>> computedScalars_;
    std::map<std::string, const VolField<Vec3>*> vectors_;
    std::map<std::string, std::array<double, 7>> modelSources_;
    std::map<std::string, const SurfaceField<scalar>*> surfaces_;
    std::map<std::string, const VolField<Tensor>*> tensors_;
    std::map<std::string, const VolField<SymmTensor>*> symmTensors_;
};

// Everything fv operators need beyond the raw mesh: LDU matrix addressing,
// empty-patch mask, correction vectors, cached least-squares data. Create
// one per mesh and keep it alive (fields and matrices point to it).
class FvContext {
public:
    explicit FvContext(const FvMesh& mesh);
    FvContext(const FvContext&) = delete;
    FvContext& operator=(const FvContext&) = delete;

    const FvMesh& mesh() const { return mesh_; }
    const linalg::LduAddressing& ldu() const { return *ldu_; }
    const std::vector<Patch>& patches() const { return mesh_.patches(); }
    label nCells() const { return mesh_.nCells(); }
    // Ghost cells of coupled patches (vela/mesh/coupling.hpp). Cell fields
    // (VolField internal arrays) hold nCells + nGhosts values.
    label nGhosts() const { return mesh_.nGhosts(); }
    label nCellsWithGhosts() const { return mesh_.nCells() + mesh_.nGhosts(); }
    // Sets the ghost values of a cell array of nCellsWithGhosts() entries
    // from the owned values: ghost = R (sum_k w_k x[donor_k]). Ghosts
    // without donors (processor patches) are left to the halo exchange.
    // T: scalar, Vec3 or Tensor.
    template <class T>
    void fillGhosts(T* x) const;
    // Adaptive refinement in a decomposed run: values that a cell array
    // keeps in the ghost slots [first, first + values.size()) instead of
    // the exchanged ones, as OpenFOAM's processor patches keep their mapped
    // values after a topology change until the field is next evaluated.
    // `x` identifies the array (its data pointer); unpinGhosts() ends it.
    template <class T>
    void pinGhosts(const T* x, label first, const std::vector<T>& values) const;
    void unpinGhosts(const void* x) const;
    bool ghostsPinned(const void* x) const { return ghostPins_.count(x) != 0; }
    // Decomposed runs: the halo that fills the processor ghosts (slot 0 is
    // ghost ghostOffset), used by fillGhosts and by the matrices' row
    // products (LduAddressing halo).
    void setProcessorHalo(std::shared_ptr<const parallel::ProcessorHalo> halo, label ghostOffset);
    // The processor halo (null outside decomposed runs) and its first ghost
    // slot after nCells.
    const parallel::ProcessorHalo* processorHalo() const { return halo_.get(); }
    label processorHaloOffset() const { return haloOffset_; }
    // Decomposed runs: the processor faces' ghost slots [first, first + n)
    // (first counted after nCells), and the exchange of one scalar per
    // processor face: recv[s] = the value the neighbouring process sent
    // for the same face (send and recv: n values, backend memory). As
    // OpenFOAM's coupledNeighbourField of a surface field. Collective.
    label processorGhostStart() const { return haloOffset_; }
    label nProcessorGhosts() const;
    void exchangeProcessorFaces(const scalar* send, scalar* recv) const;
    // Decomposed runs with cyclicAMI patches split between processes: the
    // halo of their ghosts (call after setProcessorHalo, if any).
    void setAmiHalo(std::shared_ptr<const parallel::AmiHalo> halo);
    // The ghost slots the processor halo fills: first slot (from
    // nCells()) and count (0 when not decomposed).
    label processorGhostOffset() const { return haloOffset_; }
    label nFaces() const { return mesh_.nFaces(); }
    label nInternalFaces() const { return mesh_.nInternalFaces(); }
    label nBoundaryFaces() const { return mesh_.nFaces() - mesh_.nInternalFaces(); }
    label patchIndex(const std::string& name) const;  // -1 if absent
    // True for coupled patches (cyclic, ...): their boundary faces are
    // inactive copies of coupled internal faces.
    bool coupledPatch(label patchi) const { return mesh_.coupledPatch(patchi); }

    FvView view() const;
    // Directions in which vector equations are solved: false for the
    // normal direction of empty patches (OpenFOAM solutionD).
    bool solveDirection(int d) const { return solveDir_[d]; }
    // Builds the least-squares matrices on first use.
    void leastSquares() const;
    // Registered fields and the current time, for boundary conditions.
    FieldRegistry& registry() const { return registry_; }
    // The mesh's faceZones (PolyMesh face labels), for conditions that
    // average over them (pressurePIDControlInletVelocity). Null until the
    // solver sets them.
    void setFaceZones(const std::vector<io::Zone>* z) { faceZones_ = z; }
    const std::vector<io::Zone>* faceZones() const { return faceZones_; }
    // Wedge transforms (faceT, cellT) by patch, computed once per mesh
    // (they need a global average over the patch faces); cleared when the
    // mesh moves.
    std::map<label, std::pair<Tensor, Tensor>>& wedgeTransformCache() const { return wedgeCache_; }
    // After FvMesh::movePoints: rebuilds the matrix addressing (the same
    // LduAddressing object, with the new AMI interface entries), the
    // correction vectors and the least-squares data. Decomposed runs keep
    // their halos; split AMI patches pass the halo of their new weights.
    void meshMoved(std::shared_ptr<const parallel::AmiHalo> amiHalo = nullptr);
    // The ghost slots stand for other faces from here on (moving
    // non-conformal couples stitched again): fields drop the ghost values
    // they hold by slot.
    void ghostsRenumbered() { ++ghostNumbering_; }
    long ghostNumbering() const { return ghostNumbering_; }
    // Counts the mesh moves, for objects that cache geometry (wedge
    // transforms).
    long meshMoves() const { return meshMoves_; }
    // Solvers that make their flux relative with the backward scheme's
    // mesh flux allow fvm::ddt backward on a moving mesh.
    void setBackwardOnMovingMesh(bool b) { backwardMoving_ = b; }
    bool backwardOnMovingMesh() const { return backwardMoving_; }
    // interpolationSchemes default skewCorrected linear: fvc::flux and
    // fvc::interpolateDefault add OpenFOAM's skewness correction.
    void setSkewCorrectedInterpolation(bool b) { skewInterp_ = b; }
    bool skewCorrectedInterpolation() const { return skewInterp_; }
    // Overset meshes (vela/fv/overset.hpp): set by the overset solvers.
    void setOverset(std::shared_ptr<Overset> o) { overset_ = std::move(o); }
    const Overset* overset() const { return overset_.get(); }

private:
    const std::vector<io::Zone>* faceZones_ = nullptr;
    long meshMoves_ = 0;
    bool backwardMoving_ = false;
    bool skewInterp_ = false;
    std::shared_ptr<Overset> overset_;
    void buildAddressing();
    const FvMesh& mesh_;
    std::unique_ptr<linalg::LduAddressing> ldu_;
    // Expires with this context: the face-area source set on ldu_ reads the
    // mesh only while the context lives.
    std::shared_ptr<const int> alive_ = std::make_shared<const int>(0);
    // Host copies of the internal owners and neighbours (buildAddressing),
    // for FvMesh::topologyVersion hostAddressingVersion_.
    std::vector<label> hostOwner_, hostNeighbour_;
    std::uint64_t hostAddressingVersion_ = ~std::uint64_t(0);
    // The internal faces' addressing without interface entries (moving
    // meshes with coupled patches add their new entries to it).
    std::unique_ptr<linalg::LduAddressing> faceAddressing_;
    std::uint64_t faceAddressingVersion_ = ~std::uint64_t(0);
    // Topology version of the face-only addressing in ldu_ (no couplings).
    std::uint64_t lduFacesVersion_ = ~std::uint64_t(0);
    std::shared_ptr<const parallel::ProcessorHalo> halo_;
    label haloOffset_ = 0;
    long ghostNumbering_ = 0;
    mutable std::shared_ptr<const parallel::ProcessorHalo> faceHalo_;
    std::shared_ptr<const parallel::AmiHalo> amiHalo_;
    void setLduHalo();
    Array<scalar> boundaryActive_;
    label nActiveBoundaryFaces_ = 0;
    Array<Vec3> corrVecs_;
    mutable Array<scalar> lsInvDd_;
    bool solveDir_[3] = {true, true, true};
    mutable FieldRegistry registry_;
    mutable std::map<label, std::pair<Tensor, Tensor>> wedgeCache_;
    std::uint64_t wedgeCacheTopology_ = 0;  // the mesh topology the wedge transforms belong to
    struct GhostPin {
        std::size_t offset = 0;  // bytes from the array start
        Array<unsigned char> values;
    };
    mutable std::map<const void*, GhostPin> ghostPins_;
};

}  // namespace vela::fv
