// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/core/tensor.hpp"
#include "vela/fv/fv_context.hpp"

namespace vela::io {
class Dictionary;
}

namespace vela::fv {

// Host description of one patch's boundary condition, as read from a
// field file's boundaryField entry. Each list is either empty, one value
// (uniform) or one value per patch face.
template <class T>
struct PatchFieldSpec {
    std::string type;                   // OpenFOAM type name
    std::string fieldName;              // name of the field (may be empty for fields built in code)
    std::vector<T> value;               // "value"
    std::vector<T> gradient;            // fixedGradient "gradient"
    std::vector<T> inletValue;          // inletOutlet / outletInlet
    std::vector<T> refValue;            // mixed
    std::vector<T> refGradient;         // mixed
    std::vector<scalar> valueFraction;  // mixed
    // The whole boundaryField entry, for conditions with further settings
    // (totalPressure p0, flowRateInletVelocity volumetricFlowRate, Function1
    // entries, ...). May be null for fields built in code.
    std::shared_ptr<const io::Dictionary> dict;
};

// Data passed to updateCoeffs() each time a field is used in an equation.
struct PatchUpdateArgs {
    // Face flux on boundary faces (indexed by boundary face), for
    // flux-dependent conditions such as inletOutlet. May be null, in which
    // case the condition looks up its flux field (default "phi") in the
    // context's FieldRegistry.
    const scalar* phiBoundary{nullptr};
    // Name of that flux (the convecting flux of fvm::div). A condition that
    // names another flux (its `phi` keyword) looks that one up instead, as
    // OpenFOAM does (sonicFoam's fvm::div(phid, p) with a waveTransmissive p
    // that reads phi). Null: phiBoundary is taken as the condition's flux.
    const char* phiName{nullptr};
    // Internal (cell) values of the field the patch belongs to, a T* for a
    // PatchField<T>. Set by VolField; may be null in direct calls.
    const void* internal{nullptr};
    // Current boundary-face values of that field (full boundary array).
    const void* boundary{nullptr};
};

// Boundary condition of one patch. Coefficients follow OpenFOAM's
// fvPatchField interface so fvm operators assemble identical matrices:
//   face value       = VIC * psi_P + VBC
//   face snGrad      = GIC * psi_P + GBC
// All outputs are full boundary-face arrays (index f - nInternalFaces);
// each patch writes only its own range. Device memory throughout.
template <class T>
class PatchField {
public:
    PatchField(const FvContext& ctx, label patchi);
    virtual ~PatchField() = default;

    virtual std::string type() const = 0;
    // True if the condition fixes the face value (needed for pressure
    // reference decisions, OpenFOAM's fixesValue()).
    virtual bool fixesValue() const { return false; }
    // Constraint/coupled-like patches that do not enter the equations.
    virtual bool isEmpty() const { return false; }
    // Coupled patches (cyclic, ...): the patch faces are coupled internal
    // faces of the FvMesh, and these boundary faces are inactive copies.
    virtual bool coupled() const { return false; }
    // OpenFOAM v2412 oversetFvPatchField fluxCorrection (massCorrection):
    // true, with the zone it applies to (-1: all zones).
    virtual bool oversetFluxCorrection(label& /*zone*/) const { return false; }
    // OpenFOAM v2412 oversetFvPatchField setHoleCellValue: the value the
    // hole (and special) cells take after each interpolation, or null.
    virtual const T* oversetHoleCellValue() const { return nullptr; }
    // False if the condition prescribes the face value, so a derived field
    // (e.g. HbyA in the pressure equation) must take this field's boundary
    // value instead of its own (OpenFOAM's fvPatchField::assignable()).
    virtual bool assignable() const { return true; }
    // Assigns values (a full boundary-face array) to this patch's faces of
    // boundary, as OpenFOAM's fvPatchField::operator= (a copy; conditions
    // that blend override it). Only for assignable conditions.
    virtual void assign(const T* values, T* boundary) const;

    // Recomputes coefficients that depend on the flux, other fields or the
    // time. Called through update(), at most once between evaluations, as
    // OpenFOAM's updateCoeffs()/updated() pair: when a matrix is assembled
    // for the field and, if that has not happened, before the field's
    // boundary values are next evaluated.
    virtual void updateCoeffs(const PatchUpdateArgs&) {}
    // An updateCoeffs() that lacks what it needs (no flux yet) may reset
    // updated_ so that a later call with the data tries again.
    void update(const PatchUpdateArgs& args) {
        if (updated_) return;
        updated_ = true;
        updateCoeffs(args);
    }
    bool updated() const { return updated_; }
    // Called by VolField before update() and evaluate() when the field's
    // boundary conditions are corrected (OpenFOAM's evaluate() steps that
    // come before the condition's own updateCoeffs()).
    virtual void initEvaluate(const PatchUpdateArgs&) {}
    // Called after evaluate(): the next use updates the coefficients again.
    void clearUpdated() { updated_ = false; }
    // True for conditions whose initial face values are the "value" entry
    // of the field file (as OpenFOAM, which evaluates them only once the
    // coefficients have been updated) rather than computed from defaults.
    virtual bool initialValueFromFile() const { return false; }
    // Called once the file's "value" has been copied into the boundary.
    virtual void valueLoadedFromFile() const {}
    // Called when the face values were mapped onto a changed mesh
    // (adaptive refinement) rather than evaluated.
    virtual void valueMapped() const {}
    // True while the face values are still the mapped ones (no evaluation
    // since the change).
    virtual bool valueStillMapped() const { return false; }
    // True if updateCoeffs() sets the face values themselves, as
    // OpenFOAM's fixedValue-derived conditions do (operator==): the field
    // then evaluates this patch right after the update, so explicit terms
    // assembled next already see the new values.
    virtual bool valueSetOnUpdate() const { return false; }
    // Extra entries a condition writes back with the field (its state, as
    // keyword and value text), e.g. syringePressure's ams.
    virtual std::vector<std::pair<std::string, std::string>> stateEntries() const { return {}; }
    // Entries of the field file a condition does not write back (defaults
    // OpenFOAM leaves out).
    virtual std::vector<std::string> droppedEntries() const { return {}; }
    // True for conditions whose updateCoeffs() ends by evaluating the patch
    // (OpenFOAM's pressureInletOutletVelocity): the evaluation clears the
    // updated flag, so the next correctBoundaryConditions() updates again
    // with the current flux.
    virtual bool evaluatesOnUpdate() const { return false; }
    // True for conditions whose initial value needs updateCoeffs() with the
    // internal field (OpenFOAM evaluates them in the constructor).
    virtual bool updateOnConstruction() const { return false; }
    // The patch whose values updateCoeffs() reads, or -1. At construction it
    // is updated first, and starts from that rather than its "value" entry.
    virtual label readsPatch() const { return -1; }
    // Evaluated at construction with the density field, which OpenFOAM has
    // before U and VelaCFD's solvers create after it: they evaluate the
    // condition again once the density exists.
    virtual bool startsFromDensity() const { return false; }
    // Compute face values from the internal field.
    virtual void evaluate(const T* internal, T* boundary) const = 0;
    // True if evaluate() is exactly MixedPatchField's and updateCoeffs()
    // reads no boundary values of this field: VolField then evaluates runs
    // of such patches in one kernel (evaluateMixedBatch).
    virtual bool batchableEvaluate() const { return false; }

    // Face-normal gradient. The default is (face value - cell value) *
    // deltaCoeffs, which fvc operators use directly; conditions for which
    // that is not the snGrad (wedge) return false and provide snGrad().
    virtual bool snGradFromValue() const { return true; }
    // True if the snGrad is zero whatever the face values (zeroGradient):
    // the boundary gradient is then the cell gradient minus its normal part.
    virtual bool snGradZero() const { return false; }
    // Writes the snGrad of this patch's faces into out[boundary face].
    virtual void snGrad(const T* /*internal*/, T* /*out*/) const {}

    virtual void valueInternalCoeffs(T* out) const = 0;
    virtual void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const = 0;
    virtual void gradientInternalCoeffs(T* out) const = 0;
    virtual void gradientBoundaryCoeffs(const T* internal, const T* boundary, T* out) const = 0;

    label patchIndex() const { return patchi_; }
    label start() const { return start_; }  // global face index
    label size() const { return size_; }
    label boundaryStart() const { return bstart_; }  // index into boundary arrays
    const FvContext& context() const { return ctx_; }

    // Boundary-face flux for this patch's faces: args.phiBoundary or the
    // registered surface field `phiName`, offset to the patch start. Throws
    // if neither is available.
    const scalar* patchFlux(const PatchUpdateArgs& args, const std::string& phiName) const;
    // Boundary values of a registered field on this patch's faces.
    const scalar* patchValues(const std::string& scalarName) const;
    const Vec3* patchVectorValues(const std::string& vectorName) const;

protected:
    const FvContext& ctx_;
    label patchi_, start_, size_, bstart_;
    bool updated_ = false;
};

// Parameters of one MixedPatchField evaluation (null arrays take the
// uniform values).
template <class T>
struct MixedEval {
    label start = 0, bstart = 0, size = 0;
    label unused = 0;  // no padding bytes (see Word)
    const T* rv = nullptr;
    const T* rg = nullptr;
    const scalar* vf = nullptr;
    T rv0{}, rg0{};
    scalar vf0 = 0;
};
constexpr int maxMixedBatch = 8;
enum class MixedOp {
    evaluate,
    valueInternalCoeffs,
    valueBoundaryCoeffs,
    gradientInternalCoeffs,
    gradientBoundaryCoeffs
};
// Applies op to n <= maxMixedBatch mixed patches with one kernel, with the
// arithmetic of the MixedPatchField member of the same name (out is the
// boundary-face array).
template <class T>
void mixedBatch(const FvContext& ctx, const MixedEval<T>* patches, int n, MixedOp op, const T* internal, T* out);

// Mixed Robin-type condition with per-face refValue, refGrad and
// valueFraction (OpenFOAM mixedFvPatchField). fixedValue, zeroGradient,
// fixedGradient, noSlip, inletOutlet and outletInlet are all expressed
// through it, so a single set of kernels serves them.
template <class T>
class MixedPatchField : public PatchField<T> {
public:
    enum class Kind { mixed, fixedValue, zeroGradient, fixedGradient, inletOutlet, outletInlet, calculated };

    MixedPatchField(const FvContext& ctx, label patchi, Kind kind, const PatchFieldSpec<T>& spec);
    // A mixed condition under another type name (the derived conditions).
    MixedPatchField(const FvContext& ctx, label patchi, Kind kind, const PatchFieldSpec<T>& spec, std::string typeName);

    std::string type() const override;
    // As OpenFOAM, mixed conditions (inletOutlet, ...) count as fixing the
    // value for the pressure-reference decision.
    // (v1912's externalWallHeatFluxTemperature does not: the thermo then
    // takes its wall temperature from the energy after each solve.)
    // ESI's externalWallHeatFluxTemperature does not fix its value (the
    // thermo then takes the wall temperature from the energy after each
    // solve); the Foundation's (externalTemperature and its alias) does.
    bool fixesValue() const override;
    // As OpenFOAM, a plain mixed condition is not assignable, inletOutlet is;
    // outletInlet is not either (no assignable() or operator= override in
    // any OpenFOAM version): HbyA keeps its value, assignment overwrites.
    bool assignable() const override {
        return kind_ != Kind::fixedValue && kind_ != Kind::mixed && kind_ != Kind::outletInlet;
    }
    bool valueSetOnUpdate() const override { return kind_ == Kind::fixedValue; }
    // inletOutlet keeps refValue where the value fraction is 1 (OpenFOAM
    // inletOutletFvPatchField::operator=); outletInlet takes the values.
    void assign(const T* values, T* boundary) const override;
    // inletOutlet and outletInlet (and freestream) start from the file's
    // "value" entry, as OpenFOAM's: the flux that selects the inflow faces
    // is not known until the first update.
    // OpenFOAM 13's multiphaseExternalTemperature (externalTemperature)
    // also starts from the file's value, with the file's coefficients.
    // fixedFluxPressure (and fixedFluxExtrapolatedPressure) read with both
    // "value" and "gradient" keep the file's value until their first
    // evaluation, as every OpenFOAM version's dictionary constructor
    // (restarts from written results: the value is not the gradient's).
    bool initialValueFromFile() const override {
        return kind_ == Kind::inletOutlet || kind_ == Kind::outletInlet || coeffSnGrad_ || fileValueAndGradient_;
    }
    void valueLoadedFromFile() const override { fromFile_ = initialValueFromFile(); }
    // v2412 inletOutlet and outletInlet without a "value" entry start from
    // the cell values (extrapolateInternal), v1912's from inletValue
    // (outletValue): the value fraction is 0 until the first update.
    void startFromCells();
    // OpenFOAM keeps mapped face values until the next evaluation, but the
    // snGrad of a gradient or mixed condition still comes from its
    // coefficients: a merged face's mapped zeroGradient value (mean of its
    // parts) is not the merged cell's value. Only the plain class.
    void valueMapped() const override {
        mapped_ = kind_ != Kind::fixedValue && kind_ != Kind::calculated && typeid(*this) == typeid(MixedPatchField<T>);
    }
    bool valueStillMapped() const override { return mapped_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void evaluate(const T* internal, T* boundary) const override;
    void valueInternalCoeffs(T* out) const override;
    void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    void gradientInternalCoeffs(T* out) const override;
    void gradientBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    // A fixed-gradient patch's snGrad is its gradient (OpenFOAM
    // fixedGradientFvPatchField::snGrad), even when its values were blended
    // by a field relaxation rather than evaluated. Only the plain class:
    // derived conditions choose for themselves (the alpha contact angles
    // keep refGrad and answer false).
    // inletOutlet and outletInlet keep the file's value until their first
    // evaluation; between their first update with a flux and that
    // evaluation their snGrad comes from the coefficients
    // (valueFraction*(refValue - cell)*deltaCoeffs + (1 - valueFraction)*
    // refGradient), as OpenFOAM's mixed snGrad (an outlet's stored value
    // at the first step is not its gradient).
    bool snGradFromValue() const override {
        // (multiphaseExternalTemperature: OpenFOAM's mixed snGrad, from the
        // coefficients the solver sets)
        if (coeffSnGrad_) return false;
        if (fluxSeen_ && (fromFile_ || coeffsSinceEval_)) return false;
        // Read from a file and not updated yet: OpenFOAM's dictionary
        // constructors set valueFraction 0 and refGradient 0, so the snGrad
        // is zero (seen by a gradient taken before the first update).
        if (fromFile_ && !fluxSeen_ && plainFlux()) return false;
        if (mapped_) return false;
        // zeroGradient (and overset): snGrad is zero even while the face
        // value is stale, e.g. on a zeroGradient patch of an overset zone
        // after the mesh update interpolated its cells again.
        if (kind_ == Kind::zeroGradient) return false;
        return kind_ != Kind::fixedGradient || typeid(*this) != typeid(MixedPatchField<T>);
    }
    bool snGradZero() const override { return kind_ == Kind::zeroGradient; }
    void snGrad(const T* internal, T* out) const override;
    // Only the plain class (derived conditions override evaluate or read
    // other data in updateCoeffs).
    bool batchableEvaluate() const override { return !freeCalculated_ && typeid(*this) == typeid(MixedPatchField<T>); }
    MixedEval<T> evalParams() const;
    // The batched evaluation (VolField::correctBoundaryConditions) ran.
    void markEvaluated() const { fromFile_ = coeffsSinceEval_ = mapped_ = false; }

    // Device arrays of the patch parameters (size = patch size).
    Array<T>& refValue() { return (materialise(), refValue_); }
    Array<T>& refGrad() { return (materialise(), refGrad_); }
    Array<scalar>& valueFraction() { return (materialise(), valueFraction_); }
    const Array<T>& refValue() const { return (materialise(), refValue_); }
    const Array<T>& refGrad() const { return (materialise(), refGrad_); }
    const Array<scalar>& valueFraction() const { return (materialise(), valueFraction_); }
    Kind kind() const { return kind_; }
    // A calculated patch with OpenFOAM's calculatedFvPatchField semantics:
    // fixesValue() false, and evaluation keeps whatever values the code
    // assigned (OpenFOAM 13 multiphaseEuler's reference phase fraction,
    // static pressure and mixture density).
    void setFreeCalculated() { freeCalculated_ = kind_ == Kind::calculated; }
    // OpenFOAM's mixedEnergy (every release) does not count as fixing the
    // value (fixesValue false): face-limited gradients skip the patch.
    void setNotFixing() { notFixing_ = true; }
    // Name of the flux field for flux-dependent kinds ("phi" keyword).
    const std::string& phiName() const { return phiName_; }

protected:
    // For derived conditions that set their coefficients in updateCoeffs
    // and start from the file's value (initialValueFromFile): from now on,
    // until the first evaluation, snGrad comes from the coefficients.
    void markCoeffsSet() { fluxSeen_ = true; }
    bool fluxSeen() const { return fluxSeen_; }
    // inletOutlet/outletInlet kinds (derived ones too: they call this
    // class's updateCoeffs, which marks the first flux update). Other kinds
    // keep a value-based snGrad: their derived conditions may never pass
    // through that update or this class's evaluate.
    bool plainFlux() const { return kind_ == Kind::inletOutlet || kind_ == Kind::outletInlet; }

private:
    Kind kind_;
    // inletOutlet/outletInlet holding the file's value (not yet evaluated).
    mutable bool fromFile_ = false;
    bool coeffSnGrad_ = false;
    // fixedFluxPressure/fixedFluxExtrapolatedPressure read with both "value"
    // and "gradient" (a written time): OpenFOAM (v1912, v2412, 13) keeps
    // the file's value until the next evaluation; after a relaxed pressure
    // solution it is not cell + gradient/deltaCoeffs.
    bool fileValueAndGradient_ = false;
    // updateCoeffs changed the valueFraction after the last evaluation: the
    // stored value is stale, and OpenFOAM's mixed snGrad (always from the
    // coefficients) differs from (value - cell)*deltaCoeffs, e.g. at a face
    // whose flux just turned to backflow (gradient of U in the stress term).
    mutable bool coeffsSinceEval_ = false;
    // Face values mapped onto a changed mesh, not evaluated since.
    mutable bool mapped_ = false;
    bool fluxSeen_ = false;  // updated with a flux at least once
    std::string typeName_;
    std::string phiName_ = "phi";
    // Uniform parameters (zeroGradient, uniform fixedValue/calculated, ...)
    // are only stored once someone asks for the arrays; until then the
    // kernels use rv0_, rg0_ and vf0_ directly. This keeps temporary fields
    // free of fill kernels.
    void setImplicit(const T& rv, const T& rg, scalar vf);
    void materialise() const;
    mutable bool implicit_ = false;
    T rv0_{}, rg0_{};
    scalar vf0_ = 0;
    mutable Array<T> refValue_, refGrad_;
    mutable Array<scalar> valueFraction_;
    bool freeCalculated_ = false;
    bool notFixing_ = false;
};

// empty: faces dropped from the discretisation (2D/1D directions).
template <class T>
class EmptyPatchField : public PatchField<T> {
public:
    using PatchField<T>::PatchField;
    std::string type() const override { return "empty"; }
    bool isEmpty() const override { return true; }
    void evaluate(const T* internal, T* boundary) const override;
    void valueInternalCoeffs(T* out) const override;
    void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    void gradientInternalCoeffs(T* out) const override;
    void gradientBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
};

// symmetryPlane / symmetry / slip: mirror transform (OpenFOAM
// basicSymmetry + transformFvPatchField). Scalars reduce to zeroGradient.
template <class T>
class SymmetryPatchField : public PatchField<T> {
public:
    SymmetryPatchField(const FvContext& ctx, label patchi, std::string typeName)
        : PatchField<T>(ctx, patchi), typeName_(std::move(typeName)) {}
    std::string type() const override { return typeName_; }
    bool assignable() const override { return typeName_ != "slip"; }
    void evaluate(const T* internal, T* boundary) const override;
    // OpenFOAM's basicSymmetry snGrad comes from the internal values only
    // (zero for scalars), so it also holds for fields whose stored
    // boundary values were not evaluated by this condition (components).
    bool snGradFromValue() const override { return false; }
    void snGrad(const T* internal, T* out) const override;
    void valueInternalCoeffs(T* out) const override;
    void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    void gradientInternalCoeffs(T* out) const override;
    void gradientBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    // OpenFOAM keeps the mapped face values (a merged face: the mean of its
    // parts) until the field is next evaluated.
    void valueMapped() const override { mapped_ = true; }
    bool valueStillMapped() const override { return mapped_; }

private:
    std::string typeName_;
    mutable bool mapped_ = false;
};

// Coupled patch (cyclic): the faces are internal faces of the FvMesh
// between the patch cells and their ghost cells, so the operators handle
// them; this condition gives no boundary coefficients and keeps the
// (inactive) boundary faces at the interpolated face value
// w psi_P + (1-w) psi_ghost, for output and for code reading patch values.
template <class T>
class CoupledPatchField : public PatchField<T> {
public:
    CoupledPatchField(const FvContext& ctx, label patchi, std::string typeName);
    std::string type() const override { return typeName_; }
    bool coupled() const override { return true; }
    void evaluate(const T* internal, T* boundary) const override;
    void valueInternalCoeffs(T* out) const override;
    void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    void gradientInternalCoeffs(T* out) const override;
    void gradientBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    // First coupled (internal) face of the patch.
    label coupledStart() const { return cstart_; }
    // OpenFOAM v2412 cyclicAMI `useImplicit`: the pair's faces become
    // matrix faces of the assembled equation (FvMatrix::solve).
    bool useImplicit() const { return useImplicit_; }
    void setUseImplicit(bool on) { useImplicit_ = on; }

private:
    std::string typeName_;
    label cstart_ = 0;
    bool useImplicit_ = false;
};

// Creates the condition named by spec.type (OpenFOAM type names).
// An empty spec.type picks the mesh patch's constraint type (empty,
// symmetryPlane, symmetry) or zeroGradient.
template <class T>
std::unique_ptr<PatchField<T>> makePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);

// Supported type names, for diagnostics.
std::vector<std::string> supportedPatchFieldTypes();

// Constraint patch types (mesh patch types whose fields always take the
// constraint condition of the same name).
bool isConstraintPatchType(const std::string& patchType);

// The coupled-temperature condition between the regions of a multi-region
// case (compressible::turbulentTemperatureCoupledBaffleMixed) is a mixed
// condition whose coefficients the multi-region solver sets; other solvers
// refuse it. The multi-region solver turns this on before reading fields.
// solverWalls: the solver also sets the coefficients of the external wall
// conditions (externalWallHeatFluxTemperature, externalTemperature,
// lumpedMassWallTemperature); false for the fire solver, whose gas is a
// single region with a pyrolysis region beside it.
void setRegionCouplingActive(bool active, bool solverWalls = true);
// OpenFOAM 13's externalTemperature on a single-region fluid case: the
// buoyant solver turns this on while it reads its fields and then sets the
// coefficients itself (FoundationExternalTemperatures).
void setSingleRegionExternalTemperatureActive(bool active);
// OpenFOAM 13 multiphaseEuler cases: multiphaseExternalTemperature and
// alphatBoilingWallFunction patches.
void setMultiphaseExternalTemperatureActive(bool active);
// The wall boiling fvModel's alphat condition: OpenFOAM 13's
// alphatBoilingWallFunction, renamed alphatPhaseChangeWallFunction in
// OpenFOAM 14 (unchanged for one wall phase-change model).
inline bool isWallBoilingAlphatType(const std::string& t) {
    return t == "alphatBoilingWallFunction" || t == "alphatPhaseChangeWallFunction";
}
inline const char* coupledTemperatureType() { return "compressible::turbulentTemperatureCoupledBaffleMixed"; }
// The same with radiative fluxes (qr, qrNbr) in the energy balance.
inline const char* radCoupledTemperatureType() { return "compressible::turbulentTemperatureRadCoupledMixed"; }
// The same with condensation and evaporation on the fluid side's wall.
inline const char* humidityCoupledTemperatureType() { return "humidityTemperatureCoupledMixed"; }
// externalWallHeatFluxTemperature (multi-region cases set its coefficients).
inline const char* externalWallTemperatureType() { return "externalWallHeatFluxTemperature"; }
// OpenFOAM 13's externalTemperature: the same wall with OpenFOAM 13's
// coefficients (heat fluxes and a heat transfer coefficient together).
inline const char* foundationExternalTemperatureType() { return "externalTemperature"; }
inline bool isExternalWallTemperatureType(const std::string& t) {
    return t == externalWallTemperatureType() || t == foundationExternalTemperatureType();
}
// lumpedMassWallTemperature (multi-region cases update its wall temperature).
inline const char* lumpedMassWallTemperatureType() { return "lumpedMassWallTemperature"; }
// The two-phase form of chtMultiRegionTwoPhaseEulerFoam (a solid against
// the liquid and vapour of a reacting two-phase Euler region).
inline const char* twoPhaseCoupledTemperatureType() {
    return "compressible::turbulentTemperatureTwoPhaseRadCoupledMixed";
}
// filmPyrolysisRadiativeCoupledMixed (fireFoam with a surface film over a
// pyrolysis region; the fire solver turns it on and sets the coefficients).
void setFilmPyrolysisCouplingActive(bool active);
inline const char* filmPyrolysisTemperatureType() { return "filmPyrolysisRadiativeCoupledMixed"; }
// OpenFOAM 13's multiphaseCoupledTemperature: each phase temperature of a
// multiphaseEuler region against a coupledTemperature wall of a solid.
inline const char* multiphaseCoupledTemperatureType() { return "multiphaseCoupledTemperature"; }
inline bool isCoupledTemperatureType(const std::string& t) {
    return t == coupledTemperatureType() || t == radCoupledTemperatureType() || t == humidityCoupledTemperatureType() ||
           t == twoPhaseCoupledTemperatureType() || t == multiphaseCoupledTemperatureType();
}

}  // namespace vela::fv
