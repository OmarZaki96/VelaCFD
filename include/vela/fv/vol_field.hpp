// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/core/tensor.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

// Next value of the global field event counter (VolField::eventNo).
long long nextFieldEvent();

// Cell-centred field (OpenFOAM GeometricField<T, fvPatchField, volMesh>):
// internal values [nCells] plus boundary face values [nBoundaryFaces]
// in device memory, and one boundary condition per patch.
//
// With coupled patches the internal array has nCells + nGhosts entries:
// after the owned cells come the ghost cells' values (the neighbour side of
// each coupled face, see vela/mesh/coupling.hpp). They are a cache of the
// owned values: refreshed with the boundary values (correctBoundaryConditions,
// evaluateBoundaries) and by every fvc/fvm operator before it reads the
// field, so that, as with OpenFOAM's patchNeighbourField(), values across a
// coupling always follow the current owned values. Kernels outside the
// operators that read values across faces call updateGhosts() first.
template <class T>
class VolField {
public:
    // Explicit internal values and one spec per mesh patch (specs may be
    // shorter than the patch list; missing patches use the default).
    VolField(const FvContext& ctx, std::string name, const std::vector<T>& internal,
             const std::vector<PatchFieldSpec<T>>& patches);
    // Uniform internal value; every patch gets `defaultPatchType`
    // (constraint patches keep their constraint type).
    VolField(const FvContext& ctx, std::string name, const T& uniformValue,
             const std::string& defaultPatchType = "zeroGradient");
    // Result field of an operator that writes every internal and boundary
    // value itself: storage is left unset and no boundary is evaluated,
    // which saves the fill and evaluate kernels of a temporary.
    struct Unset {};
    VolField(const FvContext& ctx, std::string name, Unset, const std::string& defaultPatchType);

    VolField(VolField&&) noexcept = default;
    VolField(const VolField&) = delete;
    VolField& operator=(const VolField&) = delete;

    const FvContext& context() const { return *ctx_; }
    const std::string& name() const { return name_; }
    // Renames the field (before it is registered or written).
    void setName(std::string name) { name_ = std::move(name); }

    Array<T>& internal() { return internal_; }
    const Array<T>& internal() const { return internal_; }
    // Sets the owned cells' values (nCells entries; the ghost slots are
    // kept, filled by the next operator or updateGhosts()). Use this, not
    // internal().assign(), which would drop the ghost slots.
    void setInternal(const std::vector<T>& owned);
    // The same from a backend array of nCells (or nCells + nGhosts) values.
    void setInternal(const Array<T>& owned);
    Array<T>& boundary() { return boundary_; }
    const Array<T>& boundary() const { return boundary_; }

    // OpenFOAM's event number: renewed when the field is set (setInternal)
    // or its boundary evaluated (correctBoundaryConditions and the other
    // evaluations; every change of a solved field ends with one, in
    // OpenFOAM too), but not by the coefficient update of matrix assembly
    // (updateCoeffs), which OpenFOAM's fvMatrix constructor makes with the
    // event number kept. A gradient cached under fvSolution's cache
    // dictionary is reused while the field keeps the event number it was
    // computed at. touch() marks any other change.
    long long eventNo() const { return eventNo_; }
    void touch() { eventNo_ = nextFieldEvent(); }

    label nPatches() const { return static_cast<label>(patches_.size()); }
    PatchField<T>& patchField(label i) { return *patches_[i]; }
    const PatchField<T>& patchField(label i) const { return *patches_[i]; }
    // Replace a patch's boundary condition.
    void setPatchField(label i, std::unique_ptr<PatchField<T>> pf);

    // Recompute boundary face values from the internal field, updating
    // the patch coefficients first where that has not happened since the
    // last evaluation (OpenFOAM's evaluate()).
    void correctBoundaryConditions();
    // The same for the patches that fix the value only (OpenFOAM's
    // correctUphiBCs after a mesh motion).
    void correctFixedValueBoundaries();
    // Coefficient updates (flux, other fields, time) of patches not yet
    // updated since their last evaluation; fvm operators call this.
    void updateCoeffs(const PatchUpdateArgs& args = {});
    // Face values from the current coefficients only (no update).
    void evaluateBoundaries();
    // Coupled patch values only, from the current cells (after a direct
    // change of internal and boundary values, as in field relaxation).
    void evaluateCoupled();
    // Ghost values only (no boundary update). Const: the ghost values are a
    // cache of the owned values.
    void updateGhosts() const;

    // True if any patch fixes the value (otherwise e.g. pressure needs a
    // reference level).
    bool needReference() const;

    // OpenFOAM coefficient arrays over all boundary faces (empty -> 0).
    void valueInternalCoeffs(Array<T>& out) const;
    void valueBoundaryCoeffs(Array<T>& out) const;
    void gradientInternalCoeffs(Array<T>& out) const;
    void gradientBoundaryCoeffs(Array<T>& out) const;

    // Old-time levels for ddt schemes. storeOldTime() shifts
    // old -> oldOld and copies the current internal field into old.
    void storeOldTime();
    // A restart that brings the previous level (OpenFOAM's <field>_0): the
    // next storeOldTime() makes it the old-old level.
    void presetOldTime(const Array<T>& internal, const Array<T>& boundary) {
        old_ = internal.clone();
        oldB_ = boundary.clone();
        nOld_ = 1;
    }
    // After a mesh motion that changed the AMI weights: the old levels'
    // ghost values are interpolated again (OpenFOAM interpolates an old
    // field across a coupled patch with the current weights).
    void refreshOldTimeGhosts();
    label nOldTimes() const { return nOld_; }
    // True once after the storeOldTime() that created the old level (no
    // earlier level, no restart file): OpenFOAM creates that level lazily,
    // at its first use in the step, so values set in the cells before then
    // (wall-function epsilon and omega) are in it. Cleared by the call.
    bool takeFreshOldTime() {
        const bool f = freshOld_;
        freshOld_ = false;
        return f;
    }
    const Array<T>& oldTime() const { return old_; }
    Array<T>& oldTimeRef() { return old_; }
    const Array<T>& oldOldTime() const { return oldOld_; }
    Array<T>& oldOldTimeRef() { return oldOld_; }
    // Sets the old-time level (a field built to write an old level).
    void setOldTime(const Array<T>& internal, const Array<T>& boundary) {
        old_ = internal.clone();
        oldB_ = boundary.clone();
        nOld_ = 1;
    }
    // The old-time level read from a restart (OpenFOAM's <name>_0 file):
    // the first storeOldTime() makes it the old-old level, so a backward
    // step right after the restart is second order as in OpenFOAM. A field
    // whose solver never stores old levels ignores it.
    void setRestartOldTime(const Array<T>& internal, const Array<T>& boundary) {
        restartOld_ = internal.clone();
        restartOldB_ = boundary.clone();
        hasRestartOld_ = true;
    }
    bool hasRestartOldTime() const { return hasRestartOld_; }
    const Array<T>& restartOldTime() const { return restartOld_; }
    const Array<T>& restartOldTimeBoundary() const { return restartOldB_; }
    // Boundary values at the old-time levels (stored with the internal ones).
    const Array<T>& oldTimeBoundary() const { return oldB_; }
    const Array<T>& oldOldTimeBoundary() const { return oldOldB_; }
    // Number of storeOldTime() calls: identifies the current time step.
    long long timeIndex() const { return timeIndex_; }
    // OpenFOAM 13 backwardDdtScheme is Euler while the field has fewer than
    // two old levels, and the first backward evaluation makes the old-old
    // level (a copy of the old one). So on the run's first step only the
    // first ddt of a field is Euler; later ones in the same step (PIMPLE
    // outer correctors, ddtCorr after the momentum equation) are backward.
    // markBackwardDdt() records that evaluation; backwardDdtSeen() tells.
    void markBackwardDdt() const { backwardDdtStep_ = timeIndex_; }
    bool backwardDdtSeen() const { return backwardDdtStep_ == timeIndex_; }

    // Crank-Nicolson state (OpenFOAM's ddt0 field): the time derivative of
    // the previous step, on cells and boundary faces, and the coefficients
    // of the current step, D = coef*(psi - psi0)/dt - offCentre*ddt0.
    // The first step after the start is Euler (coef 1, offCentre 0, ddt0 0).
    struct CrankNicolson {
        Array<T> ddt0, ddt0Boundary;
        scalar coef = 1, offCentre = 0;
        long long index = -1;  // timeIndex() of the last update
        long long steps = 0;
        // OpenFOAM 13 (Foundation): assigning ddt0 updates its time index,
        // so it advances once per time step (at its first use).
        long long evaluated = -1;
        bool evaluatedOnce = false;  // a call has evaluated ddt0 (v2412 reuse)
        // Read from a restart's ddt0(<name>) file (OpenFOAM's DDt0Field read
        // constructor: full off-centring from the first step, ddt0 advanced
        // at its first use).
        bool restarted = false;
    };
    // Restart state: ddt0 values on the cells and boundary faces.
    void setCrankNicolsonRestart(Array<T> ddt0, Array<T> ddt0Boundary) {
        // Decomposed: the read values are the owned cells; the state has the
        // ghost slots too (the advance re-sizes, and so zeroes, an array of
        // another size).
        const auto n = static_cast<std::size_t>(ctx_->nCellsWithGhosts());
        if (ddt0.size() < static_cast<label>(n)) {
            std::vector<T> h = ddt0.toHost();
            h.resize(n, T{});
            ddt0.assign(h);
            if (ctx_->nGhosts() > 0) ctx_->fillGhosts(ddt0.data());
        }
        cn_.ddt0 = std::move(ddt0);
        cn_.ddt0Boundary = std::move(ddt0Boundary);
        cn_.steps = 2;
        cn_.index = -1;
        cn_.restarted = true;
    }
    // Advanced by fvm::crankNicolsonState() (on every call from the second
    // step on, as OpenFOAM v1912 does).
    CrankNicolson& crankNicolsonState() { return cn_; }
    const CrankNicolson& crankNicolsonState() const { return cn_; }

    // Host copies, for I/O and tests.
    // Owned cells only (no ghosts).
    std::vector<T> internalToHost() const;
    std::vector<T> boundaryToHost() const { return boundary_.toHost(); }

    // OpenFOAM's processor patch values are those of the field's last
    // evaluation: changes to the cells since (a wall function setting its
    // cells) reach the neighbouring processor only at the next evaluation.
    // freezeGhosts(slots) fills the ghosts once and keeps these ghost slots
    // (the processor ones) at their current values in every later fill
    // until thawGhosts().
    void freezeGhosts(const Array<label>& slots);
    void thawGhosts() {
        frozenSlots_ = Array<label>();
        frozenValues_ = Array<T>();
        heldAtOwn_ = false;
    }
    // A processor patch read without a `value` entry starts with the values
    // of its own cells (OpenFOAM's processorFvPatchField: patchInternalField)
    // and keeps them until the field's first evaluation: the ghost slots of
    // these coupled faces hold their owner cells' values until then
    // (correctBoundaryConditions, evaluateCoupled, evaluateBoundaries).
    void holdGhostsAtOwnUntilEvaluated(const Array<label>& coupledFaces);
    bool ghostsHeldAtOwn() const { return heldAtOwn_; }
    // The ghosts were held when the old level was stored: oldTime()'s ghost
    // slots, not the neighbours' old cells, are the old processor values.
    bool oldGhostsHeld() const { return oldGhostsHeld_ && oldNumbering_ == ctx_->ghostNumbering(); }
    // The processor ghosts keep their current values (the neighbours' cells
    // now) until the field's next evaluation, as OpenFOAM's processor patch
    // values do when the cells change without a boundary update.
    void holdProcessorGhostsUntilEvaluated();
    // The processor ghosts keep the values they hold now, without taking the
    // neighbours' cells first: the patchwise result of a field function
    // (OpenFOAM computes a result's processor values from its operands'
    // processor values, and evaluateLocal leaves them).
    void holdProcessorGhostsAsComputed();
    // The ghost slots of these coupled faces hold the given values (one per
    // face: processor patch values read from a file) until then.
    void holdGhostsUntilEvaluated(const Array<label>& coupledFaces, const std::vector<T>& values);
    // The cells changed without a boundary update (OpenFOAM's
    // fvConstraints::constrain(field)): coupled patches follow the cells,
    // held processor ghosts and every other patch keep their values.
    void cellsChanged();
    bool ghostsFrozen() const { return frozenSlots_.size() > 0; }

private:
    // Applies op to every patch: runs of plain mixed patches in one kernel
    // (mixedBatch), any other patch through single(patch), in patch order.
    template <class F>
    void forPatchesBatched(MixedOp op, T* out, F single) const;
    // Ghost values from the owned cells, shifted by the jumps of jump
    // cyclics (fan, fixedJump, ...; OpenFOAM's patchNeighbourField).
    void fillGhosts() const;
    const FvContext* ctx_;
    std::string name_;
    Array<T> internal_, boundary_;
    std::vector<std::unique_ptr<PatchField<T>>> patches_;
    std::vector<label> jumpOwners_;  // owner patches of jump cyclics
    Array<label> frozenSlots_;       // freezeGhosts
    Array<T> frozenValues_;
    long frozenNumbering_ = 0;  // FvContext::ghostNumbering() of the slots
    bool heldAtOwn_ = false;  // holdGhostsAtOwnUntilEvaluated
    void releaseHeldGhosts();
    void holdProcessorGhosts(bool fill);
    Array<T> old_, oldOld_, oldB_, oldOldB_;
    label nOld_ = 0;
    bool freshOld_ = false;
    bool oldGhostsHeld_ = false;
    long oldNumbering_ = 0;  // FvContext::ghostNumbering() of the old level
    Array<T> restartOld_, restartOldB_;
    bool hasRestartOld_ = false;
    long long timeIndex_ = 0;
    mutable long long backwardDdtStep_ = -1;
    CrankNicolson cn_;
    long long eventNo_ = nextFieldEvent();
};

// Face field (OpenFOAM surfaceField): one value per face, internal faces
// first then boundary faces, in device memory.
template <class T>
class SurfaceField {
public:
    SurfaceField(const FvContext& ctx, std::string name);
    SurfaceField(const FvContext& ctx, std::string name, const T& uniformValue);

    const FvContext& context() const { return *ctx_; }
    const std::string& name() const { return name_; }
    void setName(std::string name) { name_ = std::move(name); }
    Array<T>& values() { return values_; }
    const Array<T>& values() const { return values_; }
    // Pointer to boundary-face values (index f - nInternalFaces).
    const T* boundaryData() const { return values_.data() + ctx_->nInternalFaces(); }
    std::vector<T> toHost() const { return values_.toHost(); }

private:
    const FvContext* ctx_;
    std::string name_;
    Array<T> values_;
};

using volScalarField = VolField<scalar>;
using volVectorField = VolField<Vec3>;
using volTensorField = VolField<Tensor>;
using volSymmTensorField = VolField<SymmTensor>;
using surfaceScalarField = SurfaceField<scalar>;
using surfaceVectorField = SurfaceField<Vec3>;

// OpenFOAM's fixedFluxPressure and fixedFluxExtrapolatedPressure, the
// latter a fixedFluxPressure in every respect but constrainHbyA.
// The conditions whose gradient the pressure equation sets
// (constrainPressure): fixedFluxPressure, fixedFluxExtrapolatedPressure and
// v2412's prghPermeableAlphaTotalPressure (OpenFOAM's updateableSnGrad).
bool isFixedFluxPressure(const PatchField<scalar>& pf);
// After the pressure equation wrote such a condition's refGrad: the rest of
// its update (prghPermeableAlphaTotalPressure's total pressure and value
// fraction). Nothing for the fixed-flux conditions.
void snGradConstrained(MixedPatchField<scalar>& pf);
// constrainHbyA: HbyA takes U's boundary values on the patches where U is
// not assignable, except where the pressure p is
// fixedFluxExtrapolatedPressure (HbyA keeps its extrapolated values there).
bool extrapolatesHbyA(const volScalarField& p, label patchi);

}  // namespace vela::fv
