// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/vol_field.hpp"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/jump_cyclic.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

long long nextFieldEvent() {
    static std::atomic<long long> counter{0};
    return ++counter;
}

template <class T>
VolField<T>::VolField(const FvContext& ctx, std::string name, const std::vector<T>& internal,
                      const std::vector<PatchFieldSpec<T>>& patches)
    : ctx_(&ctx), name_(std::move(name)) {
    if (static_cast<label>(internal.size()) != ctx.nCells()) {
        throw std::runtime_error("VolField " + name_ + ": internal field size mismatch");
    }
    if (ctx.nGhosts() > 0) {
        std::vector<T> withGhosts(internal);
        withGhosts.resize(static_cast<std::size_t>(ctx.nCellsWithGhosts()), FieldTraits<T>::uniform(0));
        internal_.assign(withGhosts);
        ctx.fillGhosts(internal_.data());
    } else {
        internal_.assign(internal);
    }
    // Zero before the patches are built: empty patches never write their
    // values, and no condition may see unset memory before its first
    // evaluation.
    fillArray(boundary_, ctx.nBoundaryFaces(), FieldTraits<T>::uniform(0));
    const label np = static_cast<label>(ctx.patches().size());
    for (label i = 0; i < np; ++i) {
        const PatchFieldSpec<T> spec = i < static_cast<label>(patches.size()) ? patches[i] : PatchFieldSpec<T>{};
        patches_.push_back(makePatchField<T>(ctx, i, spec));
    }
    jumpOwners_ = jumpCyclicOwners(patches_, true);
    std::vector<label> updatedFirst;
    {
        PatchUpdateArgs args;
        args.internal = internal_.data();
        args.boundary = boundary_.data();
        for (auto& p : patches_) {
            if (!p->updateOnConstruction()) continue;
            if (p->readsPatch() >= 0) {
                evaluateBoundaries();
                if (patches_[p->readsPatch()]->valueSetOnUpdate()) updatedFirst.push_back(p->readsPatch());
            }
            p->update(args);
            p->clearUpdated();
        }
    }
    evaluateBoundaries();
    // Conditions that start from the file's "value" entry.
    for (label i = 0; i < np && i < static_cast<label>(patches.size()); ++i) {
        const PatchField<T>& pf = *patches_[i];
        const std::vector<T>& v = patches[i].value;
        if (v.empty() && pf.initialValueFromFile() && pf.size() > 0 && io::foundationDialect() &&
            (pf.type() == "inletOutlet" || pf.type() == "outletInlet")) {
            // OpenFOAM 13/14 inletOutlet/outletInlet with no "value" entry:
            // the value is the inletValue (as evaluated above) and the
            // constructor's coefficients (valueFraction 0, refGradient 0)
            // hold until the first update, as with a value from the file.
            pf.valueLoadedFromFile();
            continue;
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            if (v.empty() && pf.size() > 0 && io::foundationDialect() && io::foundationVersion() >= 14 &&
                pf.type() == "pressureInletOutletVelocity") {
                // OpenFOAM 14 evaluates it from the cells when the file has no
                // value (13 requires one).
                auto& pio = static_cast<PressureInletOutletVelocityPatchField&>(*patches_[i]);
                pio.evaluateWithoutValue(internal_.data(), boundary_.data());
                continue;
            }
        }
        if (!pf.initialValueFromFile() || v.empty() || pf.size() == 0) continue;
        if (std::find(updatedFirst.begin(), updatedFirst.end(), i) != updatedFirst.end()) continue;
        if (v.size() != 1 && static_cast<label>(v.size()) != pf.size()) continue;
        Array<T> tmp;
        if (v.size() == 1)
            fillArray(tmp, pf.size(), v[0]);
        else
            tmp.assign(v);
        mem::copyBackendToBackend(boundary_.data() + pf.boundaryStart(), tmp.data(), sizeof(T) * pf.size());
        pf.valueLoadedFromFile();
    }
}

template <class T>
VolField<T>::VolField(const FvContext& ctx, std::string name, const T& uniformValue,
                      const std::string& defaultPatchType)
    : ctx_(&ctx), name_(std::move(name)) {
    fillArray(internal_, ctx.nCellsWithGhosts(), uniformValue);
    boundary_ = Array<T>(ctx.nBoundaryFaces());
    for (label i = 0; i < static_cast<label>(ctx.patches().size()); ++i) {
        PatchFieldSpec<T> spec;
        const std::string& pt = ctx.patches()[i].type;
        // OpenFOAM: a patch type with its own patch field (overset) wins over
        // the requested default type.
        spec.type = (isConstraintPatchType(pt) || pt == "overset") ? pt : defaultPatchType;
        spec.value = {uniformValue};
        patches_.push_back(makePatchField<T>(ctx, i, spec));
    }
    evaluateBoundaries();
}

template <class T>
VolField<T>::VolField(const FvContext& ctx, std::string name, Unset, const std::string& defaultPatchType)
    : ctx_(&ctx), name_(std::move(name)), internal_(ctx.nCellsWithGhosts()), boundary_(ctx.nBoundaryFaces()) {
    for (label i = 0; i < static_cast<label>(ctx.patches().size()); ++i) {
        PatchFieldSpec<T> spec;
        const std::string& pt = ctx.patches()[i].type;
        // OpenFOAM: a patch type with its own patch field (overset) wins over
        // the requested default type.
        spec.type = (isConstraintPatchType(pt) || pt == "overset") ? pt : defaultPatchType;
        spec.value = {FieldTraits<T>::uniform(0)};
        patches_.push_back(makePatchField<T>(ctx, i, spec));
    }
}

template <class T>
void VolField<T>::setPatchField(label i, std::unique_ptr<PatchField<T>> pf) {
    patches_.at(i) = std::move(pf);
    jumpOwners_ = jumpCyclicOwners(patches_, false);
}

namespace {
// x[slots[k]] = v[k] (free functions: device lambdas cannot live in
// private members).
template <class T>
void scatterSlots(T* x, const Array<label>& slots, const Array<T>& v) {
    const label* sl = slots.data();
    const T* vv = v.data();
    parallel_for(slots.size(), VELA_LAMBDA(label k) { x[sl[k]] = vv[k]; });
}
template <class T>
void gatherSlots(const T* x, const Array<label>& slots, Array<T>& v) {
    const label* sl = slots.data();
    T* vv = v.data();
    parallel_for(slots.size(), VELA_LAMBDA(label k) { vv[k] = x[sl[k]]; });
}
}  // namespace

template <class T>
void VolField<T>::fillGhosts() const {
    // An internal array set with internal().assign() of the owned cells
    // only has no ghost slots: make them (filling past its end would write
    // over other memory).
    if (ctx_->nGhosts() > 0 && internal_.size() < ctx_->nCellsWithGhosts()) {
        Array<T> withGhosts(ctx_->nCellsWithGhosts());
        if (internal_.size() > 0)
            mem::copyBackendToBackend(withGhosts.data(), internal_.data(),
                                      sizeof(T) * static_cast<std::size_t>(internal_.size()));
        const_cast<VolField*>(this)->internal_ = std::move(withGhosts);
    }
    T* x = const_cast<T*>(internal_.data());
    ctx_->fillGhosts(x);
    if constexpr (std::is_same_v<T, scalar>) {
        for (label i : jumpOwners_) static_cast<const JumpCyclicPatchField&>(*patches_[i]).applyToGhosts(x);
    } else if constexpr (std::is_same_v<T, Vec3>) {
        for (label i : jumpOwners_) static_cast<const JumpCyclicVectorPatchField&>(*patches_[i]).applyToGhosts(x);
    }
    if (frozenSlots_.size() == 0) return;
    if (frozenNumbering_ != ctx_->ghostNumbering()) {
        const_cast<VolField*>(this)->thawGhosts();
        return;
    }
    scatterSlots(x, frozenSlots_, frozenValues_);
}

template <class T>
void VolField<T>::freezeGhosts(const Array<label>& slots) {
    thawGhosts();
    fillGhosts();
    if (slots.size() == 0) return;
    Array<T> vals(slots.size());
    gatherSlots(internal_.data(), slots, vals);
    frozenSlots_ = slots.clone();
    frozenNumbering_ = ctx_->ghostNumbering();
    frozenValues_ = std::move(vals);
}

template <class T>
void VolField<T>::releaseHeldGhosts() {
    if (!heldAtOwn_) return;
    thawGhosts();
}

template <class T>
void VolField<T>::holdProcessorGhostsUntilEvaluated() {
    holdProcessorGhosts(true);
}

template <class T>
void VolField<T>::holdProcessorGhostsAsComputed() {
    holdProcessorGhosts(false);
}

template <class T>
void VolField<T>::holdProcessorGhosts(bool fill) {
    const label np = ctx_->nProcessorGhosts();
    const label first = ctx_->nCells() + ctx_->processorGhostStart();
    std::vector<label> h(static_cast<std::size_t>(np));
    for (label i = 0; i < np; ++i) h[static_cast<std::size_t>(i)] = first + i;
    // OpenFOAM 13/14 non-conformal couples across processors
    // (nonConformalProcessorCyclic) are processor patches too: their values
    // also stay as last evaluated.
    const FvMesh& fm = ctx_->mesh();
    const Couplings& cp = fm.couplings();
    // (VELA_NCC_PROCESSOR_FORMS=0: not, validation only.)
    const char* nccForms = std::getenv("VELA_NCC_PROCESSOR_FORMS");
    if (!cp.stitchedPatchSize.empty() && !(nccForms && std::string(nccForms) == "0"))
        for (std::size_t p = 0; p < fm.patches().size(); ++p) {
            if (fm.patches()[p].type != "nonConformalProcessorCyclic" || cp.patchGhostStart[p] < 0) continue;
            for (label i = 0; i < cp.stitchedPatchSize[p]; ++i) h.push_back(ctx_->nCells() + cp.patchGhostStart[p] + i);
        }
    if (h.empty()) return;
    Array<label> slots(static_cast<label>(h.size()));
    slots.assign(h);
    // The ghosts as they stand, ghosts already held included (a second
    // hold before the next evaluation keeps the first one's values).
    if (fill) fillGhosts();
    Array<T> vals(slots.size());
    gatherSlots(internal_.data(), slots, vals);
    frozenSlots_ = std::move(slots);
    frozenNumbering_ = ctx_->ghostNumbering();
    frozenValues_ = std::move(vals);
    heldAtOwn_ = true;
}

template <class T>
void VolField<T>::holdGhostsUntilEvaluated(const Array<label>& coupledFaces, const std::vector<T>& values) {
    thawGhosts();
    fillGhosts();
    const label n = coupledFaces.size();
    if (n == 0) return;
    Array<label> slots(n);
    Array<T> vals(n);
    vals.assign(values);
    const FvView v = ctx_->view();
    const label* f = coupledFaces.data();
    const T* q = vals.data();
    T* x = internal_.data();
    label* s = slots.data();
    parallel_for(
        n, VELA_LAMBDA(label j) {
            s[j] = v.m.neighbour[f[j]];
            x[s[j]] = q[j];
        });
    frozenSlots_ = std::move(slots);
    frozenNumbering_ = ctx_->ghostNumbering();
    frozenValues_ = std::move(vals);
    heldAtOwn_ = true;
}

template <class T>
void VolField<T>::holdGhostsAtOwnUntilEvaluated(const Array<label>& coupledFaces) {
    thawGhosts();
    fillGhosts();
    const label n = coupledFaces.size();
    if (n == 0) {
        fillGhosts();  // collective: as many exchanges as the holding processes
        return;
    }
    Array<label> slots(n);
    Array<T> vals(n);
    const FvView v = ctx_->view();
    const label* f = coupledFaces.data();
    const T* x = internal_.data();
    label* s = slots.data();
    T* o = vals.data();
    parallel_for(
        n, VELA_LAMBDA(label j) {
            s[j] = v.m.neighbour[f[j]];
            o[j] = x[v.m.owner[f[j]]];
        });
    frozenSlots_ = std::move(slots);
    frozenNumbering_ = ctx_->ghostNumbering();
    frozenValues_ = std::move(vals);
    heldAtOwn_ = true;
    fillGhosts();
}

template <class T>
void VolField<T>::refreshOldTimeGhosts() {
    oldGhostsHeld_ = false;
    for (Array<T>* a : {&old_, &oldOld_}) {
        if (a->size() != internal_.size()) continue;
        ctx_->fillGhosts(a->data());
        if constexpr (std::is_same_v<T, scalar>) {
            for (label i : jumpOwners_) static_cast<const JumpCyclicPatchField&>(*patches_[i]).applyToGhosts(a->data());
        }
    }
}

template <class T>
void VolField<T>::evaluateCoupled() {
    releaseHeldGhosts();
    touch();
    fillGhosts();
    for (auto& p : patches_) {
        if (p->coupled()) p->evaluate(internal_.data(), boundary_.data());
    }
}

template <class T>
void VolField<T>::cellsChanged() {
    touch();
    fillGhosts();
    for (auto& p : patches_) {
        if (p->coupled()) p->evaluate(internal_.data(), boundary_.data());
    }
}

template <class T>
void VolField<T>::evaluateBoundaries() {
    releaseHeldGhosts();
    touch();
    fillGhosts();
    T* b = boundary_.data();
    forPatchesBatched(MixedOp::evaluate, b, [&](const PatchField<T>& p) { p.evaluate(internal_.data(), b); });
}

template <class T>
void VolField<T>::correctBoundaryConditions() {
    releaseHeldGhosts();
    touch();
    // Overset: the interpolated cells first (oversetFvPatchField's
    // initEvaluate, before any patch is evaluated).
    if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3> || std::is_same_v<T, Tensor>) {
        const Overset* ov = ctx_->overset();
        if (ov && !ov->solving() && !ov->suppressed(name_)) {
            for (const auto& p : patches_) {
                if (p->type() == "overset") {
                    ov->interpolate(internal_.data());
                    // setHoleCellValue (v2412): the hole and special cells
                    // take holeCellValue after the interpolation.
                    if (const T* hv = p->oversetHoleCellValue()) {
                        const T v = *hv;
                        const label* types = ov->cellTypes().data();
                        T* x = internal_.data();
                        parallel_for(
                            ctx_->nCells(), VELA_LAMBDA(label c) {
                                if (types[c] == 2 || types[c] == 3) x[c] = v;
                            });
                    }
                    break;
                }
            }
        }
    }
    ctx_->unpinGhosts(internal_.data());
    PatchUpdateArgs args;
    args.internal = internal_.data();
    args.boundary = boundary_.data();
    // Jump cyclics update their jump first (OpenFOAM's coupled evaluate
    // updates the coefficients before reading the neighbour values).
    if (!jumpOwners_.empty()) {
        for (auto& p : patches_) {
            if (dynamic_cast<const JumpCyclicPatchField*>(p.get()) ||
                dynamic_cast<const JumpCyclicVectorPatchField*>(p.get()))
                p->update(args);
        }
    }
    fillGhosts();
    // Runs of plain mixed patches are evaluated in one kernel; any other
    // patch first flushes the run, so the order of reads and writes is
    // that of the patch-by-patch loop.
    MixedEval<T> run[maxMixedBatch];
    int nRun = 0;
    const auto flush = [&] {
        if (nRun > 0) mixedBatch(*ctx_, run, nRun, MixedOp::evaluate, internal_.data(), boundary_.data());
        nRun = 0;
    };
    for (auto& p : patches_) {
        if (p->batchableEvaluate()) {
            p->update(args);
            static_cast<const MixedPatchField<T>&>(*p).markEvaluated();
            run[nRun++] = static_cast<const MixedPatchField<T>&>(*p).evalParams();
            if (nRun == maxMixedBatch) flush();
        } else {
            flush();
            p->initEvaluate(args);
            p->update(args);
            p->evaluate(internal_.data(), boundary_.data());
        }
        p->clearUpdated();
    }
    flush();
}

template <class T>
void VolField<T>::correctFixedValueBoundaries() {
    touch();
    PatchUpdateArgs args;
    args.internal = internal_.data();
    args.boundary = boundary_.data();
    for (auto& p : patches_) {
        if (!p->fixesValue()) continue;
        p->initEvaluate(args);
        p->update(args);
        p->evaluate(internal_.data(), boundary_.data());
        p->clearUpdated();
    }
}

template <class T>
template <class F>
void VolField<T>::forPatchesBatched(MixedOp op, T* out, F single) const {
    MixedEval<T> run[maxMixedBatch];
    int nRun = 0;
    const auto flush = [&] {
        if (nRun > 0) mixedBatch(*ctx_, run, nRun, op, internal_.data(), out);
        nRun = 0;
    };
    for (const auto& p : patches_) {
        if (p->batchableEvaluate()) {
            run[nRun++] = static_cast<const MixedPatchField<T>&>(*p).evalParams();
            if (nRun == maxMixedBatch) flush();
        } else {
            flush();
            single(*p);
        }
    }
    flush();
}

template <class T>
void VolField<T>::updateCoeffs(const PatchUpdateArgs& argsIn) {
    PatchUpdateArgs args = argsIn;
    args.internal = internal_.data();
    args.boundary = boundary_.data();
    for (auto& p : patches_) {
        if (p->updated()) continue;
        p->update(args);
        if (p->updated() && p->valueSetOnUpdate()) {
            p->evaluate(internal_.data(), boundary_.data());
            if (p->evaluatesOnUpdate()) p->clearUpdated();
        }
    }
    if (!jumpOwners_.empty()) fillGhosts();  // the updated jumps
}

template <class T>
bool VolField<T>::needReference() const {
    bool fixes = false;
    for (const auto& p : patches_) fixes = fixes || p->fixesValue();
    // Decomposed runs: the level is fixed if any processor has such a patch.
    return !parallel::any(fixes);
}

namespace {
template <class T>
void ensure(Array<T>& a, label n) {
    if (a.size() != n) a = Array<T>(n);
}
}  // namespace

template <class T>
void VolField<T>::valueInternalCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    forPatchesBatched(MixedOp::valueInternalCoeffs, out.data(),
                      [&](const PatchField<T>& p) { p.valueInternalCoeffs(out.data()); });
}
template <class T>
void VolField<T>::valueBoundaryCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    forPatchesBatched(MixedOp::valueBoundaryCoeffs, out.data(), [&](const PatchField<T>& p) {
        p.valueBoundaryCoeffs(internal_.data(), boundary_.data(), out.data());
    });
}
template <class T>
void VolField<T>::gradientInternalCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    forPatchesBatched(MixedOp::gradientInternalCoeffs, out.data(),
                      [&](const PatchField<T>& p) { p.gradientInternalCoeffs(out.data()); });
}
template <class T>
void VolField<T>::gradientBoundaryCoeffs(Array<T>& out) const {
    ensure(out, ctx_->nBoundaryFaces());
    forPatchesBatched(MixedOp::gradientBoundaryCoeffs, out.data(), [&](const PatchField<T>& p) {
        p.gradientBoundaryCoeffs(internal_.data(), boundary_.data(), out.data());
    });
}

template <class T>
std::vector<T> VolField<T>::internalToHost() const {
    std::vector<T> v = internal_.toHost();
    v.resize(static_cast<std::size_t>(ctx_->nCells()));
    return v;
}

template <class T>
void VolField<T>::setInternal(const std::vector<T>& owned) {
    touch();
    const std::size_t n = static_cast<std::size_t>(ctx_->nCellsWithGhosts());
    if (owned.size() == n || ctx_->nGhosts() == 0) {
        internal_.assign(owned);
        return;
    }
    if (owned.size() != static_cast<std::size_t>(ctx_->nCells()))
        throw std::runtime_error("VolField " + name_ + ": internal field size mismatch");
    std::vector<T> withGhosts(owned);
    withGhosts.resize(n, FieldTraits<T>::uniform(0));
    internal_.assign(withGhosts);
}

template <class T>
void VolField<T>::setInternal(const Array<T>& owned) {
    touch();
    const label n = ctx_->nCellsWithGhosts();
    if (owned.size() == n || ctx_->nGhosts() == 0) {
        internal_ = owned.clone();
        return;
    }
    if (owned.size() != ctx_->nCells())
        throw std::runtime_error("VolField " + name_ + ": internal field size mismatch");
    if (internal_.size() != n) internal_ = Array<T>(n);
    mem::copyBackendToBackend(internal_.data(), owned.data(), sizeof(T) * static_cast<std::size_t>(ctx_->nCells()));
}

template <class T>
void VolField<T>::updateGhosts() const {
    fillGhosts();
}

template <class T>
void VolField<T>::storeOldTime() {
    if (hasRestartOld_) {  // the restart's old level becomes the old-old one
        old_ = std::move(restartOld_);
        oldB_ = std::move(restartOldB_);
        hasRestartOld_ = false;
        nOld_ = 1;
    }
    if (nOld_ >= 1) {
        oldOld_ = std::move(old_);
        oldOldB_ = std::move(oldB_);
    }
    freshOld_ = nOld_ == 0;
    old_ = internal_.clone();
    oldB_ = boundary_.clone();
    oldGhostsHeld_ = heldAtOwn_ && frozenNumbering_ == ctx_->ghostNumbering();
    oldNumbering_ = ctx_->ghostNumbering();
    nOld_ = nOld_ >= 1 ? 2 : 1;
    ++timeIndex_;
}

template <class T>
SurfaceField<T>::SurfaceField(const FvContext& ctx, std::string name)
    : ctx_(&ctx), name_(std::move(name)), values_(ctx.nFaces()) {}

template <class T>
SurfaceField<T>::SurfaceField(const FvContext& ctx, std::string name, const T& v) : ctx_(&ctx), name_(std::move(name)) {
    fillArray(values_, ctx.nFaces(), v);
}

template class VolField<scalar>;
template class VolField<Vec3>;
template class VolField<Tensor>;
template class VolField<SymmTensor>;
template class SurfaceField<scalar>;
template class SurfaceField<Vec3>;
template class SurfaceField<Tensor>;
template class SurfaceField<SymmTensor>;
template class VolField<SymmTensorGrad>;

bool isFixedFluxPressure(const PatchField<scalar>& pf) {
    const std::string t = pf.type();
    return t == "fixedFluxPressure" || t == "fixedFluxExtrapolatedPressure" || t == "prghPermeableAlphaTotalPressure";
}

void snGradConstrained(MixedPatchField<scalar>& pf) {
    if (auto* p = dynamic_cast<PrghPermeableAlphaTotalPressurePatchField*>(&pf)) p->updateSnGrad();
}

bool extrapolatesHbyA(const volScalarField& p, label patchi) {
    return p.patchField(patchi).type() == "fixedFluxExtrapolatedPressure";
}

}  // namespace vela::fv
