// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's sorption conditions (speciesSorption on a mass fraction,
// enthalpySorption on the temperature) and the patchCellsSource fvOption,
// which puts their sources on the patches' face cells (the
// rhoReactingFoam groundAbsorption tutorial).
#include <algorithm>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::fv {

namespace {

const std::string& patchName(const FvContext& ctx, label patchi) { return ctx.patches()[patchi].name; }

const io::Dictionary* needDict(const FvContext& ctx, label patchi, const std::shared_ptr<const io::Dictionary>& d,
                               const std::string& type) {
    if (!d) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs its dictionary entries");
    return d.get();
}

std::string word(const io::Dictionary& d, const char* key, const char* deflt) {
    return d.found(key) ? d.get<std::string>(key) : std::string(deflt);
}

scalar nonNegative(const io::Dictionary& d, const char* key) {
    const double v = d.get<double>(key);
    if (!(v >= 0)) throw std::runtime_error(d.path() + "/" + key + ": must be >= 0");
    return static_cast<scalar>(v);
}

// The per-face list `key` of the condition's dictionary (written state),
// else zeros (OpenFOAM LAZY_READ).
std::vector<scalar> lazyList(const io::Dictionary& d, const char* key, label n) {
    if (!d.found(key)) return std::vector<scalar>(static_cast<std::size_t>(n), scalar(0));
    std::vector<scalar> v = readPatchValues<scalar>(d, key, n);
    if (v.size() == 1) v.assign(static_cast<std::size_t>(n), v[0]);
    return v;
}

std::string listEntry(const std::vector<scalar>& v) {
    char buf[40];
    // (OpenFOAM writes a field of equal values as uniform.)
    if (!v.empty() && std::all_of(v.begin(), v.end(), [&](scalar x) { return x == v[0]; })) {
        std::snprintf(buf, sizeof buf, "uniform %.17g", static_cast<double>(v[0]));
        return buf;
    }
    std::string s = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    for (std::size_t i = 0; i < v.size(); ++i) {
        std::snprintf(buf, sizeof buf, "%s%.17g", i ? " " : "", static_cast<double>(v[i]));
        s += buf;
    }
    return s + ")";
}

const FieldRegistry::SpecieThermo& specieThermo(const FvContext& ctx, label patchi, const char* type) {
    const FieldRegistry::SpecieThermo& st = ctx.registry().specieThermo();
    if (!st.index)
        io::refuse(type, "patch " + patchName(ctx, patchi) + ": " + type +
                             " needs a multi-component mixture (rhoReactionThermo)");
    return st;
}

}  // namespace

// ------------------------------------------------------- speciesSorption
namespace {

// The name of the written adsorbed-mass field (renamed in v2606).
std::string adsorbedMassName(const std::string& Y) {
    return (io::esiVersion() >= 2606 ? "adsorbedMass" : "absorbedMass") + Y;
}

// absorbedMass<Y> (mol/kg): zero, the adsorbed mass on the sorption patches,
// written with the fields (OpenFOAM's AUTO_WRITE field of the condition).
class AbsorbedMassField final : public RegistryObject {
public:
    AbsorbedMassField(const FvContext& ctx, std::string name) : ctx_(ctx), name_(std::move(name)) {}
    void appendFieldData(std::vector<io::FieldData>& out) const override {
        if (patches_.empty()) return;
        std::vector<scalar> cells(static_cast<std::size_t>(ctx_.nCells()), scalar(0));
        std::vector<scalar> boundary(static_cast<std::size_t>(ctx_.nFaces() - ctx_.nInternalFaces()), scalar(0));
        for (const SpeciesSorptionPatchField* p : patches_) {
            const std::vector<scalar> m = p->mass().toHost();
            for (std::size_t i = 0; i < m.size(); ++i)
                boundary[static_cast<std::size_t>(p->boundaryStart()) + i] = m[i];
        }
        io::DimensionSet dims;
        dims.exponents = {-1, 0, 0, 0, 1, 0, 0};
        out.push_back(solvers::cellFieldData(ctx_, name_, dims, cells, boundary));
    }
    std::vector<const SpeciesSorptionPatchField*> patches_;

private:
    const FvContext& ctx_;
    std::string name_;
};

// The face cells of patch faces start .. start + n (a free function: nvcc
// takes no extended __device__ lambda in a constructor).
void faceCellsOf(const FvContext& ctx, label start, label n, label* fc) {
    const auto m = ctx.mesh().view();
    parallel_for(n, VELA_LAMBDA(label i) { fc[i] = m.owner[start + i]; });
}

}  // namespace

SpeciesSorptionPatchField::~SpeciesSorptionPatchField() {
    if (auto o = std::dynamic_pointer_cast<AbsorbedMassField>(ctx_.registry().object(adsorbedMassName(fieldName_)))) {
        auto& v = o->patches_;
        v.erase(std::remove(v.begin(), v.end(), this), v.end());
    }
}

SpeciesSorptionPatchField::SpeciesSorptionPatchField(const FvContext& ctx, label patchi,
                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::zeroGradient, spec, "speciesSorption") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "speciesSorption");
    fieldName_ = spec.fieldName;
    const std::string eq = d.get<std::string>("equilibriumModel");
    if (eq != "Langmuir") throw std::runtime_error(d.path() + "/equilibriumModel: " + eq + " (Langmuir)");
    const std::string kin = d.get<std::string>("kinematicModel");
    if (kin != "PseudoFirstOrder")
        throw std::runtime_error(d.path() + "/kinematicModel: " + kin + " (PseudoFirstOrder)");
    std::vector<scalar> h = readPatchValues<scalar>(d, "thickness", size_);
    if (h.size() == 1) h.assign(static_cast<std::size_t>(size_), h[0]);
    thickness_.assign(h);
    // v2606: allowDesorption no keeps the rate from going negative.
    if (io::esiVersion() >= 2606) allowDesorption_ = d.getOrDefault<bool>("allowDesorption", true);
    kabs_ = nonNegative(d, "kabs");
    kl_ = nonNegative(d, "kl");
    max_ = nonNegative(d, "max");
    rhoS_ = static_cast<scalar>(d.get<double>("rhoS"));
    pName_ = word(d, "p", "p");
    // OpenFOAM v2606: allowDesorption false keeps the rate non-negative.
    if (io::esiVersion() >= 2606 && !io::foundationDialect())
        allowDesorption_ = d.getOrDefault<bool>("allowDesorption", true);
    dfldp_.assign(lazyList(d, "dfldp", size_));
    mass_.assign(lazyList(d, "mass", size_));
    cells_ = Array<label>(static_cast<std::size_t>(size_));
    faceCellsOf(ctx, start_, size_, cells_.data());
    FieldRegistry& reg = ctx.registry();
    const std::string on = adsorbedMassName(fieldName_);
    auto o = std::dynamic_pointer_cast<AbsorbedMassField>(reg.object(on));
    if (!o) {
        o = std::make_shared<AbsorbedMassField>(ctx, on);
        reg.storeObject(on, o);
    }
    o->patches_.push_back(this);
}

void SpeciesSorptionPatchField::update(const scalar* internal) const {
    if (updated_) return;
    // (Evaluations while the thermo builds its mass fractions, before it
    // publishes the mixture: OpenFOAM does not evaluate there.)
    const FieldRegistry& reg = ctx_.registry();
    if (!reg.specieThermo().index) return;
    updated_ = true;
    if (size_ == 0 || !internal) return;
    const FieldRegistry::SpecieThermo& st = specieThermo(ctx_, patchi_, "speciesSorption");
    const label k = st.index(fieldName_);
    if (k < 0)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": speciesSorption on " + fieldName_ +
                                 ", which is not a specie of the mixture");
    const VolField<scalar>* p = reg.scalarField(pName_);
    if (!p) throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": speciesSorption did not find " + pName_);
    Array<scalar> W(static_cast<std::size_t>(size_));
    st.cellW(size_, cells_.data(), W.data());
    const scalar Wi = st.W(k);
    const scalar* pb = p->boundary().data() + bstart_;
    const label* fc = cells_.data();
    const scalar* Wc = W.data();
    scalar* dfl = dfldp_.data();
    scalar* ms = mass_.data();
    const scalar kl = kl_, mx = max_, kabs = kabs_, dt = static_cast<scalar>(ctx_.registry().deltaT());
    const bool desorb = allowDesorption_;
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            // X = W Y_i/W_i at the face cell (OpenFOAM: W*Y[i]/Wi).
            const scalar X = Wc[i] * internal[fc[i]] / Wi;
            const scalar a = kl * X * pb[i];
            const scalar cEq = mx * (a / (1 + a));
            const scalar rate = kabs * (cEq - ms[i]);
            dfl[i] = desorb || rate > 0 ? rate : scalar(0);
            const scalar m = ms[i] + dfl[i] * dt;
            ms[i] = m > 0 ? m : scalar(0);
        });
}

void SpeciesSorptionPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    update(static_cast<const scalar*>(args.internal));
    MixedPatchField<scalar>::updateCoeffs(args);
}

void SpeciesSorptionPatchField::evaluate(const scalar* internal, scalar* boundary) const {
    // OpenFOAM's fvPatchField::evaluate updates first unless updated.
    update(internal);
    updated_ = false;
    MixedPatchField<scalar>::evaluate(internal, boundary);
}

Array<scalar> SpeciesSorptionPatchField::patchSource() const {
    Array<scalar> out(static_cast<std::size_t>(size_));
    if (size_ == 0) return out;
    const FieldRegistry::SpecieThermo& st = specieThermo(ctx_, patchi_, "speciesSorption");
    const scalar Wi = st.W(st.index(fieldName_));
    const auto m = ctx_.mesh().view();
    const label start = start_;
    const label* fc = cells_.data();
    const scalar* h = thickness_.data();
    const scalar* dfl = dfldp_.data();
    const scalar rhoS = rhoS_;
    scalar* o = out.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            // -dfldp mass Wi 1e-3/V, mass = thickness magSf rhoS
            const scalar solid = h[i] * m.magSf[start + i] * rhoS;
            o[i] = -dfl[i] * solid * Wi * scalar(1e-3) / m.V[fc[i]];
        });
    return out;
}

std::vector<std::pair<std::string, std::string>> SpeciesSorptionPatchField::stateEntries() const {
    return {{"dfldp", listEntry(dfldp_.toHost())}, {"mass", listEntry(mass_.toHost())}};
}

// ------------------------------------------------------ enthalpySorption
EnthalpySorptionPatchField::EnthalpySorptionPatchField(const FvContext& ctx, label patchi,
                                                       const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::zeroGradient, spec, "enthalpySorption") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "enthalpySorption");
    const std::string model = d.get<std::string>("enthalpyModel");
    if (model != "estimated" && model != "calculated")
        throw std::runtime_error(d.path() + "/enthalpyModel: " + model + " (estimated, calculated)");
    calculated_ = model == "calculated";
    includeHs_ = d.getOrDefault<bool>("includeHs", true);
    C_ = d.found("C") ? nonNegative(d, "C") : scalar(0);
    Hvap_ = d.found("Hvap") ? nonNegative(d, "Hvap") : scalar(0);
    speciesName_ = d.get<std::string>("species");
    pName_ = word(d, "p", "p");
    TName_ = word(d, "T", "T");
    if (calculated_) table_ = Function1<scalar>::New("enthalpyTable", d);
    dhdt_ = lazyList(d, "dhdt", size_);
}

const SpeciesSorptionPatchField& EnthalpySorptionPatchField::specie() const {
    const FieldRegistry& reg = ctx_.registry();
    const VolField<scalar>* y = reg.scalarField(speciesName_);
    if (!y && reg.speciesFields() && reg.specieThermo().index) {
        const label k = reg.specieThermo().index(speciesName_);
        if (k >= 0) y = reg.speciesFields()()[static_cast<std::size_t>(k)];
    }
    const auto* bc = y ? dynamic_cast<const SpeciesSorptionPatchField*>(&y->patchField(patchi_)) : nullptr;
    if (!bc)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": enthalpySorption needs a speciesSorption " +
                                 speciesName_ + " on the patch");
    return *bc;
}

void EnthalpySorptionPatchField::update() const {
    if (size_ == 0) return;
    if (!calculated_) {
        dhdt_.assign(static_cast<std::size_t>(size_), -C_ * Hvap_);
        return;
    }
    const std::vector<scalar> m = specie().mass().toHost();
    for (label i = 0; i < size_; ++i)
        dhdt_[static_cast<std::size_t>(i)] = static_cast<scalar>(table_->value(m[static_cast<std::size_t>(i)]));
}

void EnthalpySorptionPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    update();
    MixedPatchField<scalar>::updateCoeffs(args);
}

Array<scalar> EnthalpySorptionPatchField::patchSource() const {
    // OpenFOAM updates dhdt when the temperature is evaluated, which the
    // energy equation does before its sources: from the current mass.
    update();
    Array<scalar> massb = specie().patchSource();
    Array<scalar> out(static_cast<std::size_t>(size_));
    if (size_ == 0) return out;
    const Array<scalar> dh(dhdt_);
    Array<scalar> hs;
    if (includeHs_) {
        const FieldRegistry& reg = ctx_.registry();
        const FieldRegistry::SpecieThermo& st = specieThermo(ctx_, patchi_, "enthalpySorption");
        const VolField<scalar>* p = reg.scalarField(pName_);
        const VolField<scalar>* T = reg.scalarField(TName_);
        if (!p || !T)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": enthalpySorption did not find " +
                                     (p ? TName_ : pName_));
        hs = Array<scalar>(static_cast<std::size_t>(size_));
        st.Hs(st.index(speciesName_), size_, p->boundary().data() + bstart_, T->boundary().data() + bstart_, hs.data());
    }
    const scalar* mb = massb.data();
    const scalar* d = dh.data();
    const scalar* h = includeHs_ ? hs.data() : nullptr;
    scalar* o = out.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            scalar v = d[i] * mb[i];
            if (h) v += h[i] * mb[i];
            o[i] = v;
        });
    return out;
}

std::vector<std::pair<std::string, std::string>> EnthalpySorptionPatchField::stateEntries() const {
    return {{"dhdt", listEntry(dhdt_)}};
}

// ------------------------------------------------------ patchCellsSource
namespace {

// The sources of the field's (the temperature's, for the energy)
// boundarySourcePatch conditions on their face cells, once per time step:
// eqn == su (assigned per face, the last face of a cell winning).
class PatchCellsSource final : public FvOption {
public:
    PatchCellsSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        int n = 0;
        std::string field;
        for (const char* k : {"U", "he", "species"}) {
            if (!c.found(k)) continue;
            const std::string f = c.get<std::string>(k);
            if (f == "none") continue;
            ++n;
            field = f;
            energy_ = std::string(k) == "he";
            if (std::string(k) == "U") io::refuse("fvOptions", name_ + ": patchCellsSource of U");
        }
        if (n != 1)
            throw std::runtime_error(c.path() +
                                     ": patchCellsSource must be specified for one field (U | he | species)");
        setFieldNames({field});
    }
    void addSup(const volScalarField&, fvScalarMatrix& eqn, label) override {
        const double t = host_.time();
        if (applied_ && t == time_) return;
        applied_ = true;
        time_ = t;
        const VolField<scalar>* psi = &eqn.psi();
        if (energy_) {
            if (!host_.thermo) io::refuse("fvOptions", name_ + ": patchCellsSource of the energy needs a thermo");
            psi = &host_.thermo->T();
        }
        const label nc = host_.ctx.nCells();
        std::vector<scalar> su(static_cast<std::size_t>(nc), scalar(0));
        const auto& owner = host_.polyMesh.owner;
        for (label pi = 0; pi < psi->nPatches(); ++pi) {
            const auto* bs = dynamic_cast<const BoundarySourcePatch*>(&psi->patchField(pi));
            if (!bs) continue;
            const std::vector<scalar> v = bs->patchSource().toHost();
            // Poly face numbering (the field's start() counts fv faces, which
            // come after the coupled ghosts in decomposed runs).
            const label start = host_.polyMesh.patches[static_cast<std::size_t>(pi)].start;
            for (std::size_t i = 0; i < v.size(); ++i) {
                const auto c = static_cast<std::size_t>(owner[static_cast<std::size_t>(start) + i]);
                su[c] = v[i];
            }
        }
        const Array<scalar> sud(su);
        const scalar* s = sud.data();
        const FvView view = eqn.context().view();
        scalar* src = eqn.source().data();
        parallel_for(nc, VELA_LAMBDA(label c) { src[c] += view.m.V[c] * s[c]; });
    }

private:
    bool energy_ = false, applied_ = false;
    double time_ = 0;
};

}  // namespace

std::unique_ptr<FvOption> makePatchCellsSourceOption(const std::string& name, const std::string& type,
                                                     const io::Dictionary& dict, const OptionsHost& host) {
    if (type != "patchCellsSource" || !io::v2412Dialect()) return nullptr;
    return std::make_unique<PatchCellsSource>(name, type, dict, host);
}

}  // namespace vela::fv
