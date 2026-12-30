// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/thermal_shell_patch_field.hpp"

#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/fa/thermal_shell.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

// fixedValue (v2412 thermalShell derives from fixedValue, so the energy
// is a fixedEnergy whose face values follow each update): value required;
// refValue = value, refGradient 0,
// valueFraction 1.
PatchFieldSpec<scalar> shellSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    if (s.value.empty() && p.size > 0)
        throw std::runtime_error("patch " + p.name + " (compressible::thermalShell): missing entry 'value'");
    s.refValue = s.value;
    s.refGradient.assign(1, scalar(0));
    s.valueFraction.assign(1, scalar(1));
    return s;
}

// The case's faOptions, shared by its shells (v2412's mesh-registered
// fa::options).
struct SharedOptions : RegistryObject {
    std::shared_ptr<fa::ThermalShellOptions> options;
};

}  // namespace

struct ThermalShellPatchField::State : RegistryObject {
    std::unique_ptr<fa::ThermalShell> shell;
    std::shared_ptr<const io::Dictionary> dict;
    std::string where;
    long long curTimeIndex = -1;
    // The inputs of the last evolve (v2412 evolves the shell at every
    // update of the patch, so again in each outer corrector).
    std::vector<double> lastT, lastKappaDelta, lastQr;
    // Per area face: owner cell, boundary-face index, and the index in
    // this patch (-1 for faces of other patches).
    std::vector<label> cell, bface, local;
    std::vector<double> deltaCoeffs;
    void write(const std::string& timeDir, const std::string& timeName, int precision) const override {
        if (shell) shell->write(timeDir, timeName, precision);
    }
};

ThermalShellPatchField::ThermalShellPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, shellSpec(ctx, patchi, spec), "compressible::thermalShell"),
      s_(std::make_shared<State>()) {
    s_->dict = spec.dict;
    s_->where = "patch " + ctx.patches()[static_cast<std::size_t>(patchi)].name + " (compressible::thermalShell)";
    if (!spec.dict) throw std::runtime_error(s_->where + ": no dictionary");
    // The gas temperature: v2412 `T` (required); v2606 `Tprimary` (old
    // name T), default T.
    std::string T;
    if (io::esiVersion() >= 2606)
        T = spec.dict->found("Tprimary") ? spec.dict->get<std::string>("Tprimary")
                                         : spec.dict->getOrDefault<std::string>("T", "T");
    else
        T = spec.dict->get<std::string>("T");
    if (T != "T") io::refuse("thermalShell", s_->where + ": gas temperature " + T + " (T only)");
}

ThermalShellPatchField::~ThermalShellPatchField() = default;

// The shell is built at the first update, once the solver has registered
// the case directory and start time.
void ThermalShellPatchField::construct() {
    FieldRegistry& reg = const_cast<FieldRegistry&>(ctx_.registry());
    if (reg.dataDir().empty())
        io::refuse("thermalShell", s_->where + ": this solver does not provide the case to the shell");
    if (!reg.boundaryKappaEff()) io::refuse("thermalShell", s_->where + ": needs a compressible thermophysical model");
    // One faOptions list per area mesh (v2606: faOptions.<area>).
    const std::string area = fa::ThermalShell::areaName(*s_->dict);
    const std::string optsKey = area.empty() ? std::string("faOptions") : "faOptions." + area;
    std::shared_ptr<SharedOptions> opts = std::dynamic_pointer_cast<SharedOptions>(reg.object(optsKey));
    if (!opts) {
        opts = std::make_shared<SharedOptions>();
        opts->options = fa::ThermalShell::readOptions(reg.dataDir(), area);
        reg.storeObject(optsKey, opts);
    }
    s_->shell =
        std::make_unique<fa::ThermalShell>(reg.dataDir(), reg.startTimeName(), *s_->dict, s_->where, opts->options);
    const fa::FaMesh& am = s_->shell->mesh();
    const std::size_t na = am.faceLabels.size();
    const label nInt = ctx_.nInternalFaces();
    s_->cell.resize(na);
    s_->bface.resize(na);
    s_->local.resize(na);
    s_->deltaCoeffs.resize(na);
    const FvMeshView m = ctx_.mesh().view();
    // The area mesh's face labels are polyMesh faces; in a decomposed run
    // the processor faces come before the boundary faces of this numbering.
    const std::vector<label>& polyFace = ctx_.mesh().polyFaces();
    std::vector<label> fvFace;
    if (!polyFace.empty()) {
        label np = 0;
        for (label pf : polyFace) np = std::max(np, pf + 1);
        fvFace.assign(static_cast<std::size_t>(np), -1);
        for (std::size_t f = 0; f < polyFace.size(); ++f) fvFace[static_cast<std::size_t>(polyFace[f])] = label(f);
    }
    for (std::size_t i = 0; i < na; ++i) {
        const label pf = am.faceLabels[i];
        const label f = fvFace.empty() ? pf
                        : (pf >= 0 && static_cast<std::size_t>(pf) < fvFace.size())
                            ? fvFace[static_cast<std::size_t>(pf)]
                            : -1;
        if (f < nInt || f >= ctx_.nFaces())
            throw std::runtime_error(s_->where + ": area face " + std::to_string(pf) + " is not a boundary face");
        mem::copyBackendToHost(&s_->cell[i], m.owner + f, sizeof(label));
        scalar dc;
        mem::copyBackendToHost(&dc, m.deltaCoeffs + f, sizeof(scalar));
        s_->deltaCoeffs[i] = dc;
        s_->bface[i] = f - nInt;
        s_->local[i] = (f >= start_ && f < start_ + size_) ? f - start_ : -1;
    }
    // v2412 registers only the first shell's fields (of each area mesh), so
    // only that one is written.
    const std::string writtenKey = "thermalShell:written" + (area.empty() ? std::string() : ":" + area);
    if (!reg.object(writtenKey)) reg.storeObject(writtenKey, s_);
}

void ThermalShellPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (!args.internal) return;
    // No evolve before the first time step (v2412 constructs the shell
    // without evolving it).
    if (reg.timeIndex() <= 0) return;
    if (!s_->shell) construct();
    const std::size_t na = s_->cell.size();
    fa::ThermalShell::Inputs in;
    in.deltaT = reg.deltaT();
    in.time = reg.time();
    in.timeIndex = reg.timeIndex();
    {
        std::vector<scalar> Tc(static_cast<std::size_t>(ctx_.nCells()));
        mem::copyBackendToHost(Tc.data(), args.internal, Tc.size() * sizeof(scalar));
        in.Tprimary.resize(na);
        for (std::size_t i = 0; i < na; ++i) in.Tprimary[i] = Tc[static_cast<std::size_t>(s_->cell[i])];
    }
    {
        const Array<scalar> ke = reg.boundaryKappaEff()();
        std::vector<scalar> k(ke.size());
        if (!k.empty()) mem::copyBackendToHost(k.data(), ke.data(), k.size() * sizeof(scalar));
        in.kappaDelta.resize(na);
        for (std::size_t i = 0; i < na; ++i)
            in.kappaDelta[i] = double(k[static_cast<std::size_t>(s_->bface[i])]) * s_->deltaCoeffs[i];
    }
    if (!s_->shell->qrName().empty()) {
        const VolField<scalar>* qr = reg.scalarField(s_->shell->qrName());
        if (!qr)
            io::refuse("thermalShell",
                       s_->where + ": qr " + s_->shell->qrName() + " (no such field; a radiation model provides qr)");
        std::vector<scalar> q(qr->boundary().size());
        if (!q.empty()) mem::copyBackendToHost(q.data(), qr->boundary().data(), q.size() * sizeof(scalar));
        in.qr.resize(na);
        for (std::size_t i = 0; i < na; ++i) in.qr[i] = q[static_cast<std::size_t>(s_->bface[i])];
    }
    // thermalShellFvPatchScalarField::updateCoeffs evolves the shell each
    // time the patch is updated: again whenever the fluid next to it, its
    // kappa or qr changed since the last evolve (an update with the same
    // inputs gives the same shell temperature).
    if (s_->curTimeIndex == reg.timeIndex() && in.Tprimary == s_->lastT && in.kappaDelta == s_->lastKappaDelta &&
        in.qr == s_->lastQr)
        return;
    s_->lastT = in.Tprimary;
    s_->lastKappaDelta = in.kappaDelta;
    s_->lastQr = in.qr;
    s_->shell->evolve(in);
    // Patch values = shell temperature of this patch's faces.
    const std::size_t n = static_cast<std::size_t>(size_);
    std::vector<scalar> rv(n);
    if (n) mem::copyBackendToHost(rv.data(), refValue().data(), n * sizeof(scalar));
    const std::vector<double>& Ts = s_->shell->T();
    for (std::size_t i = 0; i < na; ++i)
        if (s_->local[i] >= 0) rv[static_cast<std::size_t>(s_->local[i])] = scalar(Ts[i]);
    refValue().assign(rv);
    s_->curTimeIndex = reg.timeIndex();
}

}  // namespace vela::fv
