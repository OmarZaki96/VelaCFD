// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/vibration_shell_patch_field.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/fa/kirchhoff_shell.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

PatchFieldSpec<scalar> shellSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    if (s.value.empty() && p.size > 0)
        throw std::runtime_error("patch " + p.name + " (vibrationShell): missing entry 'value'");
    const bool full = !s.refValue.empty() && !s.refGradient.empty() && !s.valueFraction.empty();
    if (!full) {
        s.refValue = s.value;
        s.refGradient.assign(1, scalar(0));
        s.valueFraction.assign(1, scalar(1));
    }
    return s;
}

}  // namespace

// The plate, written with the gas fields at write times.
struct VibrationShellPatchField::State : RegistryObject {
    std::unique_ptr<fa::KirchhoffShell> shell;
    std::shared_ptr<const io::Dictionary> dict;
    std::string where;
    double rho = 0;
    std::vector<label> local;  // per area face: the face's index in the patch
    void write(const std::string& timeDir, const std::string& timeName, int precision) const override {
        if (shell) shell->write(timeDir, timeName, precision);
    }
};

VibrationShellPatchField::VibrationShellPatchField(const FvContext& ctx, label patchi,
                                                   const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, shellSpec(ctx, patchi, spec), "vibrationShell"),
      s_(std::make_shared<State>()) {
    s_->dict = spec.dict;
    s_->where = "patch " + ctx.patches()[static_cast<std::size_t>(patchi)].name + " (vibrationShell)";
    if (!spec.dict) throw std::runtime_error(s_->where + ": no dictionary");
}

VibrationShellPatchField::~VibrationShellPatchField() = default;

// The plate is built at the first update, once the solver has registered
// the case directory and start time.
void VibrationShellPatchField::construct() {
    const FieldRegistry& reg = ctx_.registry();
    if (reg.dataDir().empty())
        io::refuse("vibrationShell", s_->where + ": this solver does not provide the case to the plate");
    // The volume mesh face centres of the patch (the area faces' centres
    // for sampled finite-area options).
    std::vector<Vec3> cf(static_cast<std::size_t>(size_));
    if (size_ > 0) mem::copyBackendToHost(cf.data(), ctx_.mesh().view().Cf + start_, cf.size() * sizeof(Vec3));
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
    const auto toFv = [&](label pf) -> label {
        if (fvFace.empty()) return pf;
        return pf >= 0 && static_cast<std::size_t>(pf) < fvFace.size() ? fvFace[static_cast<std::size_t>(pf)] : -1;
    };
    const std::vector<label> labels = fa::FaMesh::read(reg.dataDir()).faceLabels;
    std::vector<std::array<double, 3>> centres(labels.size());
    for (std::size_t i = 0; i < labels.size(); ++i) {
        const label f = toFv(labels[i]) - start_;
        if (f < 0 || f >= size_)
            io::refuse("vibrationShell",
                       s_->where + ": the finite-area mesh has faces outside this patch (plates over several patches)");
        const Vec3& c = cf[static_cast<std::size_t>(f)];
        centres[i] = {double(c.x), double(c.y), double(c.z)};
    }
    s_->shell = std::make_unique<fa::KirchhoffShell>(reg.dataDir(), reg.startTimeName(), *s_->dict, centres, s_->where);
    {
        // (processorN/constant, else the case's constant/, as OpenFOAM)
        std::string dir = reg.dataDir();
        if (!std::filesystem::exists(dir + "/constant/transportProperties")) dir = fa::caseRoot(dir);
        io::ParseOptions po;
        po.caseDir = dir;
        const io::Dictionary tp = io::readDictionary(dir + "/constant/transportProperties", po);
        s_->rho = fa::readDimensionedDouble(tp, "rho");
    }
    const fa::FaMesh& am = s_->shell->mesh();
    s_->local.resize(am.faceLabels.size());
    for (std::size_t i = 0; i < am.faceLabels.size(); ++i) {
        const label f = toFv(am.faceLabels[i]) - start_;
        if (f < 0 || f >= size_)
            io::refuse("vibrationShell",
                       s_->where + ": the finite-area mesh has faces outside this patch (plates over several patches)");
        s_->local[i] = f;
    }
    const_cast<FieldRegistry&>(reg).storeObject("vibrationShell:" + ctx_.patches()[patchi_].name, s_);
}

void VibrationShellPatchField::updateCoeffs(const PatchUpdateArgs&) {
    const FieldRegistry& reg = ctx_.registry();
    if (!s_->shell) construct();
    s_->shell->evolve(reg.time(), reg.timeIndex(), reg.deltaT(), reg.deltaT0(), std::cout);
    const std::size_t n = static_cast<std::size_t>(size_);
    std::vector<scalar> g(n, scalar(0));
    const std::vector<double>& a = s_->shell->acceleration();
    for (std::size_t i = 0; i < s_->local.size(); ++i) g[static_cast<std::size_t>(s_->local[i])] = scalar(a[i]);
    for (scalar& v : g) v *= scalar(s_->rho);
    refGrad().assign(g);
    refValue().assign(std::vector<scalar>(n, scalar(0)));
    valueFraction().assign(std::vector<scalar>(n, scalar(0)));
}

}  // namespace vela::fv
