// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/velocity_film_shell_patch_field.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/fa/kinematic_thin_film.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

// value required; refValue = value, refGradient 0, valueFraction 1 unless
// the mixed entries are all given (a restart).
PatchFieldSpec<Vec3> filmSpec(const FvContext& ctx, label patchi, PatchFieldSpec<Vec3> s) {
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    if (s.value.empty() && p.size > 0)
        throw std::runtime_error("patch " + p.name + " (velocityFilmShell): missing entry 'value'");
    const bool full = !s.refValue.empty() && !s.refGradient.empty() && !s.valueFraction.empty();
    if (!full) {
        s.refValue = s.value;
        s.refGradient.assign(1, Vec3{0, 0, 0});
        s.valueFraction.assign(1, scalar(1));
    }
    return s;
}

}  // namespace

// The film, written with the gas fields at write times.
struct VelocityFilmShellPatchField::State : RegistryObject {
    std::unique_ptr<fa::KinematicThinFilm> film;
    std::shared_ptr<const io::Dictionary> dict;
    std::string where;
    bool zeroWallVelocity = true;
    long long curTimeIndex = -1;
    std::vector<label> local;  // per area face: the face's index in the patch
    void write(const std::string& timeDir, const std::string& timeName, int precision) const override {
        if (film) film->write(timeDir, timeName, precision);
    }
};

VelocityFilmShellPatchField::VelocityFilmShellPatchField(const FvContext& ctx, label patchi,
                                                         const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::mixed, filmSpec(ctx, patchi, spec), "velocityFilmShell"),
      s_(std::make_shared<State>()) {
    s_->dict = spec.dict;
    s_->where = "patch " + ctx.patches()[static_cast<std::size_t>(patchi)].name + " (velocityFilmShell)";
    if (!spec.dict) throw std::runtime_error(s_->where + ": no dictionary");
    s_->zeroWallVelocity = spec.dict->getOrDefault<bool>("zeroWallVelocity", true);
    if (parallel::active()) io::refuse("velocityFilmShell", s_->where + ": decomposed runs");
}

VelocityFilmShellPatchField::~VelocityFilmShellPatchField() = default;

// The film is built at the first update, once the solver has registered
// the case directory and start time.
void VelocityFilmShellPatchField::construct() {
    const FieldRegistry& reg = ctx_.registry();
    if (reg.dataDir().empty())
        io::refuse("velocityFilmShell", s_->where + ": this solver does not provide the case to the film");
    s_->film = std::make_unique<fa::KinematicThinFilm>(reg.dataDir(), reg.startTimeName(), *s_->dict, s_->where);
    const fa::FaMesh& am = s_->film->mesh();
    s_->local.resize(am.faceLabels.size());
    for (std::size_t i = 0; i < am.faceLabels.size(); ++i) {
        const label f = am.faceLabels[i] - start_;
        if (f < 0 || f >= size_)
            io::refuse("velocityFilmShell",
                       s_->where + ": the finite-area mesh has faces outside this patch (films over several patches)");
        s_->local[i] = f;
    }
    const_cast<FieldRegistry&>(reg).storeObject("velocityFilmShell:" + ctx_.patches()[patchi_].name, s_);
}

fa::KinematicThinFilm& VelocityFilmShellPatchField::film() {
    if (!s_->film) construct();
    return *s_->film;
}

const std::vector<label>& VelocityFilmShellPatchField::areaPatchFaces() {
    if (!s_->film) construct();
    return s_->local;
}

void VelocityFilmShellPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (s_->curTimeIndex == reg.timeIndex()) return;
    if (!args.internal || !args.boundary) return;
    if (!s_->film) construct();
    const std::size_t n = static_cast<std::size_t>(size_);
    // -snGrad(U) on the patch from the current coefficients.
    std::vector<Vec3> sn(n);
    {
        Array<Vec3> out(ctx_.nBoundaryFaces());
        snGrad(static_cast<const Vec3*>(args.internal), out.data());
        if (n) mem::copyBackendToHost(sn.data(), out.data() + bstart_, n * sizeof(Vec3));
    }
    const std::size_t na = s_->local.size();
    std::vector<fa::P3> up(na);
    for (std::size_t i = 0; i < na; ++i) {
        const Vec3& v = sn[static_cast<std::size_t>(s_->local[i])];
        up[i] = fa::P3{-double(v.x), -double(v.y), -double(v.z)};
    }
    s_->film->evolve(up, reg.deltaT());
    // Patch values = film surface velocity (other faces keep theirs).
    Vec3* boundary = const_cast<Vec3*>(static_cast<const Vec3*>(args.boundary)) + bstart_;
    std::vector<Vec3> pv(n);
    if (n) mem::copyBackendToHost(pv.data(), boundary, n * sizeof(Vec3));
    const std::vector<fa::P3> us = s_->film->Us();
    for (std::size_t i = 0; i < na; ++i)
        pv[static_cast<std::size_t>(s_->local[i])] = Vec3{scalar(us[i][0]), scalar(us[i][1]), scalar(us[i][2])};
    if (n) mem::copyHostToBackend(boundary, pv.data(), n * sizeof(Vec3));
    refValue().assign(s_->zeroWallVelocity ? std::vector<Vec3>(n, Vec3{0, 0, 0}) : pv);
    refGrad().assign(std::vector<Vec3>(n, Vec3{0, 0, 0}));
    valueFraction().assign(std::vector<scalar>(n, scalar(1)));
    s_->curTimeIndex = reg.timeIndex();
}

}  // namespace vela::fv
