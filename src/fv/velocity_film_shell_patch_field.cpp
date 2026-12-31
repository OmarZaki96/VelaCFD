// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/velocity_film_shell_patch_field.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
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

// The velocityFilmShell patches of each region: (context, region) ->
// patch index -> patch field.
using ShellGroup = std::map<label, VelocityFilmShellPatchField*>;
std::map<std::pair<const FvContext*, std::string>, ShellGroup>& shellGroups() {
    static thread_local std::map<std::pair<const FvContext*, std::string>, ShellGroup> groups;
    return groups;
}

}  // namespace

// The film, written with the gas fields at write times.
struct VelocityFilmShellPatchField::State : RegistryObject {
    std::unique_ptr<fa::KinematicThinFilm> film;
    std::shared_ptr<const io::Dictionary> dict;
    std::string where, region;
    bool zeroWallVelocity = true;
    bool registered = true;  // the first patch's film of the region
    long long curTimeIndex = -1;
    std::vector<label> local;  // per area face: the face's index in this patch, or -1
    // per area face: its patch and its index there
    std::vector<label> facePatch, facePatchFace;
    void write(const std::string& timeDir, const std::string& timeName, int precision) const override {
        if (film && registered) film->write(timeDir, timeName, precision);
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
    s_->region = spec.dict->getOrDefault<std::string>("region", "");
    // The first such patch field of a patch stays its region's member: a
    // restart's old level (U_0, read for backward) builds another one, which
    // would otherwise replace it and, when dropped, leave the patch out.
    shellGroups()[{&ctx_, s_->region}].emplace(patchi_, this);
}

VelocityFilmShellPatchField::~VelocityFilmShellPatchField() {
    auto& groups = shellGroups();
    const auto g = groups.find({&ctx_, s_->region});
    if (g == groups.end()) return;
    const auto it = g->second.find(patchi_);
    if (it != g->second.end() && it->second == this) g->second.erase(it);
    if (g->second.empty()) groups.erase(g);
}

// The film is built at the first update, once the solver has registered
// the case directory and start time.
void VelocityFilmShellPatchField::construct() {
    const FieldRegistry& reg = ctx_.registry();
    if (reg.dataDir().empty())
        io::refuse("velocityFilmShell", s_->where + ": this solver does not provide the case to the film");
    s_->film = std::make_unique<fa::KinematicThinFilm>(reg.dataDir(), reg.startTimeName(), *s_->dict, s_->where);
    const fa::FaMesh& am = s_->film->mesh();
    const std::size_t na = am.faceLabels.size();
    s_->local.assign(na, -1);
    s_->facePatch.assign(na, -1);
    s_->facePatchFace.assign(na, -1);
    const ShellGroup& group = shellGroups()[{&ctx_, s_->region}];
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
        const label mf = fvFace.empty() ? pf
                         : (pf >= 0 && static_cast<std::size_t>(pf) < fvFace.size())
                             ? fvFace[static_cast<std::size_t>(pf)]
                             : -1;
        for (const auto& [pi, pf] : group) {
            const Patch& pp = ctx_.patches()[static_cast<std::size_t>(pi)];
            if (mf >= pp.start && mf < pp.start + pp.size) {
                s_->facePatch[i] = pi;
                s_->facePatchFace[i] = mf - pp.start;
            }
        }
        if (s_->facePatch[i] < 0)
            io::refuse("velocityFilmShell", s_->where +
                                                ": the finite-area mesh has faces on a patch that is not a "
                                                "velocityFilmShell of region " +
                                                s_->region);
        if (s_->facePatch[i] == patchi_) s_->local[i] = s_->facePatchFace[i];
    }
    s_->registered = group.empty() || group.begin()->first == patchi_;
    if (!s_->registered) s_->film->unlist();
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

bool VelocityFilmShellPatchField::registeredFilm() {
    if (!s_->film) construct();
    return s_->registered;
}

void VelocityFilmShellPatchField::evolveFilm(const Vec3* internal) {
    const FieldRegistry& reg = ctx_.registry();
    if (s_->curTimeIndex == reg.timeIndex()) return;
    if (!s_->film) construct();
    evolveFilmOnce(internal);
    s_->curTimeIndex = reg.timeIndex();
}

void VelocityFilmShellPatchField::evolveFilmOnce(const Vec3* internal) {
    const FieldRegistry& reg = ctx_.registry();
    // -snGrad(U) on the area mesh's patches from their current
    // coefficients (liquidFilmBase::Up).
    const std::size_t na = s_->local.size();
    std::vector<fa::P3> up(na);
    {
        const ShellGroup& group = shellGroups()[{&ctx_, s_->region}];
        Array<Vec3> out(ctx_.nBoundaryFaces());
        std::map<label, std::vector<Vec3>> sn;
        for (std::size_t i = 0; i < na; ++i) {
            const label pi = s_->facePatch[i];
            auto it = sn.find(pi);
            if (it == sn.end()) {
                const auto g = group.find(pi);
                if (g == group.end())
                    throw std::logic_error(s_->where + ": the film's patch " + std::to_string(pi) + " has gone");
                const Patch& pp = ctx_.patches()[static_cast<std::size_t>(pi)];
                std::vector<Vec3> v(static_cast<std::size_t>(pp.size));
                g->second->snGrad(internal, out.data());
                const label b = pp.start - ctx_.nInternalFaces();
                if (pp.size) mem::copyBackendToHost(v.data(), out.data() + b, v.size() * sizeof(Vec3));
                it = sn.emplace(pi, std::move(v)).first;
            }
            const Vec3& v = it->second[static_cast<std::size_t>(s_->facePatchFace[i])];
            up[i] = fa::P3{-double(v.x), -double(v.y), -double(v.z)};
        }
    }
    s_->film->evolve(up, reg.deltaT(), reg.time());
}

void VelocityFilmShellPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (s_->curTimeIndex == reg.timeIndex()) return;
    if (!args.internal || !args.boundary) return;
    if (!s_->film) construct();
    const std::size_t n = static_cast<std::size_t>(size_);
    evolveFilmOnce(static_cast<const Vec3*>(args.internal));
    // Patch values = film surface velocity (other faces keep theirs).
    Vec3* boundary = const_cast<Vec3*>(static_cast<const Vec3*>(args.boundary)) + bstart_;
    std::vector<Vec3> pv(n);
    if (n) mem::copyBackendToHost(pv.data(), boundary, n * sizeof(Vec3));
    const std::vector<fa::P3> us = s_->film->Us();
    const std::size_t na = s_->local.size();
    for (std::size_t i = 0; i < na; ++i)
        if (s_->local[i] >= 0)
            pv[static_cast<std::size_t>(s_->local[i])] = Vec3{scalar(us[i][0]), scalar(us[i][1]), scalar(us[i][2])};
    if (n) mem::copyHostToBackend(boundary, pv.data(), n * sizeof(Vec3));
    refValue().assign(s_->zeroWallVelocity ? std::vector<Vec3>(n, Vec3{0, 0, 0}) : pv);
    refGrad().assign(std::vector<Vec3>(n, Vec3{0, 0, 0}));
    valueFraction().assign(std::vector<scalar>(n, scalar(1)));
    s_->curTimeIndex = reg.timeIndex();
}

}  // namespace vela::fv
