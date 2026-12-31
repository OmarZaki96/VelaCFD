// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's waveAlpha and waveVelocity (vela/fv/derived_patch_fields.hpp).
// The wave superposition is built once per case, on first use, from
// constant/waveProperties and constant/g; the patch values are computed on
// the host in double precision, as OpenFOAM 13 does, and uploaded.

#include <cstdint>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/foundation_waves.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/level_set13.hpp"
#include "vela/fv/wave13.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::fv {

namespace fs = std::filesystem;
namespace w13 = waves13;

namespace waves13 {

namespace {

struct State : RegistryObject {
    std::unique_ptr<WaveSuperposition> waves;
    const PolyMesh* mesh = nullptr;
    // The geometry of mesh: the FvMesh's own host copy while it is the same
    // (a static mesh, no coupled ghost faces), else computed here.
    const MeshGeometry* geoPtr = nullptr;
    MeshGeometry own;
    const FvMesh* fvMesh = nullptr;  // whose geometry geoPtr shares (else null)
    std::uint64_t sharedVersion = 0;
    const MeshGeometry& geo() const { return *geoPtr; }
    std::unique_ptr<WaveMesh> faces;  // faces only
    std::unique_ptr<WaveMesh> cells;  // with the tet decomposition
    std::vector<Vec3> points;         // the points geo was computed from
    std::uint64_t generation = 0;     // counts the point sets geo followed
};

const char* kKey = "waveSuperposition13";

// A moving mesh: the geometry and the points of the cut cells and faces
// follow the current points (the tet base points stay, as OpenFOAM keeps
// them on a move).
bool sameVec(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!(a[i].x == b[i].x && a[i].y == b[i].y && a[i].z == b[i].z)) return false;
    return true;
}

// The geometry now in s.own, used from here on (the wave meshes follow).
void useOwnGeometry(State& s) {
    s.fvMesh = nullptr;
    s.geoPtr = &s.own;
    if (s.faces) s.faces->geo = &s.own;
    if (s.cells) s.cells->geo = &s.own;
}

void followPoints(State& s, const PolyMesh& pm) {
    const std::vector<Vec3>& pts = pm.points;
    bool same = s.mesh == &pm && sameVec(s.points, pts);
    if (same && s.fvMesh && s.fvMesh->geometryVersion() != s.sharedVersion) {
        // The FvMesh's geometry changed while these points did not.
        s.own = computeGeometry(pm);
        useOwnGeometry(s);
    }
    if (same) return;
    ++s.generation;
    s.mesh = &pm;
    s.points = pts;
    s.own = computeGeometry(pm);
    useOwnGeometry(s);
    std::vector<P3> p(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) p[i] = toP(pts[i]);
    if (s.faces) s.faces->points = p;
    if (s.cells) s.cells->points = p;
}

State& state(const FvContext& ctx) {
    FieldRegistry& reg = ctx.registry();
    if (auto o = std::dynamic_pointer_cast<State>(reg.object(kKey))) {
        if (const PolyMesh* pm = reg.polyMesh()) followPoints(*o, *pm);
        return *o;
    }
    const PolyMesh* pm = reg.polyMesh();
    if (!pm) io::refuse("waveProperties", "this solver does not provide the mesh the OpenFOAM 13 wave models need");
    const std::string caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
    io::ParseOptions po;
    po.caseDir = caseDir;
    const fs::path file = fs::path(caseDir) / "constant" / "waveProperties";
    if (!fs::exists(file)) throw std::runtime_error("the OpenFOAM 13 wave models need constant/waveProperties");
    const io::Dictionary props = io::readDictionary(file.string(), po);
    const fs::path gp = fs::path(caseDir) / "constant" / "g";
    if (!fs::exists(gp)) throw std::runtime_error("the OpenFOAM 13 wave models need constant/g");
    const io::Dictionary gd = io::readDictionary(gp.string(), po);
    const Vec3 g = options_detail::readDimensionedVector(gd, "value");
    auto s = std::make_shared<State>();
    s->waves = std::make_unique<WaveSuperposition>(props, P3{double(g.x), double(g.y), double(g.z)}, std::cout, 6);
    s->mesh = pm;
    s->points = pm->points;
    s->own = computeGeometry(*pm);
    s->geoPtr = &s->own;
    // A static mesh's geometry is the FvMesh's host copy already: share it
    // where it is the same, rather than keep a second copy.
    const FvMesh& fm = ctx.mesh();
    if (fm.hostGeometryCurrent() && fm.nFaces() == pm->nFaces() && fm.nCells() == pm->nCells) {
        const MeshGeometry& g = fm.hostGeometry();
        if (sameVec(g.faceCentres, s->own.faceCentres) && sameVec(g.faceAreas, s->own.faceAreas) &&
            sameVec(g.cellCentres, s->own.cellCentres) && g.cellVolumes == s->own.cellVolumes) {
            s->own = MeshGeometry();
            s->geoPtr = &g;
            s->fvMesh = &fm;
            s->sharedVersion = fm.geometryVersion();
        }
    }
    s->faces = std::make_unique<WaveMesh>(*pm, s->geo(), false);
    reg.storeObject(kKey, s);
    return *s;
}

}  // namespace

const WaveSuperposition& superposition(const FvContext& ctx) { return *state(ctx).waves; }

std::vector<double> patchFraction(const FvContext& ctx, label patchi, double t, bool liquid) {
    State& s = state(ctx);
    const Patch& pp = s.mesh->patches.at(static_cast<std::size_t>(patchi));
    std::vector<P3> fc(static_cast<std::size_t>(pp.size));
    for (label i = 0; i < pp.size; ++i) fc[static_cast<std::size_t>(i)] = toP(s.geo().faceCentres[pp.start + i]);
    return faceFraction(*s.faces, pp, s.waves->height(t, fc), s.waves->height(t, s.faces->points), !liquid);
}

std::vector<P3> patchVelocity(const FvContext& ctx, label patchi, double t) {
    State& s = state(ctx);
    const Patch& pp = s.mesh->patches.at(static_cast<std::size_t>(patchi));
    std::vector<P3> fc(static_cast<std::size_t>(pp.size));
    for (label i = 0; i < pp.size; ++i) fc[static_cast<std::size_t>(i)] = toP(s.geo().faceCentres[pp.start + i]);
    const std::vector<P3>& pts = s.faces->points;
    return faceAverage(*s.faces, pp, s.waves->height(t, fc), s.waves->height(t, pts), s.waves->UGas(t, fc),
                       s.waves->UGas(t, pts), s.waves->ULiquid(t, fc), s.waves->ULiquid(t, pts));
}

namespace {
const WaveMesh& cellMesh(State& s) {
    if (!s.cells) s.cells = std::make_unique<WaveMesh>(*s.mesh, s.geo(), true);
    return *s.cells;
}
std::vector<P3> cellCentres(const State& s) {
    std::vector<P3> c(s.geo().cellCentres.size());
    for (std::size_t i = 0; i < c.size(); ++i) c[i] = toP(s.geo().cellCentres[i]);
    return c;
}
}  // namespace

std::uint64_t pointsGeneration(const FvContext& ctx) { return state(ctx).generation; }

CellWaves cellWaves(const FvContext& ctx, double t, const std::vector<label>& cells) {
    State& s = state(ctx);
    const WaveMesh& wm = cellMesh(s);
    // The waves at these cells' centres and at their points only.
    std::vector<P3> cc(cells.size());
    for (std::size_t i = 0; i < cells.size(); ++i) cc[i] = toP(s.geo().cellCentres[static_cast<std::size_t>(cells[i])]);
    std::vector<char> used(wm.points.size(), 0);
    for (label c : cells)
        wm.forTets(c, [&](label a, label b, label d) {
            used[static_cast<std::size_t>(a)] = used[static_cast<std::size_t>(b)] = used[static_cast<std::size_t>(d)] =
                1;
        });
    std::vector<label> pi;
    for (std::size_t p = 0; p < used.size(); ++p)
        if (used[p]) pi.push_back(static_cast<label>(p));
    std::vector<P3> pp(pi.size());
    for (std::size_t i = 0; i < pi.size(); ++i) pp[i] = wm.points[static_cast<std::size_t>(pi[i])];
    auto spread = [&](const auto& v) {
        std::vector<typename std::decay_t<decltype(v)>::value_type> out(wm.points.size());
        for (std::size_t i = 0; i < pi.size(); ++i) out[static_cast<std::size_t>(pi[i])] = v[i];
        return out;
    };
    const std::vector<double> hc = s.waves->height(t, cc), hp = spread(s.waves->height(t, pp));
    CellWaves w;
    w.alpha = cellFraction(wm, cells, hc, hp, false);
    w.U = cellAverage(wm, cells, hc, hp, s.waves->UGas(t, cc), spread(s.waves->UGas(t, pp)), s.waves->ULiquid(t, cc),
                      spread(s.waves->ULiquid(t, pp)));
    return w;
}

std::vector<double> cellFraction(const FvContext& ctx, double t) {
    State& s = state(ctx);
    const WaveMesh& wm = cellMesh(s);
    return cellFraction(wm, s.waves->height(t, cellCentres(s)), s.waves->height(t, wm.points), false);
}

std::vector<P3> cellVelocity(const FvContext& ctx, double t) {
    State& s = state(ctx);
    const WaveMesh& wm = cellMesh(s);
    const std::vector<P3> cc = cellCentres(s);
    const std::vector<P3>& pts = wm.points;
    return cellAverage(wm, s.waves->height(t, cc), s.waves->height(t, pts), s.waves->UGas(t, cc), s.waves->UGas(t, pts),
                       s.waves->ULiquid(t, cc), s.waves->ULiquid(t, pts));
}

}  // namespace waves13

namespace {

// OpenFOAM 14's waveAlpha and waveVelocity without a value entry start from the cell
// values (operator==(patchInternalField())); 13 refuses it (run setWaves).
template <class T>
bool valueFromCells14(const PatchFieldSpec<T>& spec, const char* type) {
    const std::string t(type);
    return spec.value.empty() && io::foundationVersion() >= 14 && (t == "waveVelocity" || t == "waveAlpha");
}

template <class T>
PatchFieldSpec<T> needValue13(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, const char* type) {
    if (valueFromCells14(spec, type)) {
        // A placeholder until the cell values are copied in on construction.
        PatchFieldSpec<T> s = spec;
        s.value.assign(1, T{});
        return s;
    }
    if (spec.value.empty() && ctx.patches()[patchi].size > 0)
        io::refuse(type, "patch " + ctx.patches()[patchi].name +
                             ": without a value entry (OpenFOAM 13 takes the cell values; run setWaves first)");
    return spec;
}

}  // namespace

template <class T>
Wave13PatchField<T>::Wave13PatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec,
                                      const char* typeName)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, needValue13(ctx, patchi, spec, typeName),
                         typeName),
      fromCells_(valueFromCells14(spec, typeName)) {
    if (spec.dict) {
        if constexpr (std::is_same_v<T, scalar>) liquid_ = spec.dict->template getOrDefault<bool>("liquid", true);
        phiName_ = spec.dict->template getOrDefault<std::string>("phi", "phi");
        // Older OpenFOAM's waveAlpha switch; OpenFOAM 13 does not read it.
        if (const io::Entry* e = spec.dict->findEntry("inletOutlet")) e->markUsed();
        // libs (libwaves.so) is the library OpenFOAM loads for this type.
        if (const io::Entry* e = spec.dict->findEntry("libs")) e->markUsed();
    }
    fillArray(outflow_, this->size_, scalar(0));
}

template <class T>
Wave13PatchField<T>::~Wave13PatchField() = default;

template <class T>
void Wave13PatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    if (this->size_ == 0) return;
    if (fromCells_) {
        // Construction (updateOnConstruction): the patch starts at its cell
        // values; the waves are computed at the first use.
        fromCells_ = false;
        if (args.internal) {
            const FvMeshView m = this->ctx_.mesh().view();
            const T* cells = static_cast<const T*>(args.internal);
            const label start = this->start_;
            T* r = this->refValue().data();
            parallel_for(this->size_, VELA_LAMBDA(label i) { r[i] = cells[m.owner[start + i]]; });
        }
        return;
    }
    const double t = this->ctx_.registry().time();
    // The values depend on the time and the points only: computed again
    // when either changed.
    const std::uint64_t gen = waves13::pointsGeneration(this->ctx_);
    if (!cached_ || t != cachedTime_ || gen != cachedGeneration_ || this->refValue().size() != this->size_) {
        updateValues(t);
        cached_ = true;
        cachedTime_ = t;
        cachedGeneration_ = gen;
    }
    if (args.phiBoundary || this->ctx_.registry().surfaceScalar(phiName_)) {
        const scalar* phi = this->patchFlux(args, phiName_);
        scalar* o = outflow_.data();
        parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = phi[i] >= 0 ? scalar(1) : scalar(0); });
    }
}

template <class T>
void Wave13PatchField<T>::updateValues(double t) {
    std::vector<T> v(static_cast<std::size_t>(this->size_));
    if constexpr (std::is_same_v<T, scalar>) {
        const std::vector<double> a = waves13::patchFraction(this->ctx_, this->patchi_, t, liquid_);
        for (std::size_t i = 0; i < v.size(); ++i) v[i] = static_cast<scalar>(a[i]);
    } else {
        const std::vector<waves13::P3> u = waves13::patchVelocity(this->ctx_, this->patchi_, t);
        for (std::size_t i = 0; i < v.size(); ++i)
            v[i] = Vec3{static_cast<scalar>(u[i].x), static_cast<scalar>(u[i].y), static_cast<scalar>(u[i].z)};
    }
    this->refValue().assign(v);
}

template <class T>
void Wave13PatchField<T>::valueInternalCoeffs(T* out) const {
    T* o = out + this->bstart_;
    const scalar* p = outflow_.data();
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            // Captured outside the constexpr-if (a CUDA device lambda rule).
            const scalar f = p[i];
            T& r = o[i];
            if constexpr (std::is_same_v<T, scalar>) {
                r = f;
            } else {
                r = Vec3{f, f, f};
            }
        });
}

template <class T>
void Wave13PatchField<T>::valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const {
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* o = out + this->bstart_;
    const T* b = boundary + this->bstart_;
    const scalar* p = outflow_.data();
    parallel_for(
        this->size_, VELA_LAMBDA(label i) {
            // (1 - pos0(phi))*value + pos0(phi)*(value - cell value)
            const T pif = internal[m.owner[start + i]];
            o[i] = (scalar(1) - p[i]) * b[i] + p[i] * (b[i] - pif);
        });
}

template class Wave13PatchField<scalar>;
template class Wave13PatchField<Vec3>;

}  // namespace vela::fv
