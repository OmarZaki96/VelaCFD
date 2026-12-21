// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/mapped_mixed_field_patch_field.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

template <class T>
struct MappedMixedFieldPatchField<T>::State {
    std::string where, fieldName, sampleWorld, samplePatch;
    int peer = -1;  // global rank of the neighbour world's process
    int tag = 0;    // this coupling's message tag (the same on both sides)
    bool connected = false;
    // AMI weights onto this patch's faces (CSR over the neighbour faces).
    std::vector<label> offsets, faces;
    std::vector<double> weights;
    std::vector<scalar> myDelta;  // this patch's deltaCoeffs (static mesh)
    Array<T> nbrValue;            // interpolated neighbour values (device)
    Array<scalar> fraction;       // valueFraction (device)
};

namespace {

// Owner-cell values of the faces start .. start+n-1 (OpenFOAM's
// patchInternalField).
template <class T>
void gatherPatchInternal(const FvMeshView m, label start, label n, const T* internal, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = internal[m.owner[start + i]]; });
}

// Message tag of a coupling: the same on both sides whichever side hashes
// it (FNV-1a of the sorted world:patch pair and the field name), inside the
// guaranteed MPI tag range and above the processor-halo and mapped tags.
int couplingTag(const std::string& a, const std::string& b, const std::string& field) {
    const std::string key = std::min(a, b) + "|" + std::max(a, b) + "|" + field;
    std::uint32_t h = 2166136261u;
    for (unsigned char c : key) h = (h ^ c) * 16777619u;
    return 21000 + static_cast<int>(h % 11000u);
}

// Patch description sent to the neighbour world: face count, then per face
// the number of points and the points (x y z).
std::vector<double> packPatch(const PolyMesh& mesh, const Patch& p) {
    std::vector<double> out{static_cast<double>(p.size)};
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        const label n = mesh.faceSize(f);
        out.push_back(static_cast<double>(n));
        const label* v = mesh.face(f);
        for (label k = 0; k < n; ++k) {
            const Vec3& x = mesh.points[static_cast<std::size_t>(v[k])];
            out.insert(out.end(), {double(x.x), double(x.y), double(x.z)});
        }
    }
    return out;
}

std::vector<std::vector<Vec3>> unpackPatch(const std::vector<double>& in, const std::string& where) {
    std::vector<std::vector<Vec3>> faces;
    if (in.empty()) throw std::runtime_error(where + ": empty patch description from the sample world");
    const auto nf = static_cast<std::size_t>(in[0]);
    std::size_t at = 1;
    for (std::size_t i = 0; i < nf; ++i) {
        if (at >= in.size()) throw std::runtime_error(where + ": truncated patch description from the sample world");
        const auto n = static_cast<std::size_t>(in[at++]);
        std::vector<Vec3> pts;
        for (std::size_t k = 0; k < n; ++k, at += 3)
            pts.push_back(Vec3{scalar(in[at]), scalar(in[at + 1]), scalar(in[at + 2])});
        faces.push_back(std::move(pts));
    }
    return faces;
}

Vec3 polygonCentre(const std::vector<Vec3>& p) {
    Vec3 c{0, 0, 0};
    for (const Vec3& x : p) c += x;
    return c / scalar(p.size());
}

Vec3 polygonArea(const std::vector<Vec3>& p) {
    Vec3 s{0, 0, 0};
    const Vec3 c = polygonCentre(p);
    for (std::size_t k = 0; k < p.size(); ++k) s += 0.5 * cross(p[k] - c, p[(k + 1) % p.size()] - c);
    return s;
}

scalar boxGap(const std::vector<Vec3>& a, const std::vector<Vec3>& b) {
    Vec3 alo = a[0], ahi = a[0], blo = b[0], bhi = b[0];
    for (const Vec3& x : a) {
        alo = Vec3{std::min(alo.x, x.x), std::min(alo.y, x.y), std::min(alo.z, x.z)};
        ahi = Vec3{std::max(ahi.x, x.x), std::max(ahi.y, x.y), std::max(ahi.z, x.z)};
    }
    for (const Vec3& x : b) {
        blo = Vec3{std::min(blo.x, x.x), std::min(blo.y, x.y), std::min(blo.z, x.z)};
        bhi = Vec3{std::max(bhi.x, x.x), std::max(bhi.y, x.y), std::max(bhi.z, x.z)};
    }
    const scalar gx = std::max(blo.x - ahi.x, alo.x - bhi.x);
    const scalar gy = std::max(blo.y - ahi.y, alo.y - bhi.y);
    const scalar gz = std::max(blo.z - ahi.z, alo.z - bhi.z);
    return std::max(gx, std::max(gy, gz));
}

// The spec with value and the mixed entries, all required (as v2412).
template <class T>
PatchFieldSpec<T> readMixedSpec(const FvContext& ctx, label patchi, PatchFieldSpec<T> s) {
    const label n = ctx.patches()[static_cast<std::size_t>(patchi)].size;
    if (!s.dict) return s;
    const io::Dictionary& d = *s.dict;
    for (const char* k : {"value", "refValue", "refGradient", "valueFraction"}) {
        if (!d.found(k)) {
            throw std::runtime_error("patch " + ctx.patches()[static_cast<std::size_t>(patchi)].name +
                                     " (mappedMixedField): missing entry '" + k + "'");
        }
    }
    if (s.value.empty()) s.value = readPatchValues<T>(d, "value", n);
    if (s.refValue.empty()) s.refValue = readPatchValues<T>(d, "refValue", n);
    if (s.refGradient.empty()) s.refGradient = readPatchValues<T>(d, "refGradient", n);
    if (s.valueFraction.empty()) s.valueFraction = readPatchValues<scalar>(d, "valueFraction", n);
    return s;
}

template <class T>
void setMixedCoeffs(label n, const T* nbr, const scalar* fraction, T* rv, T* rg, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            rv[i] = nbr[i];
            rg[i] = FieldTraits<T>::uniform(0);
            vf[i] = fraction[i];
        });
}

}  // namespace

template <class T>
MappedMixedFieldPatchField<T>::MappedMixedFieldPatchField(const FvContext& ctx, label patchi,
                                                          const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::mixed, readMixedSpec(ctx, patchi, spec),
                         "mappedMixedField"),
      s_(std::make_unique<State>()) {
    State& s = *s_;
    const std::string patch = ctx.patches()[static_cast<std::size_t>(patchi)].name;
    s.fieldName = spec.fieldName;
    s.where = "patch " + patch + " (mappedMixedField)";
    if (!spec.dict) throw std::runtime_error(s.where + ": needs its boundaryField entry");
    const io::Dictionary& d = *spec.dict;
    const std::string mode = d.getOrDefault<std::string>("sampleMode", "nearestPatchFace");
    s.sampleWorld = d.getOrDefault<std::string>("sampleWorld", "");
    const std::string region = d.getOrDefault<std::string>("sampleRegion", "region0");
    s.samplePatch = d.getOrDefault<std::string>("samplePatch", "");
    const std::string weightField = d.getOrDefault<std::string>("weightField", "");
    const std::string offsetMode = d.getOrDefault<std::string>("offsetMode", "uniform");
    const Vec3 offset = d.found("offset") ? d.get<Vec3>("offset") : Vec3{0, 0, 0};
    const bool database = d.getOrDefault<bool>("sampleDatabase", false);
    for (const char* k : {"value", "refValue", "refGradient", "valueFraction", "AMIMethod",
                          "restartUncoveredSourceFace", "requireMatch", "lowWeightCorrection"})
        (void)d.findEntry(k);
    if (s.sampleWorld.empty() || s.sampleWorld == parallel::worldName()) {
        io::refuse("mappedMixedField",
                   s.where + ": only coupling to another world (sampleWorld, run with -world) is supported");
    }
    if (!parallel::multiWorld()) {
        io::refuse("mappedMixedField", s.where + ": sampleWorld " + s.sampleWorld +
                                           " needs a multi-world run (mpirun -app, each case with -world <name>)");
    }
    if (parallel::active()) {
        io::refuse("mappedMixedField", s.where + ": decomposed worlds (-world with -parallel) are not supported");
    }
    if (mode != "nearestPatchFaceAMI") {
        io::refuse("mappedMixedField", s.where + ": sampleMode " + mode + " (nearestPatchFaceAMI is supported)");
    }
    if (region != "region0") io::refuse("mappedMixedField", s.where + ": sampleRegion " + region + " (region0 only)");
    if (s.samplePatch.empty()) throw std::runtime_error(s.where + ": samplePatch is needed");
    if (!weightField.empty()) io::refuse("mappedMixedField", s.where + ": weightField is not supported");
    if (offsetMode != "uniform" || offset.x != 0 || offset.y != 0 || offset.z != 0) {
        io::refuse("mappedMixedField", s.where + ": a non-zero offset is not supported");
    }
    if (database) {
        io::refuse("mappedMixedField", s.where + ": sampleDatabase (exchange through syncObjects) is not supported");
    }
    s.peer = parallel::worldLeader(s.sampleWorld);
    if (s.peer < 0) {
        throw std::runtime_error(s.where + ": no process of world " + s.sampleWorld + " was started");
    }
    s.tag = couplingTag(parallel::worldName() + ":" + patch, s.sampleWorld + ":" + s.samplePatch, s.fieldName);
    s.nbrValue = Array<T>(static_cast<std::size_t>(this->size_));
    s.fraction = Array<scalar>(static_cast<std::size_t>(this->size_));
}

template <class T>
MappedMixedFieldPatchField<T>::~MappedMixedFieldPatchField() = default;

// The first update: the two sides swap their patch faces and each computes
// the face-area-weighted AMI weights of the neighbour faces onto its own
// faces (OpenFOAM faceAreaWeightAMI, weights normalised by their sum).
template <class T>
void MappedMixedFieldPatchField<T>::connect() {
    State& s = *s_;
    const PolyMesh* mesh = this->ctx_.registry().polyMesh();
    if (!mesh) throw std::runtime_error(s.where + ": this solver does not provide the patch geometry");
    const Patch& p = mesh->patches[static_cast<std::size_t>(this->patchi_)];
    // Both sides name their own patch and expect the other's.
    std::vector<double> mine = packPatch(*mesh, p);
    const std::vector<double> theirs = parallel::interWorldSwap(s.peer, s.tag, mine);
    const std::vector<std::vector<Vec3>> nbr = unpackPatch(theirs, s.where);
    s.offsets.assign(1, 0);
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        std::vector<Vec3> poly;
        for (label k = 0; k < mesh->faceSize(f); ++k) poly.push_back(mesh->points[mesh->face(f)[k]]);
        const Vec3 o = polygonCentre(poly);
        const Vec3 a = polygonArea(poly);
        const Vec3 n = a / mag(a);
        const scalar tol = 1e-6 * std::sqrt(mag(a));
        double sum = 0;
        const std::size_t first = s.weights.size();
        for (std::size_t j = 0; j < nbr.size(); ++j) {
            if (boxGap(poly, nbr[j]) > tol) continue;
            const double w = polygonOverlapArea(poly, nbr[j], o, n);
            if (w <= 0) continue;
            s.faces.push_back(static_cast<label>(j));
            s.weights.push_back(w);
            sum += w;
        }
        if (sum <= 0) {
            throw std::runtime_error(s.where + ": face " + std::to_string(i) + " does not overlap patch " +
                                     s.samplePatch + " of world " + s.sampleWorld);
        }
        for (std::size_t k = first; k < s.weights.size(); ++k) s.weights[k] /= sum;
        s.offsets.push_back(static_cast<label>(s.faces.size()));
    }
    s.myDelta.resize(static_cast<std::size_t>(this->size_));
    if (this->size_ > 0) {
        mem::copyBackendToHost(s.myDelta.data(), this->ctx_.mesh().view().deltaCoeffs + this->start_,
                               static_cast<std::size_t>(this->size_) * sizeof(scalar));
    }
    s.connected = true;
}

template <class T>
void MappedMixedFieldPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    State& s = *s_;
    if (!args.internal) {
        this->clearUpdated();
        return;
    }
    if (!s.connected) connect();
    const label n = this->size_;
    constexpr int NC = FieldTraits<T>::nComponents;
    // This side's patch-internal values and deltaCoeffs, swapped with the
    // neighbour's (one message: NC values then the delta per face).
    Array<T> mineDev(static_cast<std::size_t>(n));
    if (n > 0) {
        gatherPatchInternal(this->ctx_.mesh().view(), this->start_, n, static_cast<const T*>(args.internal),
                            mineDev.data());
    }
    const std::vector<T> mine = mineDev.toHost();
    std::vector<double> send;
    send.reserve(static_cast<std::size_t>(n) * (NC + 1));
    for (label i = 0; i < n; ++i) {
        const scalar* c = reinterpret_cast<const scalar*>(&mine[static_cast<std::size_t>(i)]);
        for (int k = 0; k < NC; ++k) send.push_back(double(c[k]));
        send.push_back(double(s.myDelta[static_cast<std::size_t>(i)]));
    }
    const std::vector<double> recv = parallel::interWorldSwap(s.peer, s.tag, send);
    const std::size_t nn = recv.size() / (NC + 1);
    std::vector<T> value(static_cast<std::size_t>(n));
    std::vector<scalar> fraction(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        double v[NC] = {};
        double nbrDelta = 0;
        for (label k = s.offsets[i]; k < s.offsets[i + 1]; ++k) {
            const auto j = static_cast<std::size_t>(s.faces[static_cast<std::size_t>(k)]);
            if (j >= nn) throw std::runtime_error(s.where + ": the sample world's patch changed size");
            const double w = s.weights[static_cast<std::size_t>(k)];
            for (int c = 0; c < NC; ++c) v[c] += w * recv[j * (NC + 1) + static_cast<std::size_t>(c)];
            nbrDelta += w * recv[j * (NC + 1) + NC];
        }
        scalar* out = reinterpret_cast<scalar*>(&value[static_cast<std::size_t>(i)]);
        for (int c = 0; c < NC; ++c) out[c] = scalar(v[c]);
        const double my = double(s.myDelta[static_cast<std::size_t>(i)]);
        fraction[static_cast<std::size_t>(i)] = scalar(nbrDelta / (nbrDelta + my));
    }
    if (n > 0) {
        mem::copyHostToBackend(s.nbrValue.data(), value.data(), value.size() * sizeof(T));
        mem::copyHostToBackend(s.fraction.data(), fraction.data(), fraction.size() * sizeof(scalar));
        setMixedCoeffs(n, static_cast<const T*>(s.nbrValue.data()), static_cast<const scalar*>(s.fraction.data()),
                       this->refValue().data(), this->refGrad().data(), this->valueFraction().data());
    }
}

template class MappedMixedFieldPatchField<scalar>;
template class MappedMixedFieldPatchField<Vec3>;

}  // namespace vela::fv
