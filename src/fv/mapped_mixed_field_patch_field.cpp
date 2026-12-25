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

namespace {

// A sampleDatabase coupling: what this side keeps to send and what the
// last exchange brought from the neighbour (empty: nothing yet).
struct DatabaseLink {
    int peer = -1, tag = 0;
    std::vector<double> pending, received;
};

std::vector<DatabaseLink*>& databaseLinks() {
    static thread_local std::vector<DatabaseLink*> links;
    return links;
}

}  // namespace

// One message per neighbour world (in rank order): every link's tag, size
// and kept values. A link takes what the neighbour kept under its own tag
// (the coupling of the same two patches and field); a tag the neighbour
// does not have (v2412: a field it does not store, such as T.water beside a
// solid's T) leaves the link without values, as before.
void syncMappedDatabases() {
    constexpr int kDatabaseTag = 20990;
    std::vector<int> peers;
    for (const DatabaseLink* l : databaseLinks()) peers.push_back(l->peer);
    std::sort(peers.begin(), peers.end());
    peers.erase(std::unique(peers.begin(), peers.end()), peers.end());
    for (const int peer : peers) {
        std::vector<double> send;
        for (const DatabaseLink* l : databaseLinks()) {
            if (l->peer != peer) continue;
            send.push_back(double(l->tag));
            send.push_back(double(l->pending.size()));
            send.insert(send.end(), l->pending.begin(), l->pending.end());
        }
        const std::vector<double> recv = parallel::interWorldSwap(peer, kDatabaseTag, send);
        for (DatabaseLink* l : databaseLinks()) {
            if (l->peer != peer) continue;
            for (std::size_t at = 0; at + 1 < recv.size();) {
                const auto n = static_cast<std::size_t>(recv[at + 1]);
                if (at + 2 + n > recv.size()) throw std::runtime_error("syncObjects: truncated database message");
                if (static_cast<int>(recv[at]) == l->tag) {
                    l->received.assign(recv.begin() + static_cast<std::ptrdiff_t>(at + 2),
                                       recv.begin() + static_cast<std::ptrdiff_t>(at + 2 + n));
                    break;
                }
                at += 2 + n;
            }
        }
    }
}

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
    std::unique_ptr<DatabaseLink> link;  // sampleDatabase true
    ~State() {
        if (!link) return;
        auto& l = databaseLinks();
        l.erase(std::remove(l.begin(), l.end(), link.get()), l.end());
    }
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
    s.peer = parallel::worldLeader(s.sampleWorld);
    if (s.peer < 0) {
        throw std::runtime_error(s.where + ": no process of world " + s.sampleWorld + " was started");
    }
    s.tag = couplingTag(parallel::worldName() + ":" + patch, s.sampleWorld + ":" + s.samplePatch, s.fieldName);
    if (database) {
        s.link = std::make_unique<DatabaseLink>();
        s.link->peer = s.peer;
        s.link->tag = s.tag;  // after connect()'s swap, in order
        databaseLinks().push_back(s.link.get());
    }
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
    std::vector<std::vector<Vec3>> mineFaces;
    for (label i = 0; i < p.size; ++i) {
        const label f = p.start + i;
        std::vector<Vec3> poly;
        for (label k = 0; k < mesh->faceSize(f); ++k) poly.push_back(mesh->points[mesh->face(f)[k]]);
        mineFaces.push_back(std::move(poly));
    }
    FaceAreaWeights w = faceAreaWeights(mineFaces, nbr);
    for (label i = 0; i < p.size; ++i) {
        if (w.offsets[static_cast<std::size_t>(i)] == w.offsets[static_cast<std::size_t>(i) + 1]) {
            throw std::runtime_error(s.where + ": face " + std::to_string(i) + " does not overlap patch " +
                                     s.samplePatch + " of world " + s.sampleWorld);
        }
    }
    s.offsets = std::move(w.offsets);
    s.faces = std::move(w.faces);
    s.weights = std::move(w.weights);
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
    std::vector<double> recv;
    if (s.link) {
        // The database: keep these values for the next exchange; without a
        // neighbour's values yet the own ones stand in (v2412 leaves the
        // sent field as it is), valueFraction 0.5.
        s.link->pending = send;
        recv = s.link->received;
    } else {
        recv = parallel::interWorldSwap(s.peer, s.tag, send);
    }
    const std::size_t nn = recv.size() / (NC + 1);
    std::vector<T> value(static_cast<std::size_t>(n));
    std::vector<scalar> fraction(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        if (recv.empty()) {
            value[static_cast<std::size_t>(i)] = mine[static_cast<std::size_t>(i)];
            fraction[static_cast<std::size_t>(i)] = scalar(0.5);
            continue;
        }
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

// ----------------------------------------- WorldCoupledTemperaturePatchField

bool mapsToOtherWorld(const FvContext& ctx, label patchi) {
    const PatchMapping& mp = ctx.patches()[static_cast<std::size_t>(patchi)].mapping;
    return !mp.sampleWorld.empty() && mp.sampleWorld != parallel::worldName();
}

struct WorldCoupledTemperaturePatchField::State {
    std::string where;
    int peer = -1, tag = 0;
    std::vector<Vec3> Cf;              // face centres (static mesh)
    std::vector<label> nearest;        // neighbour face of each face
    std::vector<scalar> myDelta;       // deltaCoeffs (static mesh)
    std::size_t nbrSize = 0;           // neighbour faces of `nearest`
    Array<scalar> refValue, fraction;  // device staging
    std::unique_ptr<DatabaseLink> link;
    ~State() {
        if (!link) return;
        auto& l = databaseLinks();
        l.erase(std::remove(l.begin(), l.end(), link.get()), l.end());
    }
};

namespace {

PatchFieldSpec<scalar> worldCoupledSpec(PatchFieldSpec<scalar> spec) {
    // As OpenFOAM's constructor without refValue: the value, zero gradient,
    // value fraction 1 until the first update.
    if (spec.refValue.empty()) {
        spec.refValue = spec.value.empty() ? std::vector<scalar>(1, scalar(0)) : spec.value;
        spec.refGradient = {scalar(0)};
        spec.valueFraction = {scalar(1)};
    }
    return spec;
}

}  // namespace

WorldCoupledTemperaturePatchField::WorldCoupledTemperaturePatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<scalar>& spec,
                                                                     const std::string& type)
    : MixedPatchField<scalar>(ctx, patchi, MixedPatchField<scalar>::Kind::mixed, worldCoupledSpec(spec), type),
      s_(std::make_unique<State>()) {
    State& s = *s_;
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    const PatchMapping& mp = p.mapping;
    s.where = "patch " + p.name + " (" + type + " to world " + mp.sampleWorld + ")";
    if (!spec.dict) throw std::runtime_error(s.where + ": needs its boundaryField entry");
    const io::Dictionary& d = *spec.dict;
    (void)d.findEntry("Tnbr");  // the neighbour sends its own temperature
    const std::string km = d.getOrDefault<std::string>("kappaMethod", "fluidThermo");
    if (km != "fluidThermo" && km != "solidThermo")
        io::refuse("coupledTemperature", s.where + ": kappaMethod " + km + " (fluidThermo, solidThermo supported)");
    for (const char* key : {"qr", "qrNbr"}) {
        const std::string q = d.getOrDefault<std::string>(key, "none");
        if (q != "none") io::refuse("coupledTemperature", s.where + ": " + key + " " + q + " (none is supported)");
    }
    for (const char* key : {"thicknessLayers", "kappaLayers", "thicknessLayer", "kappaLayer"})
        if (d.found(key)) io::refuse("coupledTemperature", s.where + ": contact layers between worlds");
    if (d.getOrDefault<bool>("thermalInertia", false))
        throw std::runtime_error(s.where + ": thermalInertia is not supported with multi-world (as OpenFOAM)");
    if (d.getOrDefault<bool>("useImplicit", false))
        io::refuse("coupledTemperature", s.where + ": useImplicit between worlds");
    if (d.getOrDefault<bool>("verbose", false)) io::refuse("coupledTemperature", s.where + ": verbose true");
    for (const char* key : {"value", "kappa", "alphaAni", "alpha"}) (void)d.findEntry(key);
    if (!parallel::multiWorld()) {
        io::refuse("coupledTemperature", s.where +
                                             ": needs a multi-world run (mpirun -app, each case with "
                                             "-world <name>)");
    }
    if (parallel::active()) io::refuse("coupledTemperature", s.where + ": decomposed worlds (-world with -parallel)");
    if (mp.sampleMode != "nearestPatchFace")
        io::refuse("coupledTemperature",
                   s.where + ": sampleMode " + mp.sampleMode + " (nearestPatchFace is supported)");
    if (mp.offsetMode == "nonuniform" || mag(mp.offset) > 0 || mp.distance != 0)
        io::refuse("mappedOffset", s.where + ": offsets between worlds are not supported");
    if (!mp.sampleRegion.empty() && mp.sampleRegion != "region0")
        io::refuse("coupledTemperature", s.where + ": sampleRegion " + mp.sampleRegion + " (region0 only)");
    if (mp.samplePatch.empty()) throw std::runtime_error(s.where + ": samplePatch is needed");
    s.peer = parallel::worldLeader(mp.sampleWorld);
    if (s.peer < 0) throw std::runtime_error(s.where + ": no process of world " + mp.sampleWorld + " was started");
    s.tag = couplingTag(parallel::worldName() + ":" + p.name, mp.sampleWorld + ":" + mp.samplePatch, spec.fieldName);
    // This side's face centres go with its values; the neighbour's face
    // nearest to each face centre is found from the first values received.
    const label n = size_;
    s.Cf.resize(static_cast<std::size_t>(n));
    s.myDelta.resize(static_cast<std::size_t>(n));
    if (n > 0) {
        mem::copyBackendToHost(s.Cf.data(), ctx.mesh().view().Cf + start_, s.Cf.size() * sizeof(Vec3));
        mem::copyBackendToHost(s.myDelta.data(), ctx.mesh().view().deltaCoeffs + start_,
                               s.myDelta.size() * sizeof(scalar));
    }
    if (!mp.sampleDatabase)
        io::refuse("coupledTemperature", s.where +
                                             ": sampleDatabase false between worlds (sampleDatabase true "
                                             "with a syncObjects function object is supported)");
    s.link = std::make_unique<DatabaseLink>();
    s.link->peer = s.peer;
    s.link->tag = s.tag;
    databaseLinks().push_back(s.link.get());
    s.refValue = Array<scalar>(static_cast<std::size_t>(n));
    s.fraction = Array<scalar>(static_cast<std::size_t>(n));
}

WorldCoupledTemperaturePatchField::~WorldCoupledTemperaturePatchField() = default;

void WorldCoupledTemperaturePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    State& s = *s_;
    if (!args.internal || !args.boundary) {
        this->clearUpdated();
        return;
    }
    const auto& fn = ctx_.registry().boundaryKappaEff();
    if (!fn) throw std::runtime_error(s.where + ": this solver does not provide the wall conductivity");
    const label n = size_;
    std::vector<scalar> Tc(static_cast<std::size_t>(n)), Tp(static_cast<std::size_t>(n)),
        kappa(static_cast<std::size_t>(n));
    if (n > 0) {
        Array<scalar> tc(static_cast<std::size_t>(n));
        gatherPatchInternal(ctx_.mesh().view(), start_, n, static_cast<const scalar*>(args.internal), tc.data());
        Tc = tc.toHost();
        mem::copyBackendToHost(Tp.data(), static_cast<const scalar*>(args.boundary) + bstart_,
                               Tp.size() * sizeof(scalar));
        const Array<scalar> ke = fn();
        mem::copyBackendToHost(kappa.data(), ke.data() + bstart_, kappa.size() * sizeof(scalar));
    }
    // Per face: Tc, Tp, kappa*deltaCoeffs and the face centre.
    constexpr std::size_t W = 6;
    std::vector<double> send;
    send.reserve(static_cast<std::size_t>(n) * W);
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        const Vec3& c = s.Cf[k];
        send.insert(send.end(), {double(Tc[k]), double(Tp[k]), double(kappa[k] * s.myDelta[k]), double(c.x),
                                 double(c.y), double(c.z)});
    }
    s.link->pending = send;
    const std::vector<double>& recv = s.link->received;
    if (!recv.empty() && recv.size() / W != s.nbrSize) {
        s.nbrSize = recv.size() / W;
        s.nearest.assign(static_cast<std::size_t>(n), 0);
        for (label i = 0; i < n; ++i) {
            const Vec3& c = s.Cf[static_cast<std::size_t>(i)];
            double best = -1;
            for (std::size_t j = 0; j < s.nbrSize; ++j) {
                const double dx = recv[W * j + 3] - c.x, dy = recv[W * j + 4] - c.y, dz = recv[W * j + 5] - c.z;
                const double d2 = dx * dx + dy * dy + dz * dz;
                if (best < 0 || d2 < best) {
                    best = d2;
                    s.nearest[static_cast<std::size_t>(i)] = static_cast<label>(j);
                }
            }
        }
    }
    // OpenFOAM's GREAT of the build's scalar.
    const scalar great = sizeof(scalar) == sizeof(double) ? scalar(1e15) : scalar(1e6);
    std::vector<scalar> rv(static_cast<std::size_t>(n)), vf(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        scalar TcNbr = Tc[k], KDeltaNbr = kappa[k] * s.myDelta[k];  // nothing received: own values
        if (!recv.empty()) {
            const auto j = static_cast<std::size_t>(s.nearest[k]);
            TcNbr = scalar(recv[W * j]);
            KDeltaNbr = scalar(recv[W * j + 2]);
        }
        const scalar alpha = kappa[k] * (1 + KDeltaNbr / great) * s.myDelta[k];
        vf[k] = KDeltaNbr / (KDeltaNbr + alpha);
        rv[k] = TcNbr;
    }
    if (n > 0) {
        mem::copyHostToBackend(s.refValue.data(), rv.data(), rv.size() * sizeof(scalar));
        mem::copyHostToBackend(s.fraction.data(), vf.data(), vf.size() * sizeof(scalar));
        setMixedCoeffs(n, static_cast<const scalar*>(s.refValue.data()), static_cast<const scalar*>(s.fraction.data()),
                       this->refValue().data(), this->refGrad().data(), this->valueFraction().data());
    }
}

template class MappedMixedFieldPatchField<scalar>;
template class MappedMixedFieldPatchField<Vec3>;

}  // namespace vela::fv
