// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// codedFixedValue boundary condition (see coded/coded_library.hpp).

#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "coded/coded_library.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

// The spec with its value read from the dictionary when the caller left it
// empty (fields built in code).
template <class T>
PatchFieldSpec<T> withValue(const FvContext& ctx, label patchi, PatchFieldSpec<T> s) {
    if (s.value.empty() && s.dict && s.dict->found("value"))
        s.value = readPatchValues<T>(*s.dict, "value", ctx.patches()[patchi].size);
    return s;
}

// Code text of a `#{ ... #}` or string entry.
std::string codeEntry(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e) return {};
    e->markUsed();
    if (e->isDict()) throw std::runtime_error(d.path() + "/" + key + ": expected code, found a dictionary");
    std::string text;
    for (const auto& t : e->stream()) {
        if (!text.empty()) text += ' ';
        text += (t.type == io::Token::Type::Verbatim || t.type == io::Token::Type::String) ? t.text : t.toString();
    }
    return text;
}

void logLine(const char* text) { std::cout << text << std::flush; }

void reduceValues(double* v, int n, int op) {
    if (!parallel::active()) return;
    for (int i = 0; i < n; ++i) {
        const scalar x = static_cast<scalar>(v[i]);
        v[i] = op == 0 ? parallel::sum(x) : op == 1 ? parallel::min(x) : parallel::max(x);
    }
}

template <class T>
void gatherCells(const FvMeshView m, label start, label n, const T* internal, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = internal[m.owner[start + i]]; });
}

}  // namespace

template <class T>
CodedFixedValuePatchField<T>::CodedFixedValuePatchField(const FvContext& ctx, label patchi,
                                                        const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, withValue(ctx, patchi, spec),
                         "codedFixedValue") {
    const std::string patch = ctx.patches()[patchi].name;
    if (!spec.dict) throw std::runtime_error("patch " + patch + ": codedFixedValue needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    namespace fs = std::filesystem;
    fieldName_ = fs::path(d.sourceName()).filename().string();
    if (fieldName_.size() > 3 && fieldName_.substr(fieldName_.size() - 3) == ".gz")
        fieldName_.resize(fieldName_.size() - 3);

    coded::Source src;
    if (!d.readIfPresent("name", src.name) && !d.readIfPresent("redirectType", src.name))
        throw std::runtime_error(d.path() + ": codedFixedValue needs name");
    name_ = src.name;
    src.fieldType = std::is_same_v<T, scalar> ? "scalar" : "vector";
    src.code = codeEntry(d, "code");
    src.codeInclude = codeEntry(d, "codeInclude");
    src.localCode = codeEntry(d, "localCode");
    if (src.code.empty()) {
        io::refuse("coded", d.path() +
                                ": codedFixedValue without `code` (code from system/codeDict) is not "
                                "supported yet");
    }
    io::notices().ignored(d, "codeOptions",
                          "VelaCFD compiles the code against its own interface header; compiler options for "
                          "OpenFOAM libraries do not apply");
    io::notices().ignored(d, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded conditions");
    src.where = fieldName_ + ", patch " + patch;
    src.caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
    entry_ = reinterpret_cast<void*>(coded::load(src, std::cout));

    // Patch geometry for the code (host, double precision).
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    const label n = this->size_, start = this->start_;
    Cf_.resize(3 * n);
    Sf_.resize(3 * n);
    magSf_.resize(n);
    for (label i = 0; i < n; ++i) {
        const Vec3& c = g.faceCentres[start + i];
        const Vec3& s = g.faceAreas[start + i];
        for (int k = 0; k < 3; ++k) {
            Cf_[3 * i + k] = FieldTraits<Vec3>::cmpt(c, k);
            Sf_[3 * i + k] = FieldTraits<Vec3>::cmpt(s, k);
        }
        magSf_[i] = mag(s);
    }
    constexpr int nc = FieldTraits<T>::nComponents;
    internal_.assign(static_cast<std::size_t>(nc * n), 0.0);
    values_.assign(static_cast<std::size_t>(nc * n), 0.0);
    cellValues_.resize(n);
}

template <class T>
void CodedFixedValuePatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    constexpr int nc = FieldTraits<T>::nComponents;
    const label n = this->size_;
    // Current values and adjacent cell values to the host.
    std::vector<T> cur = n > 0 ? this->refValue().toHost() : std::vector<T>();
    std::vector<T> cells;
    if (args.internal && n > 0) {
        gatherCells(this->ctx_.mesh().view(), this->start_, n, static_cast<const T*>(args.internal),
                    cellValues_.data());
        cells = cellValues_.toHost();
    }
    for (label i = 0; i < n; ++i)
        for (int k = 0; k < nc; ++k) {
            values_[nc * i + k] = FieldTraits<T>::cmpt(cur[i], k);
            internal_[nc * i + k] = cells.empty() ? 0.0 : FieldTraits<T>::cmpt(cells[i], k);
        }

    const FieldRegistry& reg = this->ctx_.registry();
    char error[2048] = {0};
    const std::string patch = this->ctx_.patches()[this->patchIndex()].name;
    VelaCodedContext c{};
    c.abiVersion = VELA_CODED_ABI;
    c.nComponents = nc;
    c.nFaces = n;
    c.Cf = Cf_.data();
    c.Sf = Sf_.data();
    c.magSf = magSf_.data();
    c.internal = internal_.data();
    c.value = values_.data();
    c.time = reg.time();
    c.deltaT = reg.deltaT();
    c.deltaT0 = reg.deltaT0();
    c.timeIndex = reg.timeIndex();
    c.timeName = reg.timeName().c_str();
    c.patchName = patch.c_str();
    c.fieldName = fieldName_.c_str();
    c.log = parallel::master() ? &logLine : nullptr;
    c.reduce = &reduceValues;
    c.error = error;
    c.errorSize = sizeof error;
    const int rc = reinterpret_cast<coded::EntryFunction>(entry_)(&c);
    if (rc != 0)
        throw std::runtime_error(fieldName_ + ", patch " + patch + ": codedFixedValue " + name_ + " failed" +
                                 (error[0] ? std::string(": ") + error : std::string()));

    for (label i = 0; i < n; ++i) {
        T v{};
        for (int k = 0; k < nc; ++k) FieldTraits<T>::setCmpt(v, k, static_cast<scalar>(values_[nc * i + k]));
        cur[i] = v;
    }
    if (n > 0) mem::copyHostToBackend(this->refValue().data(), cur.data(), sizeof(T) * static_cast<std::size_t>(n));
}

template class CodedFixedValuePatchField<scalar>;
template class CodedFixedValuePatchField<Vec3>;

}  // namespace vela::fv
