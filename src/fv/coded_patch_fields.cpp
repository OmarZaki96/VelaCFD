// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// codedFixedValue and codedMixed boundary conditions (see
// coded/coded_library.hpp).

#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "coded/coded_library.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"

namespace vela::fv {

namespace {

// The spec with the entries read from the dictionary when the caller left
// them empty (fields built in code).
template <class T>
PatchFieldSpec<T> withEntries(const FvContext& ctx, label patchi, PatchFieldSpec<T> s, bool mixed) {
    const label n = ctx.patches()[patchi].size;
    if (!s.dict) return s;
    const io::Dictionary& d = *s.dict;
    if (s.value.empty() && d.found("value")) s.value = readPatchValues<T>(d, "value", n);
    if (mixed) {
        if (s.refValue.empty() && d.found("refValue")) s.refValue = readPatchValues<T>(d, "refValue", n);
        if (s.refGradient.empty() && d.found("refGradient")) s.refGradient = readPatchValues<T>(d, "refGradient", n);
        if (s.valueFraction.empty() && d.found("valueFraction"))
            s.valueFraction = readPatchValues<scalar>(d, "valueFraction", n);
    }
    return s;
}

template <class T>
void gatherCells(const FvMeshView m, label start, label n, const T* internal, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = internal[m.owner[start + i]]; });
}

void gatherDeltaCoeffs(const FvMeshView m, label start, label n, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = m.deltaCoeffs[start + i]; });
}

template <class T>
void toDoubles(const std::vector<T>& v, std::vector<double>& out) {
    constexpr int nc = FieldTraits<T>::nComponents;
    out.resize(v.size() * nc);
    for (std::size_t i = 0; i < v.size(); ++i)
        for (int k = 0; k < nc; ++k) out[nc * i + k] = FieldTraits<T>::cmpt(v[i], k);
}

template <class T>
std::vector<T> fromDoubles(const std::vector<double>& in) {
    constexpr int nc = FieldTraits<T>::nComponents;
    std::vector<T> v(in.size() / nc);
    for (std::size_t i = 0; i < v.size(); ++i)
        for (int k = 0; k < nc; ++k) FieldTraits<T>::setCmpt(v[i], k, static_cast<scalar>(in[nc * i + k]));
    return v;
}

template <class T>
void upload(Array<T>& a, const std::vector<T>& v) {
    if (!v.empty()) mem::copyHostToBackend(a.data(), v.data(), sizeof(T) * v.size());
}

}  // namespace

template <class T>
CodedPatchField<T>::CodedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool mixed)
    : MixedPatchField<T>(ctx, patchi, mixed ? MixedPatchField<T>::Kind::mixed : MixedPatchField<T>::Kind::fixedValue,
                         withEntries(ctx, patchi, spec, mixed), mixed ? "codedMixed" : "codedFixedValue"),
      mixed_(mixed) {
    const char* type = mixed ? "codedMixed" : "codedFixedValue";
    const std::string patch = ctx.patches()[patchi].name;
    if (!spec.dict) throw std::runtime_error("patch " + patch + ": " + type + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    fieldName_ = std::filesystem::path(d.sourceName()).filename().string();
    if (fieldName_.size() > 3 && fieldName_.substr(fieldName_.size() - 3) == ".gz")
        fieldName_.resize(fieldName_.size() - 3);

    coded::Source src;
    src.kind = mixed ? coded::Source::Kind::mixed : coded::Source::Kind::fixedValue;
    if (!d.readIfPresent("name", src.name) && !d.readIfPresent("redirectType", src.name))
        throw std::runtime_error(d.path() + ": " + type + " needs name");
    name_ = src.name;
    src.fieldType = std::is_same_v<T, scalar> ? "scalar" : "vector";
    src.code = coded::codeEntry(d, "code");
    src.codeInclude = coded::codeEntry(d, "codeInclude");
    src.localCode = coded::codeEntry(d, "localCode");
    if (src.code.empty()) {
        io::refuse("coded", d.path() + ": " + type +
                                " without `code` (code from system/codeDict) is not "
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
    deltaCoeffs_.assign(n, 0.0);
    if (n > 0) {
        Array<scalar> dc(n);
        gatherDeltaCoeffs(ctx.mesh().view(), start, n, dc.data());
        const std::vector<scalar> h = dc.toHost();
        for (label i = 0; i < n; ++i) deltaCoeffs_[i] = h[i];
    }
    cellValues_.resize(n);
}

template <class T>
void CodedPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    if (!redirectUpdated_) {
        runCode(args);
        redirectUpdated_ = true;
    }
    uploadCoded();
}

template <class T>
void CodedPatchField<T>::initEvaluate(const PatchUpdateArgs& args) {
    if (!redirectUpdated_) runCode(args);
    redirectUpdated_ = false;
}

template <class T>
void CodedPatchField<T>::runCode(const PatchUpdateArgs& args) {
    constexpr int nc = FieldTraits<T>::nComponents;
    const label n = this->size_;
    // Current values, parameters and adjacent cell values to the host.
    std::vector<T> cur(n);
    if (n > 0) {
        if (args.boundary)
            mem::copyBackendToHost(cur.data(), static_cast<const T*>(args.boundary) + this->bstart_, sizeof(T) * n);
        else
            cur = this->refValue().toHost();
    }
    toDoubles(cur, values_);
    std::vector<T> cells(n, FieldTraits<T>::uniform(0));
    if (args.internal && n > 0) {
        gatherCells(this->ctx_.mesh().view(), this->start_, n, static_cast<const T*>(args.internal),
                    cellValues_.data());
        cells = cellValues_.toHost();
    }
    toDoubles(cells, internal_);
    if (mixed_ && n > 0) {
        toDoubles(this->refValue().toHost(), refValue_);
        toDoubles(this->refGrad().toHost(), refGrad_);
        const std::vector<scalar> vf = this->valueFraction().toHost();
        valueFraction_.assign(vf.begin(), vf.end());
    } else if (mixed_) {
        refValue_.clear();
        refGrad_.clear();
        valueFraction_.clear();
    }

    const FieldRegistry& reg = this->ctx_.registry();
    const std::string patch = this->ctx_.patches()[this->patchIndex()].name;
    VelaCodedContext c{};
    c.kind = mixed_ ? VELA_CODED_MIXED : VELA_CODED_FIXED_VALUE;
    c.nComponents = nc;
    c.nFaces = n;
    c.Cf = Cf_.data();
    c.Sf = Sf_.data();
    c.magSf = magSf_.data();
    c.deltaCoeffs = deltaCoeffs_.data();
    c.internal = internal_.data();
    c.value = values_.data();
    if (mixed_) {
        c.refValue = refValue_.data();
        c.refGrad = refGrad_.data();
        c.valueFraction = valueFraction_.data();
    }
    c.patchName = patch.c_str();
    c.fieldName = fieldName_.c_str();
    coded::run(reinterpret_cast<coded::EntryFunction>(entry_), c,
               fieldName_ + ", patch " + patch + ": " + (mixed_ ? "codedMixed " : "codedFixedValue ") + name_,
               reg.time(), reg.deltaT(), reg.deltaT0(), reg.timeIndex(), reg.timeName());
}

template <class T>
void CodedPatchField<T>::uploadCoded() {
    if (this->size_ == 0) return;
    if (mixed_) {
        upload(this->refValue(), fromDoubles<T>(refValue_));
        upload(this->refGrad(), fromDoubles<T>(refGrad_));
        std::vector<scalar> vf(valueFraction_.begin(), valueFraction_.end());
        upload(this->valueFraction(), vf);
    } else {
        upload(this->refValue(), fromDoubles<T>(values_));
    }
}

template class CodedPatchField<scalar>;
template class CodedPatchField<Vec3>;

}  // namespace vela::fv
