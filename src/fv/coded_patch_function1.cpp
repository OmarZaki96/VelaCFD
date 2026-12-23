// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// coded PatchFunction1 (see vela/fv/coded_patch_function1.hpp).

#include "vela/fv/coded_patch_function1.hpp"

#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "coded/coded_library.hpp"
#include "vela/core/tensor.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

bool isCodedFunction1Entry(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e) return false;
    if (e->isDict()) {
        const io::Entry* t = e->dict().findEntry("type");
        if (!t || t->isDict()) return false;
        const auto& s = t->stream();
        return s.size() == 1 && s[0].isWord() && s[0].text == "coded";
    }
    const auto& s = e->stream();
    return s.size() == 1 && s[0].isWord() && s[0].text == "coded";
}

template <class T>
struct CodedPatchFunction1<T>::Impl {
    std::shared_ptr<const io::Dictionary> owner;
    const io::Dictionary* dict = nullptr;  // the coded entry's dictionary
    std::string where, patchName;
    int patchIndex = -1;
    std::vector<double> Cf, Sf, magSf;
    coded::EntryFunction entry = nullptr;
    // Function1 entries of `dict` the code asks for (Function1<T>::New).
    mutable std::map<std::string, std::unique_ptr<Function1<scalar>>> scalars;
    mutable std::map<std::string, std::unique_ptr<Function1<Vec3>>> vectors;
    mutable std::vector<std::string> texts;
    // The boundary (names, types) and the condition's own field.
    std::vector<std::string> names, types;
    std::string ownName;
    std::vector<double> ownValues, ownDims;
    std::vector<long> patchStart, patchSize;
    std::vector<const char*> namePtrs, typePtrs;

    static int lookupField(void* host, const char* name, int* nc, const double** cells, const double** boundary,
                           const double** dims) {
        Impl& s = self(host);
        if (s.ownName.empty() || s.ownName != name) {
            throw std::runtime_error(s.where + ": a coded PatchFunction1 can look up only its condition's own field" +
                                     (s.ownName.empty() ? std::string() : " (" + s.ownName + ")") + ", not " + name);
        }
        *nc = 1;
        *cells = nullptr;
        *boundary = s.ownValues.data();
        *dims = s.ownDims.data();
        return 1;
    }

    static Impl& self(void* host) { return *static_cast<Impl*>(host); }

    static const char* dictEntry(void* host, const char* key) {
        Impl& s = self(host);
        const io::Entry* e = s.dict->findEntry(key);
        if (!e || e->isDict()) return nullptr;
        e->markUsed();
        s.texts.push_back(io::toString(e->stream()));
        return s.texts.back().c_str();
    }

    static int function1Value(void* host, const char* key, int nc, double x, double* out) {
        Impl& s = self(host);
        if (!s.dict->found(key)) return 0;
        if (nc == 1) {
            auto& f = s.scalars[key];
            if (!f) f = Function1<scalar>::New(key, *s.dict);
            out[0] = static_cast<double>(f->value(x));
        } else {
            auto& f = s.vectors[key];
            if (!f) f = Function1<Vec3>::New(key, *s.dict);
            const Vec3 v = f->value(x);
            for (int k = 0; k < 3; ++k) out[k] = static_cast<double>(FieldTraits<Vec3>::cmpt(v, k));
        }
        return 1;
    }
};

template <class T>
CodedPatchFunction1<T>::CodedPatchFunction1(std::shared_ptr<const io::Dictionary> owner, const std::string& key,
                                            std::string patchName, int patchIndex, std::vector<double> Cf,
                                            std::vector<double> Sf)
    : impl_(std::make_unique<Impl>()) {
    Impl& m = *impl_;
    m.owner = std::move(owner);
    const io::Entry* e = m.owner->findEntry(key);
    if (!e) throw std::runtime_error(m.owner->path() + "/" + key + ": missing entry");
    e->markUsed();
    // `key coded;` keeps the code entries next to it (OpenFOAM reads them
    // from the enclosing dictionary).
    m.dict = e->isDict() ? &e->dict() : m.owner.get();
    if (e->isDict())
        if (const io::Entry* t = m.dict->findEntry("type")) t->markUsed();
    m.where = m.owner->path() + "/" + key;
    m.patchName = std::move(patchName);
    m.patchIndex = patchIndex;
    m.Cf = std::move(Cf);
    m.Sf = std::move(Sf);
    if (m.Cf.size() != m.Sf.size() || m.Cf.size() % 3)
        throw std::runtime_error(m.where + ": inconsistent patch geometry");
    m.magSf.resize(m.Cf.size() / 3);
    for (std::size_t i = 0; i < m.magSf.size(); ++i)
        m.magSf[i] = std::sqrt(m.Sf[3 * i] * m.Sf[3 * i] + m.Sf[3 * i + 1] * m.Sf[3 * i + 1] +
                               m.Sf[3 * i + 2] * m.Sf[3 * i + 2]);

    coded::Source src;
    src.kind = coded::Source::Kind::patchFunction1;
    if (!m.dict->readIfPresent("name", src.name)) src.name = key;
    src.fieldType = std::is_same_v<T, scalar> ? "scalar" : "vector";
    src.code = coded::codeEntry(*m.dict, "code");
    src.codeInclude = coded::codeEntry(*m.dict, "codeInclude");
    src.localCode = coded::codeEntry(*m.dict, "localCode");
    if (src.code.empty()) throw std::runtime_error(m.where + ": coded PatchFunction1 needs `code`");
    io::notices().ignored(*m.dict, "codeOptions",
                          "VelaCFD compiles the code against its own interface header; compiler options for "
                          "OpenFOAM libraries do not apply");
    io::notices().ignored(*m.dict, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded code");
    src.where = m.where;
    src.caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
    m.entry = coded::load(src, std::cout);
}

template <class T>
CodedPatchFunction1<T>::~CodedPatchFunction1() = default;

template <class T>
void CodedPatchFunction1<T>::setBoundary(std::vector<std::string> names, std::vector<std::string> types) {
    impl_->names = std::move(names);
    impl_->types = std::move(types);
}

template <class T>
void CodedPatchFunction1<T>::setOwnField(std::string name, std::vector<double> patchValues, std::vector<double> dims) {
    impl_->ownName = std::move(name);
    impl_->ownValues = std::move(patchValues);
    dims.resize(7, 0.0);
    impl_->ownDims = std::move(dims);
}

template <class T>
std::vector<T> CodedPatchFunction1<T>::value(double x, double time, double deltaT, double deltaT0, long long timeIndex,
                                             const std::string& timeName) const {
    constexpr int nc = FieldTraits<T>::nComponents;
    Impl& m = *impl_;
    const long n = static_cast<long>(m.magSf.size());
    std::vector<double> out(static_cast<std::size_t>(nc * n), 0.0);
    VelaCodedContext c{};
    c.kind = VELA_CODED_PATCH_FUNCTION1;
    c.nComponents = nc;
    c.nFaces = n;
    c.Cf = m.Cf.data();
    c.Sf = m.Sf.data();
    c.magSf = m.magSf.data();
    c.value = out.data();
    c.x = x;
    c.patchIndex = m.patchIndex;
    c.patchName = m.patchName.c_str();
    c.fieldName = "";
    c.host = &m;
    c.dictEntry = &Impl::dictEntry;
    c.function1Value = &Impl::function1Value;
    // The boundary for lookupObject: every patch, only this one with faces
    // (the own field's values on it).
    if (!m.names.empty() && m.patchIndex >= 0 && m.patchIndex < static_cast<int>(m.names.size())) {
        const std::size_t np = m.names.size();
        m.patchStart.assign(np, 0);
        m.patchSize.assign(np, 0);
        m.patchSize[static_cast<std::size_t>(m.patchIndex)] = m.ownValues.empty() ? 0 : n;
        m.namePtrs.clear();
        m.typePtrs.clear();
        for (std::size_t i = 0; i < np; ++i) {
            m.namePtrs.push_back(m.names[i].c_str());
            m.typePtrs.push_back(i < m.types.size() ? m.types[i].c_str() : "patch");
        }
        c.nPatches = static_cast<int>(np);
        c.patchNames = m.namePtrs.data();
        c.patchTypes = m.typePtrs.data();
        c.patchStart = m.patchStart.data();
        c.patchSize = m.patchSize.data();
        c.nBoundaryFaces = m.ownValues.empty() ? 0 : n;
        c.lookupField = &Impl::lookupField;
    }
    m.texts.clear();
    coded::run(m.entry, c, m.where, time, deltaT, deltaT0, timeIndex, timeName);
    std::vector<T> v(static_cast<std::size_t>(n));
    for (long i = 0; i < n; ++i)
        for (int k = 0; k < nc; ++k) FieldTraits<T>::setCmpt(v[i], k, static_cast<scalar>(out[nc * i + k]));
    return v;
}

template class CodedPatchFunction1<scalar>;
template class CodedPatchFunction1<Vec3>;

}  // namespace vela::fv
