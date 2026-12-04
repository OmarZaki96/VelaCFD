// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// scalarCodedSource and vectorCodedSource fvOptions: codeAddSup,
// codeSetValue (or codeConstrain) and codeCorrect compiled at run time (see
// coded/coded_library.hpp). The code runs on the host; the equation's source
// and diagonal (or the field) are copied to the host and back around it.

#include <iostream>
#include <ostream>
#include <stdexcept>

#include "coded/coded_library.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"

namespace vela::fv {

namespace {

template <class T>
void toDoubles(const T* v, label n, std::vector<double>& out) {
    constexpr int nc = FieldTraits<T>::nComponents;
    out.resize(static_cast<std::size_t>(n) * nc);
    for (label i = 0; i < n; ++i)
        for (int k = 0; k < nc; ++k) out[nc * i + k] = FieldTraits<T>::cmpt(v[i], k);
}

template <class T>
void fromDoubles(const std::vector<double>& in, T* v, label n) {
    constexpr int nc = FieldTraits<T>::nComponents;
    for (label i = 0; i < n; ++i)
        for (int k = 0; k < nc; ++k) FieldTraits<T>::setCmpt(v[i], k, static_cast<scalar>(in[nc * i + k]));
}

template <class T>
class CodedSource final : public FvOption {
public:
    CodedSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        sel_.read(c, host_);
        std::vector<std::string> fields;
        if (!c.readIfPresent("fields", fields) && !c.readIfPresent("fieldNames", fields))
            throw std::runtime_error(c.path() + ": " + type_ + " needs fields");
        setFieldNames(fields);

        coded::Source src;
        src.kind = coded::Source::Kind::source;
        if (!c.readIfPresent("name", src.name) && !c.readIfPresent("redirectType", src.name))
            throw std::runtime_error(c.path() + ": " + type_ + " needs name");
        src.fieldType = std::is_same_v<T, scalar> ? "scalar" : "vector";
        src.codeInclude = coded::codeEntry(c, "codeInclude");
        src.localCode = coded::codeEntry(c, "localCode");
        src.codeAddSup = coded::codeEntry(c, "codeAddSup");
        src.codeSetValue = coded::codeEntry(c, "codeSetValue");
        if (src.codeSetValue.empty()) src.codeSetValue = coded::codeEntry(c, "codeConstrain");
        src.codeCorrect = coded::codeEntry(c, "codeCorrect");
        io::notices().ignored(c, "codeOptions",
                              "VelaCFD compiles the code against its own interface header; compiler options for "
                              "OpenFOAM libraries do not apply");
        io::notices().ignored(c, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded sources");
        hasAddSup_ = !src.codeAddSup.empty();
        hasSetValue_ = !src.codeSetValue.empty();
        hasCorrect_ = !src.codeCorrect.empty();
        src.where = "fvOptions " + name_;
        src.caseDir = host_.caseDir;
        entry_ = coded::load(src, host_.log);
        codeName_ = src.name;

        const MeshGeometry& g = host_.ctx.mesh().hostGeometry();
        const label nc = host_.ctx.nCells();
        C_.resize(3 * static_cast<std::size_t>(nc));
        V_.resize(nc);
        for (label i = 0; i < nc; ++i) {
            for (int k = 0; k < 3; ++k) C_[3 * i + k] = FieldTraits<Vec3>::cmpt(g.cellCentres[i], k);
            V_[i] = g.cellVolumes[i];
        }
        cells_.assign(sel_.cells.begin(), sel_.cells.end());
    }

    using FvOption::addSup;
    using FvOption::constrain;
    using FvOption::correct;
    void addSup(FvMatrix<T>& eqn, label fieldi) override {
        if (hasAddSup_) runOnMatrix(eqn, fieldi, VELA_CODED_ADD_SUP);
    }
    void constrain(FvMatrix<T>& eqn, label fieldi) override {
        if (hasSetValue_) runOnMatrix(eqn, fieldi, VELA_CODED_CONSTRAIN);
    }
    void correct(VolField<T>& psi) override {
        if (!hasCorrect_) return;
        const label n = host_.ctx.nCells();
        std::vector<T> p = psi.internal().toHost();
        toDoubles(p.data(), n, psi_);
        VelaCodedContext c = context(VELA_CODED_CORRECT, psi.name(), -1);
        c.psi = psi_.data();
        call(c);
        fromDoubles(psi_, p.data(), n);
        mem::copyHostToBackend(psi.internal().data(), p.data(), sizeof(T) * static_cast<std::size_t>(n));
    }

private:
    VelaCodedContext context(int kind, const std::string& field, label fieldi) {
        fieldName_ = field;
        VelaCodedContext c{};
        c.kind = kind;
        c.nComponents = FieldTraits<T>::nComponents;
        c.nCells = static_cast<long>(V_.size());
        c.C = C_.data();
        c.V = V_.data();
        c.nSelected = static_cast<long>(cells_.size());
        c.cells = cells_.data();
        c.selectionVolume = sel_.V;
        c.fieldIndex = static_cast<int>(fieldi);
        c.patchName = name_.c_str();
        c.fieldName = fieldName_.c_str();
        return c;
    }
    void call(VelaCodedContext& c) {
        const FieldRegistry& reg = host_.ctx.registry();
        coded::run(entry_, c, "fvOptions " + name_ + " (" + type_ + " " + codeName_ + ")", host_.time(), reg.deltaT(),
                   reg.deltaT0(), reg.timeIndex(), reg.timeName());
    }
    // The source and diagonal to the host, the code, and back.
    void runOnMatrix(FvMatrix<T>& eqn, label fieldi, int kind) {
        const label n = host_.ctx.nCells();
        std::vector<T> src(n), p(n);
        std::vector<scalar> d(n);
        mem::copyBackendToHost(src.data(), eqn.source().data(), sizeof(T) * static_cast<std::size_t>(n));
        mem::copyBackendToHost(d.data(), eqn.ldu().diag().data(), sizeof(scalar) * static_cast<std::size_t>(n));
        mem::copyBackendToHost(p.data(), eqn.psi().internal().data(), sizeof(T) * static_cast<std::size_t>(n));
        toDoubles(src.data(), n, source_);
        toDoubles(d.data(), n, diag_);
        toDoubles(p.data(), n, psi_);
        VelaCodedContext c = context(kind, eqn.psi().name(), fieldi);
        c.psi = psi_.data();
        c.source = source_.data();
        c.diag = diag_.data();
        call(c);
        fromDoubles(source_, src.data(), n);
        fromDoubles(diag_, d.data(), n);
        mem::copyHostToBackend(eqn.source().data(), src.data(), sizeof(T) * static_cast<std::size_t>(n));
        mem::copyHostToBackend(eqn.ldu().diag().data(), d.data(), sizeof(scalar) * static_cast<std::size_t>(n));
    }

    CellSelection sel_;
    coded::EntryFunction entry_ = nullptr;
    std::string codeName_, fieldName_;
    bool hasAddSup_ = false, hasSetValue_ = false, hasCorrect_ = false;
    std::vector<double> C_, V_, source_, diag_, psi_;
    std::vector<int> cells_;
};

}  // namespace

std::unique_ptr<FvOption> makeCodedSourceOption(const std::string& name, const std::string& type,
                                                const io::Dictionary& dict, const OptionsHost& host) {
    if (type == "scalarCodedSource") return std::make_unique<CodedSource<scalar>>(name, type, dict, host);
    if (type == "vectorCodedSource") return std::make_unique<CodedSource<Vec3>>(name, type, dict, host);
    return nullptr;
}

}  // namespace vela::fv
