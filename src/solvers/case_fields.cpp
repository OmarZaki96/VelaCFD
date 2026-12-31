// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/case_fields.hpp"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace {

template <class T>
T fromDoubles(const double* v);
template <>
scalar fromDoubles<scalar>(const double* v) {
    return static_cast<scalar>(v[0]);
}
template <>
Vec3 fromDoubles<Vec3>(const double* v) {
    return {static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])};
}

template <>
SymmTensor fromDoubles<SymmTensor>(const double* v) {
    SymmTensor t;
    for (int k = 0; k < 6; ++k) t[k] = static_cast<scalar>(v[k]);
    return t;
}

template <class T>
std::vector<T> toValues(const std::vector<double>& v) {
    constexpr int nc = FieldTraits<T>::nComponents;
    std::vector<T> out(v.size() / nc);
    for (std::size_t i = 0; i < out.size(); ++i) out[i] = fromDoubles<T>(v.data() + i * nc);
    return out;
}

// Faces of patch i as a volume field's values are written: the stitched
// faces of a moving couple between regions (the rest are placeholders).
label volWrittenSize(const fv::FvContext& ctx, std::size_t i) {
    const Patch& p = ctx.patches()[i];
    return p.type == "nonConformalMappedWall" ? ctx.mesh().writtenPatchSize(static_cast<label>(i)) : p.size;
}

template <class T>
void appendDoubles(std::vector<double>& out, const T& v) {
    constexpr int nc = FieldTraits<T>::nComponents;
    for (int d = 0; d < nc; ++d) out.push_back(static_cast<double>(FieldTraits<T>::cmpt(v, d)));
}

template <class T>
std::vector<T> patchEntry(const io::Dictionary& d, const char* key, std::size_t size) {
    if (!d.found(key)) return {};
    return toValues<T>(io::readPatchEntry(d, key, FieldTraits<T>::nComponents, size));
}

// Whether OpenFOAM writes a "value" entry for this patch type.
bool writesValue(const std::string& type) {
    return !(type == "zeroGradient" || type == "fixedInternalValue" || type == "noSlip" || type == "empty" ||
             type == "symmetryPlane" || type == "symmetry" || type == "slip" || type == "wedge" || type == "cyclic" ||
             type == "nonConformalCyclic" || type == "nonConformalError" || type == "nonConformalProcessorCyclic" ||
             type == "internal");
}

// OpenFOAM 13/14's `internal` patches (no faces; meshToMesh's meshes) take
// their own type in every field, as the constraint types do.
bool isConstraint(const std::string& patchType) {
    return fv::isConstraintPatchType(patchType) || patchType == "internal";
}

}  // namespace

io::DimensionSet dimensions(double mass, double length, double time) {
    io::DimensionSet d;
    d.exponents = {mass, length, time, 0, 0, 0, 0};
    return d;
}

template <class T>
fv::VolField<T> makeVolField(const fv::FvContext& ctx, const io::FieldData& data) {
    constexpr int nc = FieldTraits<T>::nComponents;
    if (data.nComponents != nc) {
        throw std::runtime_error("field " + data.name + ": expected " + std::to_string(nc) + " components, file has " +
                                 std::to_string(data.nComponents));
    }
    const auto& patches = ctx.patches();
    if (data.patches.size() != patches.size()) {
        throw std::runtime_error("field " + data.name + ": boundary entries not resolved for the mesh patches");
    }
    std::vector<fv::PatchFieldSpec<T>> specs(patches.size());
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const io::PatchFieldData& pd = data.patches[i];
        const std::size_t n = static_cast<std::size_t>(patches[i].size);
        fv::PatchFieldSpec<T>& s = specs[i];
        s.type = pd.type;
        s.fieldName = data.name;
        s.dict = std::make_shared<io::Dictionary>(pd.dict);
        if (pd.hasValue && n > 0) s.value = toValues<T>(data.patchValues(i, n));
        s.gradient = patchEntry<T>(pd.dict, "gradient", n);
        // (entries computed on read, not written back: OpenFOAM 14's
        // atmospheric boundary layer conditions)
        if (const io::Dictionary* cd = data.computed.findDict(patches[i].name)) {
            auto merged = std::make_shared<io::Dictionary>(pd.dict);
            for (const io::Entry* e : cd->entries()) merged->set(e->keyword(), e->stream());
            s.dict = merged;
        }
        s.inletValue = patchEntry<T>(*s.dict, "inletValue", n);
        if (s.inletValue.empty()) s.inletValue = patchEntry<T>(pd.dict, "outletValue", n);
        // OpenFOAM v2412's mixed conditions write a `source` entry that no
        // condition reads back (thermalBaffle1D after createBaffles).
        if (io::v2412Dialect() && pd.dict.found("valueFraction"))
            for (const io::Dictionary* d : {&pd.dict, s.dict.get()})
                if (const io::Entry* e = d->findEntry("source")) e->markUsed();
        // Other conditions use these keywords with their own meaning (e.g.
        // surfaceNormalFixedValue's scalar refValue) and read them themselves.
        if (s.type == "mixed" || s.type == "exprMixed" || s.type == "externalCoupled" ||
            s.type == "externalCoupledTemperature" || s.type == "multiphaseExternalTemperature" ||
            // A restart starts from the coefficients it wrote (v2412's
            // relaxation blends with them).
            (s.type == "externalWallHeatFluxTemperature" && pd.dict.found("refValue"))) {
            s.refValue = patchEntry<T>(pd.dict, "refValue", n);
            s.refGradient = patchEntry<T>(pd.dict, "refGradient", n);
            if (pd.dict.found("valueFraction")) s.valueFraction = patchEntry<scalar>(pd.dict, "valueFraction", n);
        }
        if (s.value.empty() && (s.type == "fixedValue" || s.type == "calculated") && n > 0 && pd.dict.found("value"))
            s.value = patchEntry<T>(pd.dict, "value", n);
    }
    fv::VolField<T> field(ctx, data.name, toValues<T>(data.internalValues(static_cast<std::size_t>(ctx.nCells()))),
                          specs);
    // OpenFOAM v2412 / 13 / 14: a processor patch read without values (no
    // `value` entry, as in the v2412 and 14 setConstraintTypes, or a field
    // function dictionary that coupled patches ignore) starts with its own
    // cells' values and keeps them until the field's first evaluation.
    const char* hold = std::getenv("VELA_PROCESSOR_HOLD");  // "0": gate control
    // Holding is collective (two ghost exchanges): every process takes part
    // when any holds, also one with no such faces (or no ghosts at all).
    if ((io::foundationDialect() || io::v2412Dialect()) && !(hold && std::string(hold) == "0")) {
        const Couplings& cp = ctx.mesh().couplings();
        std::vector<label> faces;
        for (std::size_t i = 0; ctx.nGhosts() > 0 && i < patches.size(); ++i) {
            const io::PatchFieldData& pd = data.patches[i];
            if (i >= cp.patchNeighbProc.size() || cp.patchNeighbProc[i] < 0 || pd.hasValue) continue;
            if (patches[i].type != "processor" && patches[i].type != "processorCyclic") continue;
            for (label k = 0; k < patches[i].size; ++k)
                faces.push_back(ctx.mesh().coupledFace(static_cast<label>(i), k));
        }
        if (parallel::max(faces.empty() ? scalar(0) : scalar(1)) > 0)
            field.holdGhostsAtOwnUntilEvaluated(Array<label>(faces));
    }
    return field;
}

// The boundary values as written: on processor patches the values of the
// cells across them (OpenFOAM writes patchNeighbourField there), else the
// face values. Collective in decomposed runs.
template <class T>
std::vector<T> writtenBoundary(const fv::VolField<T>& field) {
    std::vector<T> b = field.boundaryToHost();
    const fv::FvContext& ctx = field.context();
    const auto& patches = ctx.patches();
    bool processor = false;
    for (const Patch& p : patches) processor = processor || p.type == "processor" || p.type == "processorCyclic";
    if (!processor) return b;
    std::vector<T> x = field.internalToHost();
    x.resize(static_cast<std::size_t>(ctx.nCellsWithGhosts()));
    Array<T> a;
    a.assign(x);
    ctx.fillGhosts(a.data());
    x = a.toHost();
    // (processor values held since the field's last evaluation, see bound())
    if (field.ghostsFrozen()) x = field.internal().toHost();
    const label nInt = ctx.nInternalFaces();
    const auto& ghostStart = ctx.mesh().couplings().patchGhostStart;
    for (std::size_t i = 0; i < patches.size(); ++i) {
        if (patches[i].type != "processor" && patches[i].type != "processorCyclic") continue;
        const std::size_t g0 = static_cast<std::size_t>(ctx.nCells() + ghostStart[i]);
        for (label f = 0; f < patches[i].size; ++f)
            b[static_cast<std::size_t>(patches[i].start - nInt + f)] = x[g0 + static_cast<std::size_t>(f)];
    }
    return b;
}

// v2412/v2606 externalWallHeatFluxTemperature write(): mode, the
// temperatureCoupledBase entries, Q/q/h/Ta, the coefficient mode's
// relaxation (< 1), emissivity (> 0) and layers, qr (with qrRelaxation and
// qrPrevious when not none), then refValue, refGradient and valueFraction.
// Entries it does not write are left out.
void writeV2412ExternalWall(io::PatchFieldData& pd, const fv::MixedPatchField<scalar>& m) {
    const io::Dictionary& in = pd.dict;
    io::Dictionary out;
    const auto copy = [&](const char* key) {
        const io::Entry* e = in.findEntry(key, false, false, false);
        if (!e) return false;
        if (e->isDict())
            out.set(key, e->dict());
        else
            out.set(key, e->stream());
        return true;
    };
    const auto number = [&](const char* key, double deflt) {
        const io::Entry* e = in.findEntry(key, false, false, false);
        return e ? in.get<double>(key) : deflt;
    };
    copy("type");
    copy("patchType");
    std::string mode;
    if (const io::Entry* e = in.findEntry("mode", false, false, false); e && e->isStream())
        mode = in.get<std::string>("mode");
    else
        mode = in.findEntry("Q", false, false, false)   ? "power"
               : in.findEntry("q", false, false, false) ? "flux"
                                                        : "coefficient";
    out.setText("mode", mode);
    for (const char* k : {"kappaMethod", "kappa", "alphaAni", "alpha", "kappaValue", "alphaValue", "Q", "q", "h", "Ta"})
        copy(k);
    if (mode == "coefficient") {
        if (number("relaxation", 1) < 1) copy("relaxation");
        if (number("emissivity", 0) > 0) copy("emissivity");
        copy("thicknessLayers");
        copy("kappaLayers");
    }
    std::string qr = "none";
    if (const io::Entry* e = in.findEntry("qr", false, false, false); e && e->isStream())
        qr = in.get<std::string>("qr");
    out.setText("qr", qr);
    if (qr != "none") {
        if (!copy("qrRelaxation")) out.setText("qrRelaxation", "1");
        copy("qrPrevious");
    }
    const auto text = [](const std::vector<scalar>& v) {
        char buf[64];
        bool same = true;
        for (std::size_t k = 1; k < v.size(); ++k) same = same && v[k] == v[0];
        if (v.empty() || same) {
            std::snprintf(buf, sizeof(buf), "uniform %.17g", v.empty() ? 0.0 : static_cast<double>(v[0]));
            return std::string(buf);
        }
        std::string t = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
        for (std::size_t k = 0; k < v.size(); ++k) {
            std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", static_cast<double>(v[k]));
            t += buf;
        }
        return t + ")";
    };
    out.setText("refValue", text(m.refValue().toHost()));
    out.setText("refGradient", text(m.refGrad().toHost()));
    out.setText("valueFraction", text(m.valueFraction().toHost()));
    pd.dict = std::move(out);
}

namespace {
// "uniform x" or "nonuniform List<scalar> N(...)" (the writer reformats the
// numbers at the write precision).
std::string scalarListText(const std::vector<scalar>& v) {
    char buf[64];
    bool same = true;
    for (std::size_t k = 1; k < v.size(); ++k) same = same && v[k] == v[0];
    if (v.empty() || same) {
        std::snprintf(buf, sizeof(buf), "%.17g", v.empty() ? 0.0 : static_cast<double>(v[0]));
        return std::string("uniform ") + buf;
    }
    std::string t = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    for (std::size_t k = 0; k < v.size(); ++k) {
        std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", static_cast<double>(v[k]));
        t += buf;
    }
    return t + ")";
}

// OpenFOAM 13/14 coupledTemperature: type, refValue, refGradient,
// valueFraction, value, then the condition's own entries (OpenFOAM 14's
// `h` with kappa as a dimensioned value and its layer lists typed).
void writeCoupledTemperatureEntries(io::PatchFieldData& pd, const fv::MixedPatchField<scalar>& m) {
    io::Dictionary own;
    for (const io::Entry* e : pd.dict.entries()) {
        const std::string& k = e->keyword();
        if (k == "type" || k == "value" || k == "refValue" || k == "refGradient" || k == "valueFraction") continue;
        if (e->isDict())
            own.set(k, e->dict());
        else
            own.set(k, e->stream());
    }
    if (io::foundationVersion() >= 14) {
        if (io::Dictionary* h = own.findDict("h")) {
            if (const io::Entry* e = h->findEntry("kappa"); e && !e->isDict()) {
                const auto& ts = e->stream();
                int nNum = 0, nOther = 0;
                double v = 0;
                for (const io::Token& t : ts) {
                    if (t.type == io::Token::Type::Scalar || t.type == io::Token::Type::Label) {
                        ++nNum;
                        v = t.type == io::Token::Type::Scalar ? t.scalarValue : static_cast<double>(t.labelValue);
                    } else if (!t.isPunct(';')) {
                        ++nOther;
                    }
                }
                if (nNum == 1 && nOther == 0) {
                    char buf[64];
                    std::snprintf(buf, sizeof(buf), "%.17g", v);
                    h->setText("kappa", std::string("[1 1 -3 -1 0 0 0] ") + buf);
                }
            }
            for (const char* key : {"thicknessLayers", "kappaLayers"}) {
                if (!h->found(key)) continue;
                const std::vector<double> v = h->get<std::vector<double>>(key);
                std::vector<scalar> sv(v.begin(), v.end());
                std::string t = scalarListText(sv);
                if (t.rfind("uniform ", 0) == 0 || sv.size() == 1) {
                    char buf[64];
                    t = "List<scalar> " + std::to_string(sv.size()) + "(";
                    for (std::size_t k = 0; k < sv.size(); ++k) {
                        std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", static_cast<double>(sv[k]));
                        t += buf;
                    }
                    t += ")";
                } else {
                    t = t.substr(std::string("nonuniform ").size());
                }
                h->setText(key, t);
            }
        }
    }
    io::Dictionary d;
    d.setText("type", pd.type);
    d.setText("refValue", scalarListText(m.refValue().toHost()));
    d.setText("refGradient", scalarListText(m.refGrad().toHost()));
    d.setText("valueFraction", scalarListText(m.valueFraction().toHost()));
    pd.dict = std::move(d);
    pd.trailing = std::move(own);
}
}  // namespace

template <class T>
io::FieldData toFieldData(const fv::VolField<T>& field, const io::FieldData& original) {
    io::FieldData out = original;
    out.name = field.name();
    out.internalUniform = false;
    out.internal.clear();
    for (const T& v : field.internalToHost()) appendDoubles(out.internal, v);
    const std::vector<T> b = writtenBoundary(field);
    const auto& patches = field.context().patches();
    const label nInt = field.context().nInternalFaces();
    for (std::size_t i = 0; i < patches.size() && i < out.patches.size(); ++i) {
        io::PatchFieldData& pd = out.patches[i];
        const fv::PatchField<T>& pf = field.patchField(static_cast<label>(i));
        if (pd.type.empty()) pd.type = pf.type();
        // OpenFOAM 13's moving non-conformal couples: the error patches of
        // a moving wall's velocity are movingWallSlipVelocity.
        if (patches[i].type == "nonConformalError" && pf.type() != pd.type && !isConstraint(pf.type())) {
            pd.type = pf.type();
            pd.dict.setText("type", pf.type());
            pd.dict.setText("patchType", "nonConformalError");
        }
        pd.hasValue = writesValue(pd.type);
        pd.valueUniform = false;
        pd.value.clear();
        if (pd.hasValue) {
            for (label f = 0; f < volWrittenSize(field.context(), i); ++f)
                appendDoubles(pd.value, b[patches[i].start - nInt + f]);
        }
        // The plenum state of plenumPressure (v1912 writes it back).
        if constexpr (std::is_same_v<T, scalar>) {
            if (const auto* pp = dynamic_cast<const fv::PlenumPressurePatchField*>(&pf)) {
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%.17g", static_cast<double>(pp->plenumDensity()));
                pd.dict.setText("plenumDensity", buf);
                std::snprintf(buf, sizeof(buf), "%.17g", static_cast<double>(pp->plenumTemperature()));
                pd.dict.setText("plenumTemperature", buf);
            }
        }
        // OpenFOAM 13's codedFixedValue writes fixedValue's part (type,
        // value) before its code entries.
        pd.valueAfterType = io::foundationDialect() && pd.type == "codedFixedValue";
        // State written back by the condition (syringePressure's ams).
        for (const auto& [key, text] : pf.stateEntries()) pd.dict.setText(key, text);
        for (const std::string& key : pf.droppedEntries()) pd.dict.remove(key);
        if constexpr (std::is_same_v<T, scalar>) {
            if (pd.type == "externalWallHeatFluxTemperature" && io::v2412Dialect() && !io::foundationDialect())
                if (const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf))
                    writeV2412ExternalWall(pd, *m);
        }
        // OpenFOAM 13/14 coupledTemperature writes its mixed coefficients
        // and value first (mixedFvPatchField::write), then its own entries.
        if constexpr (std::is_same_v<T, scalar>) {
            if (pd.type == "coupledTemperature" && io::foundationDialect()) {
                if (const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf))
                    writeCoupledTemperatureEntries(pd, *m);
            }
        }
        // Gradient set by the solver (fixedFluxPressure; fixedGradient set by
        // humidityTemperatureCoupledMixed) is written back.
        if (pd.type == "fixedFluxPressure" || pd.type == "fixedGradient" ||
            pd.type == "fixedFluxExtrapolatedPressure" || pd.type == "constantAlphaContactAngle" ||
            pd.type == "timeVaryingAlphaContactAngle" || pd.type == "dynamicAlphaContactAngle" ||
            pd.type == "freeSurfaceVelocity" || (pd.type == "contactAngle" && io::foundationDialect())) {
            if (const auto* m = dynamic_cast<const fv::MixedPatchField<T>*>(&pf)) {
                const auto g = m->refGrad().toHost();
                std::vector<double> gd;
                for (const T& v : g) appendDoubles(gd, v);
                std::string text;
                constexpr std::size_t nc = static_cast<std::size_t>(FieldTraits<T>::nComponents);
                bool same = true;
                for (std::size_t k = nc; k < gd.size(); ++k) same = same && gd[k] == gd[k % nc];
                char buf[64];
                // One value: "x" (scalar) or "(x y z)".
                auto tuple = [&](std::size_t i) {
                    std::string t = nc == 1 ? "" : "(";
                    for (std::size_t c = 0; c < nc; ++c) {
                        std::snprintf(buf, sizeof(buf), c ? " %.17g" : "%.17g", g.empty() ? 0.0 : gd[i * nc + c]);
                        t += buf;
                    }
                    return nc == 1 ? t : t + ")";
                };
                if (g.empty() || same) {
                    text = "uniform " + tuple(0);
                } else {
                    text = std::string("nonuniform List<") + (nc == 1 ? "scalar" : "vector") + "> " +
                           std::to_string(g.size()) + "(";
                    for (std::size_t k = 0; k < g.size(); ++k) text += (k ? " " : "") + tuple(k);
                    text += ")";
                }
                pd.dict.setText("gradient", text);
            }
        }
    }
    return out;
}

template <class T>
io::FieldData toFieldData(const fv::VolField<T>& field, const io::DimensionSet& dims, const std::string& patchType) {
    io::FieldData out;
    out.name = field.name();
    out.className = FieldTraits<T>::nComponents == 1   ? "volScalarField"
                    : FieldTraits<T>::nComponents == 6 ? "volSymmTensorField"
                    : FieldTraits<T>::nComponents == 9 ? "volTensorField"
                                                       : "volVectorField";
    out.nComponents = FieldTraits<T>::nComponents;
    out.dimensions = dims;
    out.internalUniform = false;
    for (const T& v : field.internalToHost()) appendDoubles(out.internal, v);
    const std::vector<T> b = writtenBoundary(field);
    const auto& patches = field.context().patches();
    const label nInt = field.context().nInternalFaces();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        io::PatchFieldData pd;
        pd.name = patches[i].name;
        const std::string ft = field.patchField(static_cast<label>(i)).type();
        // overset patches take overset conditions for every field (OpenFOAM
        // refuses another type there, e.g. in reconstructPar).
        pd.type = isConstraint(patches[i].type) || patches[i].type == "overset" ? patches[i].type
                                                                                : (isConstraint(ft) ? ft : patchType);
        pd.hasValue = writesValue(pd.type);
        pd.valueUniform = false;
        if (pd.hasValue) {
            for (label f = 0; f < volWrittenSize(field.context(), i); ++f)
                appendDoubles(pd.value, b[patches[i].start - nInt + f]);
        }
        out.patches.push_back(std::move(pd));
    }
    return out;
}

fv::surfaceScalarField makeSurfaceField(const fv::FvContext& ctx, const io::FieldData& data) {
    if (data.nComponents != 1) throw std::runtime_error("field " + data.name + ": expected a scalar face field");
    const label nInt = ctx.mesh().nPolyInternalFaces();  // coupled faces come from their patches
    std::vector<scalar> v(static_cast<std::size_t>(ctx.nFaces()), scalar(0));
    const auto in = data.internalValues(static_cast<std::size_t>(nInt));
    for (label f = 0; f < nInt; ++f) v[f] = static_cast<scalar>(in[f]);
    const auto& patches = ctx.patches();
    for (std::size_t i = 0; i < patches.size() && i < data.patches.size(); ++i) {
        if (patches[i].type == "empty") continue;
        const label pi = static_cast<label>(i);
        const auto pv = data.patchValues(i, static_cast<std::size_t>(ctx.mesh().writtenPatchSize(pi)));
        for (std::size_t k = 0; k < pv.size(); ++k) {
            if (k < static_cast<std::size_t>(patches[i].size)) v[patches[i].start + k] = static_cast<scalar>(pv[k]);
            // Coupled patches: the flux of the coupled (internal) face.
            if (ctx.coupledPatch(pi)) v[ctx.mesh().coupledFace(pi, static_cast<label>(k))] = static_cast<scalar>(pv[k]);
        }
    }
    fv::surfaceScalarField phi(ctx, data.name);
    phi.values().assign(v);
    return phi;
}

std::vector<Vec3> readSurfaceVectorValues(const fv::FvContext& ctx, const io::FieldData& data) {
    if (data.nComponents != 3) throw std::runtime_error("field " + data.name + ": expected a vector face field");
    const auto vec = [](const std::vector<double>& d, std::size_t k) {
        return Vec3{static_cast<scalar>(d[3 * k]), static_cast<scalar>(d[3 * k + 1]),
                    static_cast<scalar>(d[3 * k + 2])};
    };
    const label nInt = ctx.mesh().nPolyInternalFaces();
    std::vector<Vec3> v(static_cast<std::size_t>(ctx.nFaces()), Vec3{});
    const auto in = data.internalValues(static_cast<std::size_t>(nInt));
    for (label f = 0; f < nInt; ++f) v[f] = vec(in, static_cast<std::size_t>(f));
    const auto& patches = ctx.patches();
    for (std::size_t i = 0; i < patches.size() && i < data.patches.size(); ++i) {
        if (patches[i].type == "empty") continue;
        const label pi = static_cast<label>(i);
        const auto pv = data.patchValues(i, static_cast<std::size_t>(ctx.mesh().writtenPatchSize(pi)));
        for (std::size_t k = 0; k < pv.size() / 3; ++k) {
            if (k < static_cast<std::size_t>(patches[i].size)) v[patches[i].start + k] = vec(pv, k);
            if (ctx.coupledPatch(pi)) v[ctx.mesh().coupledFace(pi, static_cast<label>(k))] = vec(pv, k);
        }
    }
    return v;
}

template <class T>
io::FieldData surfaceFieldData(const fv::FvContext& ctx, const std::string& name, const std::vector<T>& v,
                               const io::DimensionSet& dims) {
    io::FieldData out;
    out.name = name;
    out.className = FieldTraits<T>::nComponents == 1 ? "surfaceScalarField" : "surfaceVectorField";
    out.nComponents = FieldTraits<T>::nComponents;
    out.dimensions = dims;
    // OpenFOAM (v1712 on) marks fluxes oriented, and v2412's decomposePar
    // negates only oriented fields on the processor faces whose owner
    // side changes: without it a decomposed restart reads phi and meshPhi
    // with the wrong sign there.
    if (FieldTraits<T>::nComponents == 1 && !io::foundationDialect()) {
        static const std::array<double, 7> vol{0, 3, -1, 0, 0, 0, 0}, mass{1, 0, -1, 0, 0, 0, 0};
        if (dims.exponents == vol || dims.exponents == mass) out.extra.setText("oriented", "oriented");
    }
    out.internalUniform = false;
    // Internal faces of the polyMesh only; coupled faces are written as
    // their patches' values.
    for (label f = 0; f < ctx.mesh().nPolyInternalFaces(); ++f) appendDoubles(out.internal, v[f]);
    const auto& patches = ctx.patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const Patch& p = patches[i];
        io::PatchFieldData pd;
        pd.name = p.name;
        // v1912 has no cyclicPeriodicAMI face-field type: its patches take
        // cyclicAMI (as the volume fields).
        pd.type = p.type == "cyclicPeriodicAMI" ? "cyclicAMI" : isConstraint(p.type) ? p.type : "calculated";
        pd.hasValue = p.type != "empty";
        pd.valueUniform = false;
        if (pd.hasValue) {
            const label pi = static_cast<label>(i);
            const label s0 = ctx.coupledPatch(pi) ? ctx.mesh().coupledFace(pi, 0) : p.start;
            for (label k = 0; k < ctx.mesh().writtenPatchSize(pi); ++k) appendDoubles(pd.value, v[s0 + k]);
        }
        out.patches.push_back(std::move(pd));
    }
    return out;
}

io::FieldData toFieldData(const fv::surfaceScalarField& phi, const io::DimensionSet& dims) {
    io::FieldData out = surfaceFieldData<scalar>(phi.context(), phi.name(), phi.toHost(), dims);
    // OpenFOAM v1912/v2412 mark face fluxes (the fields made from the face
    // area vectors: phi, meshPhi, alphaPhi, phiHbyA, ...) "oriented" and
    // write the mark after the dimensions; OpenFOAM 13 has no such mark.
    // (Interpolated, unoriented face fields take it off.)
    if (!io::foundationDialect()) out.extra.setText("oriented", "oriented");
    return out;
}

io::FieldData toFieldData(const fv::FvContext& ctx, const std::string& name, const Array<Vec3>& faceValues,
                          const io::DimensionSet& dims) {
    return surfaceFieldData<Vec3>(ctx, name, faceValues.toHost(), dims);
}

namespace {
// The old level takes only values: settings its patch entries repeat
// (wall-function coefficients, ...) are not unread.
void markAllUsed(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markAllUsed(e->dict());
    }
}
}  // namespace

template <class T>
void holdReadProcessorValues(fv::VolField<T>& f, const io::FieldData& data) {
    // Collective (a ghost exchange): decided alike on every process, also
    // one without coupled faces that have values.
    if (!dist::active() || io::v2412Dialect() || parallel::max(f.ghostsHeldAtOwn() ? scalar(1) : scalar(0)) > 0)
        return;
    if (const char* e = std::getenv("VELA_PROCESSOR_V1912"); e && std::string(e) == "0") return;
    const FvMesh& fm = f.context().mesh();
    const Couplings& cp = fm.couplings();
    std::vector<label> faces;
    std::vector<T> values;
    for (std::size_t p = 0; p < cp.patchNeighbProc.size() && p < data.patches.size(); ++p) {
        if (cp.patchNeighbProc[p] < 0 || !data.patches[p].hasValue) continue;
        const label n = f.context().patches()[p].size;
        const std::vector<T> v = toValues<T>(data.patchValues(p, static_cast<std::size_t>(n)));
        for (label i = 0; i < n; ++i) {
            faces.push_back(fm.coupledFace(static_cast<label>(p), i));
            values.push_back(v[static_cast<std::size_t>(i)]);
        }
    }
    if (parallel::max(faces.empty() ? scalar(0) : scalar(1)) > 0) f.holdGhostsUntilEvaluated(Array<label>(faces), values);
}

template <class T>
fv::VolField<T> makeOldTimeField(const fv::FvContext& ctx, const io::FieldData& data0) {
    fv::VolField<T> f0 = makeVolField<T>(ctx, data0);
    markAllUsed(data0.boundaryField);
    for (const io::PatchFieldData& pd : data0.patches) markAllUsed(pd.dict);
    // OpenFOAM's old level keeps the written patch values as they are
    // (a condition's construction may compute others, e.g. from the flux).
    std::vector<T> b = f0.boundaryToHost();
    const auto& patches = ctx.patches();
    const label nInt = ctx.nInternalFaces();
    for (std::size_t i = 0; i < patches.size() && i < data0.patches.size(); ++i) {
        const io::PatchFieldData& pd = data0.patches[i];
        if (!pd.hasValue || patches[i].type == "processor" || patches[i].type == "processorCyclic") continue;
        const std::vector<T> v = toValues<T>(data0.patchValues(i, static_cast<std::size_t>(patches[i].size)));
        for (std::size_t f = 0; f < v.size() && f < static_cast<std::size_t>(patches[i].size); ++f)
            b[static_cast<std::size_t>(patches[i].start - nInt) + f] = v[f];
    }
    f0.boundary().assign(b);
    f0.updateGhosts();
    holdReadProcessorValues(f0, data0);
    return f0;
}

template <class T>
void seedOldTime(fv::VolField<T>& field, const io::FieldData& data0) {
    const fv::VolField<T> f0 = makeOldTimeField<T>(field.context(), data0);
    field.setRestartOldTime(f0.internal(), f0.boundary());
    field.context().registry().setRestartOldBoundary(field.name(),
                                                     std::make_shared<const Array<T>>(f0.boundary().clone()));
}

template <class T>
io::FieldData toOldTimeFieldData(const fv::VolField<T>& field, const io::FieldData& written) {
    return toOldTimeFieldData(field, written, field.oldTime(), field.oldTimeBoundary());
}

template <class T>
io::FieldData toOldTimeFieldData(const fv::VolField<T>& field, const io::FieldData& written,
                                 const Array<T>& oldInternal, const Array<T>& oldBoundary) {
    const fv::FvContext& ctx = field.context();
    io::FieldData out = written;
    out.name = field.name() + "_0";
    out.internalUniform = false;
    out.internal.clear();
    std::vector<T> x = oldInternal.toHost();
    x.resize(static_cast<std::size_t>(ctx.nCells()));
    for (const T& v : x) appendDoubles(out.internal, v);
    std::vector<T> b = oldBoundary.toHost();
    const auto& patches = ctx.patches();
    bool processor = false;
    for (const Patch& p : patches) processor = processor || p.type == "processor" || p.type == "processorCyclic";
    if (processor) {
        // Processor faces carry the neighbour's old value (writtenBoundary).
        // Held ones are those of the old level itself.
        const bool held = field.oldGhostsHeld() && oldInternal.size() >= ctx.nCellsWithGhosts();
        if (held) {
            x = oldInternal.toHost();
        } else {
            x.resize(static_cast<std::size_t>(ctx.nCellsWithGhosts()));
            Array<T> a;
            a.assign(x);
            ctx.fillGhosts(a.data());
            x = a.toHost();
        }
        const auto& ghostStart = ctx.mesh().couplings().patchGhostStart;
        const label nInt0 = ctx.nInternalFaces();
        for (std::size_t i = 0; i < patches.size(); ++i) {
            if (patches[i].type != "processor" && patches[i].type != "processorCyclic") continue;
            const std::size_t g0 = static_cast<std::size_t>(ctx.nCells() + ghostStart[i]);
            for (label f = 0; f < patches[i].size; ++f)
                b[static_cast<std::size_t>(patches[i].start - nInt0 + f)] = x[g0 + static_cast<std::size_t>(f)];
        }
    }
    const label nInt = ctx.nInternalFaces();
    for (std::size_t i = 0; i < patches.size() && i < out.patches.size(); ++i) {
        io::PatchFieldData& pd = out.patches[i];
        if (!pd.hasValue) continue;
        pd.valueUniform = false;
        pd.value.clear();
        for (label f = 0; f < volWrittenSize(field.context(), i); ++f)
            appendDoubles(pd.value, b[patches[i].start - nInt + f]);
    }
    return out;
}

template <class T>
io::FieldData cellFieldData(const fv::FvContext& ctx, const std::string& name, const io::DimensionSet& dims,
                            const std::vector<T>& cells, const std::vector<T>& boundary) {
    io::FieldData out;
    out.name = name;
    out.className = FieldTraits<T>::nComponents == 1   ? "volScalarField"
                    : FieldTraits<T>::nComponents == 3 ? "volVectorField"
                    : FieldTraits<T>::nComponents == 6 ? "volSymmTensorField"
                                                       : "volTensorField";
    out.nComponents = FieldTraits<T>::nComponents;
    out.dimensions = dims;
    out.internalUniform = false;
    for (label c = 0; c < ctx.nCells(); ++c) appendDoubles(out.internal, cells[static_cast<std::size_t>(c)]);
    const auto& patches = ctx.patches();
    const label nInt = ctx.nInternalFaces();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        io::PatchFieldData pd;
        pd.name = patches[i].name;
        pd.type = isConstraint(patches[i].type) ? patches[i].type : "calculated";
        pd.hasValue = writesValue(pd.type);
        pd.valueUniform = false;
        if (pd.hasValue) {
            for (label f = 0; f < patches[i].size; ++f) {
                const auto k = static_cast<std::size_t>(patches[i].start - nInt + f);
                appendDoubles(pd.value, k < boundary.size() ? boundary[k] : T{});
            }
        }
        out.patches.push_back(std::move(pd));
    }
    return out;
}

template <class T>
void readCellFieldValues(const fv::FvContext& ctx, const io::FieldData& data, std::vector<T>& cells,
                         std::vector<T>& boundary) {
    constexpr int nc = FieldTraits<T>::nComponents;
    if (data.nComponents != nc) throw std::runtime_error("field " + data.name + ": wrong number of components");
    const auto at = [](const std::vector<double>& d, std::size_t k) {
        T v{};
        scalar* x = reinterpret_cast<scalar*>(&v);
        for (int j = 0; j < nc; ++j) x[j] = static_cast<scalar>(d[nc * k + static_cast<std::size_t>(j)]);
        return v;
    };
    const auto in = data.internalValues(static_cast<std::size_t>(ctx.nCells()));
    cells.assign(static_cast<std::size_t>(ctx.nCells()), T{});
    for (std::size_t c = 0; c < cells.size(); ++c) cells[c] = at(in, c);
    const label nInt = ctx.nInternalFaces();
    boundary.assign(static_cast<std::size_t>(ctx.nBoundaryFaces()), T{});
    const auto& patches = ctx.patches();
    for (std::size_t i = 0; i < patches.size() && i < data.patches.size(); ++i) {
        if (patches[i].type == "empty") continue;
        const auto pv = data.patchValues(i, static_cast<std::size_t>(patches[i].size));
        for (std::size_t k = 0; k < pv.size() / nc; ++k)
            boundary[static_cast<std::size_t>(patches[i].start - nInt) + k] = at(pv, k);
    }
}

template io::FieldData cellFieldData<scalar>(const fv::FvContext&, const std::string&, const io::DimensionSet&,
                                             const std::vector<scalar>&, const std::vector<scalar>&);
template io::FieldData cellFieldData<Vec3>(const fv::FvContext&, const std::string&, const io::DimensionSet&,
                                           const std::vector<Vec3>&, const std::vector<Vec3>&);
template void readCellFieldValues<scalar>(const fv::FvContext&, const io::FieldData&, std::vector<scalar>&,
                                          std::vector<scalar>&);
template void readCellFieldValues<Vec3>(const fv::FvContext&, const io::FieldData&, std::vector<Vec3>&,
                                        std::vector<Vec3>&);
template io::FieldData cellFieldData<SymmTensor>(const fv::FvContext&, const std::string&, const io::DimensionSet&,
                                                 const std::vector<SymmTensor>&, const std::vector<SymmTensor>&);
template void readCellFieldValues<SymmTensor>(const fv::FvContext&, const io::FieldData&, std::vector<SymmTensor>&,
                                              std::vector<SymmTensor>&);
template fv::VolField<scalar> makeVolField<scalar>(const fv::FvContext&, const io::FieldData&);
template fv::VolField<scalar> makeOldTimeField<scalar>(const fv::FvContext&, const io::FieldData&);
template fv::VolField<Vec3> makeOldTimeField<Vec3>(const fv::FvContext&, const io::FieldData&);
template void holdReadProcessorValues<scalar>(fv::VolField<scalar>&, const io::FieldData&);
template void holdReadProcessorValues<Vec3>(fv::VolField<Vec3>&, const io::FieldData&);
template void seedOldTime<scalar>(fv::VolField<scalar>&, const io::FieldData&);
template void seedOldTime<Vec3>(fv::VolField<Vec3>&, const io::FieldData&);
template io::FieldData toOldTimeFieldData<scalar>(const fv::VolField<scalar>&, const io::FieldData&);
template io::FieldData toOldTimeFieldData<Vec3>(const fv::VolField<Vec3>&, const io::FieldData&);
template io::FieldData toOldTimeFieldData<scalar>(const fv::VolField<scalar>&, const io::FieldData&,
                                                  const Array<scalar>&, const Array<scalar>&);
template fv::VolField<Vec3> makeVolField<Vec3>(const fv::FvContext&, const io::FieldData&);
template io::FieldData toFieldData<scalar>(const fv::VolField<scalar>&, const io::FieldData&);
template io::FieldData toFieldData<Vec3>(const fv::VolField<Vec3>&, const io::FieldData&);
template io::FieldData toFieldData<scalar>(const fv::VolField<scalar>&, const io::DimensionSet&, const std::string&);
template io::FieldData toFieldData<Vec3>(const fv::VolField<Vec3>&, const io::DimensionSet&, const std::string&);
template fv::VolField<SymmTensor> makeVolField<SymmTensor>(const fv::FvContext&, const io::FieldData&);
template fv::VolField<SymmTensor> makeOldTimeField<SymmTensor>(const fv::FvContext&, const io::FieldData&);
template void seedOldTime<SymmTensor>(fv::VolField<SymmTensor>&, const io::FieldData&);
template io::FieldData toOldTimeFieldData<SymmTensor>(const fv::VolField<SymmTensor>&, const io::FieldData&);
template io::FieldData toFieldData<SymmTensor>(const fv::VolField<SymmTensor>&, const io::FieldData&);
template io::FieldData toFieldData<SymmTensor>(const fv::VolField<SymmTensor>&, const io::DimensionSet&,
                                               const std::string&);
template io::FieldData toFieldData<Tensor>(const fv::VolField<Tensor>&, const io::DimensionSet&, const std::string&);

void correctBoundaryKeepingFixedFluxValues(fv::volScalarField& p) {
    const Array<scalar> saved = p.boundary().clone();
    // After a topology change, conditions that do not set their values on
    // update keep the mapped ones (a merged face: the mean of its parts)
    // until the field is next evaluated, as OpenFOAM's: the explicit terms
    // assembled before the solve (the laplacian's non-orthogonal
    // correction, grad(p_rgh)) see them.
    std::vector<char> keep(static_cast<std::size_t>(p.nPatches()), 0);
    for (label i = 0; i < p.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = p.patchField(i);
        keep[static_cast<std::size_t>(i)] = pf.valueStillMapped() && !pf.valueSetOnUpdate();
    }
    p.correctBoundaryConditions();
    for (label i = 0; i < p.nPatches(); ++i) {
        fv::PatchField<scalar>& pf = p.patchField(i);
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&pf);
        // OpenFOAM 13's constrainPressure only sets the fixedFluxPressure
        // gradients: those patches and zeroGradient ones keep the values
        // they had (a zeroGradient patch keeps an assigned value, such as
        // p_rgh = p - rho*gh at the start, until the pressure solution
        // evaluates it; the non-orthogonal correction's gradient sees it).
        // Nor does it evaluate a freestreamPressure patch: its file values
        // stay until the solution (mixed conditions ignore assignment).
        const bool keepThis =
            keep[static_cast<std::size_t>(i)] || (mp && fv::isFixedFluxPressure(*mp)) ||
            (io::foundationDialect() && (pf.type() == "zeroGradient" || pf.type() == "freestreamPressure"));
        if (!keepThis || pf.size() == 0) continue;
        const label b0 = pf.boundaryStart();
        const scalar* sv = saved.data();
        scalar* pb = p.boundary().data();
        parallel_for(pf.size(), VELA_LAMBDA(label k) { pb[b0 + k] = sv[b0 + k]; });
    }
}

}  // namespace vela::solvers
