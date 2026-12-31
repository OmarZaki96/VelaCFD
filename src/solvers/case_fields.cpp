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
// `ncc` (when given) receives, per patch, the values OpenFOAM 13/14 write
// on a non-conformal couple's processor patches (nonConformalProcessorCyclic):
// those of the cells across its stitched faces, as held since the field's
// last evaluation; empty for other patches.
template <class T>
std::vector<T> writtenBoundary(const fv::VolField<T>& field, std::vector<std::vector<T>>* ncc = nullptr) {
    std::vector<T> b = field.boundaryToHost();
    const fv::FvContext& ctx = field.context();
    const auto& patches = ctx.patches();
    const auto& cpl = ctx.mesh().couplings();
    const char* nccForms = std::getenv("VELA_NCC_PROCESSOR_FORMS");
    const bool nccWrite = ncc && !cpl.stitchedPatchSize.empty() && !(nccForms && std::string(nccForms) == "0");
    if (ncc) ncc->assign(patches.size(), {});
    bool processor = false;
    for (std::size_t i = 0; i < patches.size(); ++i)
        processor = processor || patches[i].type == "processor" || patches[i].type == "processorCyclic" ||
                    (nccWrite && patches[i].type == "nonConformalProcessorCyclic" && cpl.patchGhostStart[i] >= 0);
    // fillGhosts is collective (cyclicAMI halos reach other processes too):
    // every process takes part when any has processor patches, also one that
    // is joined to the others only through a cyclicAMI.
    if (parallel::max(processor ? scalar(1) : scalar(0)) == 0) return b;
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
    if (nccWrite)
        for (std::size_t i = 0; i < patches.size(); ++i) {
            if (patches[i].type != "nonConformalProcessorCyclic" || ghostStart[i] < 0) continue;
            const std::size_t g0 = static_cast<std::size_t>(ctx.nCells() + ghostStart[i]);
            for (label f = 0; f < cpl.stitchedPatchSize[i]; ++f)
                (*ncc)[i].push_back(x[g0 + static_cast<std::size_t>(f)]);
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
    for (const char* k : {"kappaMethod", "kappa", "alphaAni", "alpha", "kappaValue", "alphaValue"}) copy(k);
    // Q and Ta are Function1s, q and h PatchFunction1s, written by their
    // writeData(): a plain number is a Constant ("constant x"); a
    // PatchFunction1's "uniform x" is a uniform ConstantField, written
    // "constant x" too. Other forms are copied.
    for (const char* k : {"Q", "q", "h", "Ta"}) {
        const io::Entry* e = in.findEntry(k, false, false, false);
        if (!e) continue;
        if (!e->isStream()) {  // a dictionary form (coded, table file, ...)
            copy(k);
            continue;
        }
        const io::TokenList& t = e->stream();
        const bool patchFunction = k[0] == 'q' || k[0] == 'h';
        if (t.size() == 1 && t[0].isNumber())
            out.setText(k, "constant " + t[0].toString());
        else if (patchFunction && t.size() == 2 && t[0].isWord("uniform") && t[1].isNumber())
            out.setText(k, "constant " + t[1].toString());
        else
            copy(k);
    }
    // Lists by List::writeEntry: "List<scalar> N(...)".
    const auto list = [&](const char* key) {
        const io::Entry* e = in.findEntry(key, false, false, false);
        if (!e) return;
        const std::vector<double> v = in.get<std::vector<double>>(key);
        io::TokenList t{io::Token::makeWord("List<scalar>"), io::Token::makeLabel(static_cast<std::int64_t>(v.size()))};
        t.push_back(io::Token::makePunct('('));
        t.back().glued = true;
        for (double x : v) t.push_back(io::Token::makeScalar(x));
        t.push_back(io::Token::makePunct(')'));
        out.set(key, t);
    };
    if (mode == "coefficient") {
        if (number("relaxation", 1) < 1) copy("relaxation");
        if (number("emissivity", 0) > 0) copy("emissivity");
        list("thicknessLayers");
        list("kappaLayers");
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

// v2412/v2606 write() of the common wall functions: type (patchType),
// then nutWallFunction's U and the coefficients that differ from 0.09,
// 0.41 and 9.8 and wallFunctionBlenders' blending (n with binomial) for
// nutk/nutU; blending, lowReCorrection (if true) or beta1 (if not
// 0.075) and the coefficients for epsilon/omega. The blending defaults are
// those of each condition (omega binomial with n 2, nut stepwise with n 4,
// epsilon stepwise with n 2). Other entries are left out.
bool writeV2412WallFunction(io::PatchFieldData& pd) {
    const bool nut = pd.type == "nutkWallFunction" || pd.type == "nutUWallFunction";
    const bool eps = pd.type == "epsilonWallFunction", omega = pd.type == "omegaWallFunction";
    if (!nut && !eps && !omega) return false;
    const io::Dictionary& in = pd.dict;
    io::Dictionary out;
    const auto copy = [&](const char* key) {
        const io::Entry* e = in.findEntry(key, false, false, false);
        if (!e || e->isDict()) return false;
        out.set(key, e->stream());
        return true;
    };
    const auto differs = [&](const char* key, double deflt) {
        const io::Entry* e = in.findEntry(key, false, false, false);
        if (e && e->isStream() && in.get<double>(key) != deflt) out.set(key, e->stream());
    };
    const auto coeffs = [&] {
        differs("Cmu", 0.09);
        differs("kappa", 0.41);
        differs("E", 9.8);
    };
    const auto blenders = [&](const char* deflt, double nDeflt) {
        std::string b = deflt;
        if (const io::Entry* e = in.findEntry("blending", false, false, false); e && e->isStream())
            b = in.get<std::string>("blending");
        out.setText("blending", b);
        if (b == "binomial") {
            if (!copy("n")) {
                char buf[32];
                std::snprintf(buf, sizeof(buf), "%g", nDeflt);
                out.setText("n", buf);
            }
        }
    };
    copy("type");
    copy("patchType");
    if (nut) {
        copy("U");
        coeffs();
        blenders("stepwise", 4);
    } else if (eps) {
        blenders("stepwise", 2);
        if (const io::Entry* e = in.findEntry("lowReCorrection", false, false, false);
            e && e->isStream() && in.get<bool>("lowReCorrection"))
            out.set("lowReCorrection", e->stream());
        coeffs();
    } else {
        blenders("binomial", 2);
        differs("beta1", 0.075);
        coeffs();
    }
    pd.dict = std::move(out);
    return true;
}

// v1912/v2412/v2606 write() of conditions whose written entries differ
// from what the case gave: alphatWallFunction's Prt (v1912 always; v2412
// only if not 0.85), the mixing-length inlets' mixingLength, phi and k,
// the intensity inlet's U and phi (only if not the default names), and the
// radiation mixed conditions (greyDiffusiveRadiation, wideBand...,
// Marshak...): their solver-set refValue, refGradient, valueFraction (and
// v2412's source 0), then the value and T if not "T" (Trad for the
// fixed-temperature Marshak). OpenFOAM 13/14 are not handled here.
void writeEsiDerivedForms(io::PatchFieldData& pd, const fv::PatchField<scalar>& pf) {
    const io::Dictionary& in = pd.dict;
    const auto copyTo = [&](io::Dictionary& out, const char* key) {
        const io::Entry* e = in.findEntry(key, false, false, false);
        if (!e) return false;
        if (e->isDict())
            out.set(key, e->dict());
        else
            out.set(key, e->stream());
        return true;
    };
    const auto word = [&](const char* key, const char* deflt) {
        const io::Entry* e = in.findEntry(key, false, false, false);
        return e && e->isStream() ? in.get<std::string>(key) : std::string(deflt);
    };
    const bool v2412 = io::esiVersion() >= 2412;
    const std::string& t = pd.type;
    if (t == "compressible::alphatWallFunction" || t == "alphatWallFunction") {
        const io::Entry* e = in.findEntry("Prt", false, false, false);
        const double prt = e && e->isStream() ? in.get<double>("Prt") : 0.85;
        io::Dictionary out;
        copyTo(out, "type");
        copyTo(out, "patchType");
        if (!v2412 || prt != 0.85) {
            if (e && e->isStream())
                out.set("Prt", e->stream());
            else
                out.setText("Prt", "0.85");
        }
        pd.dict = std::move(out);
        return;
    }
    if (t == "turbulentMixingLengthFrequencyInlet" || t == "turbulentMixingLengthDissipationRateInlet") {
        io::Dictionary out;
        copyTo(out, "type");
        copyTo(out, "patchType");
        copyTo(out, "mixingLength");
        out.setText("phi", word("phi", "phi"));
        out.setText("k", word("k", "k"));
        pd.dict = std::move(out);
        return;
    }
    if (t == "turbulentIntensityKineticEnergyInlet") {
        io::Dictionary out;
        copyTo(out, "type");
        copyTo(out, "patchType");
        copyTo(out, "intensity");
        if (word("U", "U") != "U") copyTo(out, "U");
        if (word("phi", "phi") != "phi") copyTo(out, "phi");
        pd.dict = std::move(out);
        return;
    }
    // v1912 nutkWallFunction and nutUWallFunction (nutWallFunction::
    // writeLocalEntries): U if given, then Cmu, kappa and E always.
    if ((t == "nutkWallFunction" || t == "nutUWallFunction") && !v2412) {
        io::Dictionary out;
        copyTo(out, "type");
        copyTo(out, "patchType");
        copyTo(out, "U");
        const std::pair<const char*, double> coeffs[] = {{"Cmu", 0.09}, {"kappa", 0.41}, {"E", 9.8}};
        for (const auto& [k, d] : coeffs) {
            const io::Entry* e = in.findEntry(k, false, false, false);
            out.set(k, io::TokenList{io::Token::makeScalar(e && e->isStream() ? in.get<double>(k) : d)});
        }
        pd.dict = std::move(out);
        return;
    }
    // v1912 epsilonWallFunction: lowReCorrection (default false) before the
    // fixedValue entries.
    if (t == "epsilonWallFunction" && !v2412) {
        io::Dictionary out;
        const io::Entry* le = in.findEntry("lowReCorrection", false, false, false);
        const bool low = le && le->isStream() ? in.get<bool>("lowReCorrection") : false;
        out.set("lowReCorrection", io::TokenList{io::Token::makeLabel(low ? 1 : 0)});
        copyTo(out, "type");
        copyTo(out, "patchType");
        pd.dict = std::move(out);
        pd.typeInPlace = true;
        return;
    }
    // v1912 omegaWallFunction: blended (default true) and beta1 (default
    // 0.075) before the fixedValue entries (type, value); nothing else.
    if (t == "omegaWallFunction" && !v2412) {
        io::Dictionary out;
        const io::Entry* be = in.findEntry("blended", false, false, false);
        const bool blended = be && be->isStream() ? in.get<bool>("blended") : true;
        out.set("blended", io::TokenList{io::Token::makeLabel(blended ? 1 : 0)});
        const io::Entry* b1 = in.findEntry("beta1", false, false, false);
        out.set("beta1", io::TokenList{io::Token::makeScalar(b1 && b1->isStream() ? in.get<double>("beta1") : 0.075)});
        copyTo(out, "type");
        copyTo(out, "patchType");
        pd.dict = std::move(out);
        pd.typeInPlace = true;
        return;
    }
    const bool grey = t == "greyDiffusiveRadiation" || t == "wideBandDiffusiveRadiation";
    const bool marshak = t == "MarshakRadiation" || t == "MarshakRadiationFixedTemperature";
    if (!grey && !marshak) return;
    const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf);
    if (!m) return;
    io::Dictionary out;
    copyTo(out, "type");
    copyTo(out, "patchType");
    const std::size_t n = static_cast<std::size_t>(pf.size());
    const auto vals = [&](const std::vector<scalar>& v) {
        std::vector<double> d(v.begin(), v.end());
        if (d.size() == 1 && n != 1) d.assign(n, d[0]);
        return d;
    };
    pd.fieldEntries.clear();
    pd.fieldEntries.emplace_back("refValue", vals(m->refValue().toHost()));
    pd.fieldEntries.emplace_back("refGradient", vals(m->refGrad().toHost()));
    pd.fieldEntries.emplace_back("valueFraction", vals(m->valueFraction().toHost()));
    if (v2412) pd.fieldEntries.emplace_back("source", std::vector<double>(n, 0.0));
    io::Dictionary after;
    if (t == "MarshakRadiationFixedTemperature") {
        copyTo(after, "Trad");
    } else if (word("T", "T") != "T") {
        copyTo(after, "T");
    }
    if (grey && v2412) {
        for (const char* k : {"qRadExt", "qRadExtDir"}) {
            const io::Entry* e = in.findEntry(k, false, false, false);
            if (!e || !e->isStream()) continue;
            bool zero = true;
            for (const io::Token& tk : e->stream())
                if (tk.isNumber() && tk.number() != 0) zero = false;
            if (!zero) after.set(k, e->stream());
        }
    }
    pd.dict = std::move(out);
    pd.trailing = std::move(after);
}

template <class T>
io::FieldData toFieldData(const fv::VolField<T>& field, const io::FieldData& original) {
    io::FieldData out = original;
    out.name = field.name();
    out.internalUniform = false;
    out.internal.clear();
    for (const T& v : field.internalToHost()) appendDoubles(out.internal, v);
    std::vector<std::vector<T>> ncc;
    const std::vector<T> b = writtenBoundary(field, &ncc);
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
        } else if (pd.type == "nonConformalProcessorCyclic" && patches[i].type == pd.type &&
                   field.context().mesh().couplings().patchGhostStart.size() > i &&
                   field.context().mesh().couplings().patchGhostStart[i] >= 0 && i < ncc.size()) {
            pd.hasValue = true;
            for (const T& v : ncc[i]) appendDoubles(pd.value, v);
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
            if (io::v2412Dialect() && !io::foundationDialect()) writeV2412WallFunction(pd);
            if (!io::foundationDialect()) writeEsiDerivedForms(pd, pf);
        }
        // Radiation walls of a restarted case: the coefficients in the file
        // follow the solution (the solver sets them before each solve).
        if constexpr (std::is_same_v<T, scalar>) {
            if ((pd.type == "MarshakRadiation" || pd.type == "MarshakRadiationFixedTemperature") &&
                pd.dict.found("valueFraction"))
                if (const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf)) {
                    pd.dict.setText("refValue", scalarListText(m->refValue().toHost()));
                    pd.dict.setText("valueFraction", scalarListText(m->valueFraction().toHost()));
                }
        }
        // The coupled wall temperatures of v1912 to v2606 write their mixed
        // coefficients, which a restart reads back.
        if constexpr (std::is_same_v<T, scalar>) {
            if (!io::foundationDialect() &&
                (pd.type == fv::coupledTemperatureType() || pd.type == fv::radCoupledTemperatureType()))
                if (const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf)) {
                    pd.dict.setText("refValue", scalarListText(m->refValue().toHost()));
                    pd.dict.setText("refGradient", scalarListText(m->refGrad().toHost()));
                    pd.dict.setText("valueFraction", scalarListText(m->valueFraction().toHost()));
                }
        }
        // OpenFOAM 13/14 coupledTemperature writes its mixed coefficients
        // and value first (mixedFvPatchField::write), then its own entries.
        if constexpr (std::is_same_v<T, scalar>) {
            if (pd.type == "coupledTemperature" && io::foundationDialect()) {
                if (const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf))
                    writeCoupledTemperatureEntries(pd, *m);
            }
        }
        // filmPyrolysisRadiativeCoupledMixed writes its mixed coefficients
        // (mixedFvPatchField::write); a restart's first energy step reads
        // its snGrad from them. (The fvDOM ray conditions write theirs with
        // the radiation written forms above.)
        if constexpr (std::is_same_v<T, scalar>) {
            if (pd.type == "filmPyrolysisRadiativeCoupledMixed") {
                if (const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf)) {
                    io::Dictionary out;
                    if (const io::Entry* e = pd.dict.findEntry("type", false, false, false); e && e->isStream())
                        out.set("type", e->stream());
                    out.setText("refValue", scalarListText(m->refValue().toHost()));
                    out.setText("refGradient", scalarListText(m->refGrad().toHost()));
                    out.setText("valueFraction", scalarListText(m->valueFraction().toHost()));
                    for (const io::Entry* e : pd.dict.entries()) {
                        const std::string& k = e->keyword();
                        if (k == "type" || k == "value" || k == "refValue" || k == "refGradient" || k == "valueFraction") continue;
                        if (e->isDict())
                            out.set(k, e->dict());
                        else
                            out.set(k, e->stream());
                    }
                    pd.dict = std::move(out);
                }
            }
        }
        // Gradient set by the solver (fixedFluxPressure; fixedGradient set by
        // humidityTemperatureCoupledMixed) is written back.
        if (pd.type == "fixedFluxPressure" || pd.type == "fixedGradient" ||
            pd.type == "fixedFluxExtrapolatedPressure" || pd.type == "constantAlphaContactAngle" ||
            pd.type == "timeVaryingAlphaContactAngle" || pd.type == "dynamicAlphaContactAngle" ||
            pd.type == "freeSurfaceVelocity" || (pd.type == "contactAngle" && io::foundationDialect()) ||
            pd.type == "fixedIncidentRadiation") {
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
                // fixedIncidentRadiation (a pyrolysis region's T): written as
                // OpenFOAM writes it, the gradient right after the type; a
                // restart reads it back (without it the wall temperature
                // restarts at the cell's: pyrolysis T 1e-4 off).
                if (pd.type == "fixedIncidentRadiation") {
                    std::vector<std::pair<std::string, io::TokenList>> rest;
                    for (const io::Entry* e : pd.dict.entries())
                        if (e->isStream() && e->keyword() != "type" && e->keyword() != "gradient" &&
                            e->keyword() != "value")
                            rest.emplace_back(e->keyword(), e->stream());
                    for (const auto& [k, t] : rest) pd.dict.remove(k);
                    for (auto& [k, t] : rest) pd.dict.set(k, std::move(t));
                }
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
    std::vector<std::vector<T>> ncc;
    const std::vector<T> b = writtenBoundary(field, &ncc);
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
        } else if (pd.type == "nonConformalProcessorCyclic" && i < ncc.size() &&
                   field.context().mesh().couplings().patchGhostStart.size() > i &&
                   field.context().mesh().couplings().patchGhostStart[i] >= 0) {
            pd.hasValue = true;
            for (const T& v : ncc[i]) appendDoubles(pd.value, v);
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
        // (v1912 to v2312 write an empty patch's face field value too,
        // "nonuniform 0()"; fvsPatchField::write drops it from v2406.)
        pd.hasValue = p.type != "empty" || (!io::foundationDialect() && !io::esiSince(2406));
        pd.valueUniform = false;
        if (pd.hasValue && p.type != "empty") {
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
    // OpenFOAM 13/14 non-conformal couples across processors
    // (nonConformalProcessorCyclic): processor patches too, with the values
    // of their stitched faces (VELA_NCC_PROCESSOR_FORMS=0: not, validation
    // only).
    const char* nccForms = std::getenv("VELA_NCC_PROCESSOR_FORMS");
    if (!cp.stitchedPatchSize.empty() && !(nccForms && std::string(nccForms) == "0"))
        for (std::size_t p = 0; p < fm.patches().size() && p < data.patches.size(); ++p) {
            if (fm.patches()[p].type != "nonConformalProcessorCyclic" || cp.patchGhostStart[p] < 0 ||
                !data.patches[p].hasValue)
                continue;
            const label n = cp.stitchedPatchSize[p];
            const std::vector<T> v = toValues<T>(data.patchValues(p, static_cast<std::size_t>(n)));
            for (label i = 0; i < n; ++i) {
                faces.push_back(fm.coupledFace(static_cast<label>(p), i));
                values.push_back(v[static_cast<std::size_t>(i)]);
            }
        }
    if (parallel::max(faces.empty() ? scalar(0) : scalar(1)) > 0) f.holdGhostsUntilEvaluated(Array<label>(faces), values);
}

void keepReadRotatingWallValues(fv::volVectorField& U, const io::FieldData& data) {
    const auto& patches = U.context().patches();
    const label nInt = U.context().nInternalFaces();
    std::vector<Vec3> b;
    for (std::size_t p = 0; p < patches.size() && p < data.patches.size(); ++p) {
        const io::PatchFieldData& pd = data.patches[p];
        if (!pd.hasValue || patches[p].size == 0 || pd.dict.getOrDefault<std::string>("type", "") != "MRFnoSlip")
            continue;
        if (b.empty()) b = U.boundaryToHost();
        const std::vector<Vec3> v = toValues<Vec3>(data.patchValues(p, static_cast<std::size_t>(patches[p].size)));
        std::copy(v.begin(), v.end(), b.begin() + (patches[p].start - nInt));
    }
    if (!b.empty()) U.boundary().assign(b);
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
                                 const Array<T>& oldInternal, const Array<T>& oldBoundary, bool ghostsHeld) {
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
        const bool held = (ghostsHeld || field.oldGhostsHeld()) && oldInternal.size() >= ctx.nCellsWithGhosts();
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
                                                  const Array<scalar>&, const Array<scalar>&, bool);
template io::FieldData toOldTimeFieldData<Vec3>(const fv::VolField<Vec3>&, const io::FieldData&, const Array<Vec3>&,
                                                const Array<Vec3>&, bool);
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

void evaluateTransformPatches(fv::volScalarField& p) {
    for (label i = 0; i < p.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = p.patchField(i);
        const std::string t = pf.type();
        if (pf.size() > 0 && (t == "symmetryPlane" || t == "symmetry" || t == "slip" || t == "wedge"))
            pf.evaluate(p.internal().data(), p.boundary().data());
    }
}

void correctBoundaryKeepingFixedFluxValues(fv::volScalarField& p) {
    // OpenFOAM's constrainPressure (all versions) only sets the
    // fixedFluxPressure gradients. Until the pressure solution evaluates the
    // field, every patch keeps the values it had, assigned (p_rgh = p -
    // rho*gh at the start), mapped after a topology change, from the file
    // (mixed conditions ignore assignment) or last evaluated: the explicit
    // terms assembled before the solve (the laplacian's non-orthogonal
    // correction, grad(p_rgh)) see them. Except the conditions that set
    // their values on update (the matrix updates them first) and the
    // coupled patches, which follow the cells.
    const Array<scalar> saved = p.boundary().clone();
    p.correctBoundaryConditions();
    for (label i = 0; i < p.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = p.patchField(i);
        const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf);
        const bool fixedFlux = mp && fv::isFixedFluxPressure(*mp);
        if (pf.size() == 0 || pf.coupled() || (pf.valueSetOnUpdate() && !fixedFlux)) continue;
        const label b0 = pf.boundaryStart();
        const scalar* sv = saved.data();
        scalar* pb = p.boundary().data();
        parallel_for(pf.size(), VELA_LAMBDA(label k) { pb[b0 + k] = sv[b0 + k]; });
    }
}

}  // namespace vela::solvers
