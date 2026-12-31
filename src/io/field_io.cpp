// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/field_io.hpp"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <filesystem>
#include <sstream>

#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"

namespace fs = std::filesystem;

namespace vela::io {

namespace {

// Whether a constraint patch field type can sit on a mesh patch of type
// `patchType` (v1912 constraint field constructors: isType for wedge,
// empty, symmetry, symmetryPlane, processorCyclic; isA for the cyclic,
// cyclicAMI, cyclicACMI and processor families). Other field types fit.
bool constraintFieldFits(const std::string& fieldType, const std::string& patchType) {
    auto in = [&](std::initializer_list<const char*> l) {
        for (const char* t : l)
            if (patchType == t) return true;
        return false;
    };
    if (fieldType == "wedge" || fieldType == "empty" || fieldType == "symmetry" || fieldType == "symmetryPlane" ||
        fieldType == "processorCyclic")
        return patchType == fieldType;
    if (fieldType == "cyclic" || fieldType == "cyclicSlip" || fieldType == "nonuniformTransformCyclic")
        return in({"cyclic", "cyclicSlip", "nonuniformTransformCyclic"});
    if (fieldType == "cyclicAMI") return in({"cyclicAMI", "cyclicACMI", "cyclicPeriodicAMI"});
    if (fieldType == "cyclicACMI") return patchType == "cyclicACMI";
    if (fieldType == "processor") return in({"processor", "processorCyclic"});
    return true;
}

const char* elementTypeName(int nComp, const std::string& className) {
    if (className.find("SphericalTensor") != std::string::npos) return "sphericalTensor";
    if (className.find("SymmTensor") != std::string::npos) return "symmTensor";
    switch (nComp) {
        case 1:
            return "scalar";
        case 3:
            return "vector";
        case 6:
            return "symmTensor";
        case 9:
            return "tensor";
        default:
            return "scalar";
    }
}

std::vector<double> expand(const std::vector<double>& v, bool uniform, int nComp, std::size_t n) {
    if (!uniform) return v;
    std::vector<double> out(n * static_cast<std::size_t>(nComp));
    for (std::size_t i = 0; i < n; ++i)
        std::copy(v.begin(), v.begin() + nComp,
                  out.begin() + static_cast<std::ptrdiff_t>(i * static_cast<std::size_t>(nComp)));
    return out;
}

bool allEqual(const std::vector<double>& v, int nComp) {
    const std::size_t nc = static_cast<std::size_t>(nComp);
    if (v.size() < nc) return false;
    for (std::size_t i = nc; i < v.size(); ++i)
        if (v[i] != v[i % nc]) return false;
    return true;
}

// "uniform (1 0 0)" or "nonuniform List<vector> N(...)" as text.
std::string fieldValueText(const std::vector<double>& v, bool uniform, int nComp, const std::string& className,
                           const WriteOptions& opts) {
    const std::size_t nc = static_cast<std::size_t>(nComp);
    std::string s;
    if (uniform || (v.size() >= nc && allEqual(v, nComp)) || (v.size() == nc && uniform)) {
        s = "uniform ";
        if (nComp == 1) {
            appendScalar(s, v.empty() ? 0.0 : v[0], opts.precision);
        } else {
            s += '(';
            for (std::size_t k = 0; k < nc; ++k) {
                if (k) s += ' ';
                appendScalar(s, k < v.size() ? v[k] : 0.0, opts.precision);
            }
            s += ')';
        }
        return s;
    }
    // An empty list (a patch with no faces on this processor), as OpenFOAM
    // writes it at run time (binary streams drop the type and the brackets).
    // OpenFOAM 13 and v2006 onwards keep the type: "nonuniform List<T> 0()"
    // (binary: OpenFOAM 13 "List<T> \n0\n", ESI "List<T> 0").
    if (v.empty() && (foundationDialect() || esiSince(2006)))
        return "nonuniform List<" + std::string(elementTypeName(nComp, className)) +
               (!opts.binary          ? "> 0()"
                : foundationDialect() ? "> \n0\n"
                                      : "> 0");
    if (v.empty()) return opts.binary ? "nonuniform 0" : "nonuniform 0()";
    s = "nonuniform List<";
    s += elementTypeName(nComp, className);
    s += "> ";
    std::string list;
    appendScalarList(list, v.data(), v.size() / nc, nComp, opts);
    if (!list.empty() && list.back() == '\n') list.pop_back();
    // OpenFOAM 13 starts a long-form list ("N\n(...)") on its own line and
    // ends an ASCII one with a new line before the ';'.
    std::size_t i = 0;
    while (i < list.size() && std::isdigit(static_cast<unsigned char>(list[i]))) ++i;
    // OpenFOAM v1912 and v2412 too (UList::writeList: binary always
    // "\nN\n").
    if (i > 0 && i < list.size() && list[i] == '\n') {
        s += "\n" + list;
        if (!opts.binary) s += "\n";
        return s;
    }
    s += list;
    return s;
}

}  // namespace

int fieldComponents(const std::string& c) {
    auto ends = [&](const char* suffix) {
        const std::size_t n = std::strlen(suffix);
        return c.size() >= n && c.compare(c.size() - n, n, suffix) == 0;
    };
    if (ends("SphericalTensorField")) return 1;
    if (ends("SymmTensorField")) return 6;
    if (ends("TensorField")) return 9;
    if (ends("VectorField")) return 3;
    if (ends("ScalarField")) return 1;
    return 0;
}

std::vector<double> FieldData::internalValues(std::size_t n) const {
    if (!internalUniform && internal.size() != n * static_cast<std::size_t>(nComponents))
        throw ParseError("field " + name + ": internalField has " +
                         std::to_string(internal.size() / static_cast<std::size_t>(nComponents)) +
                         " values, expected " + std::to_string(n));
    return expand(internal, internalUniform, nComponents, n);
}

bool sameValues(const FieldData& a, const FieldData& b, std::size_t n) {
    if (a.nComponents != b.nComponents || a.internalValues(n) != b.internalValues(n)) return false;
    for (const PatchFieldData& pa : a.patches) {
        const PatchFieldData* pb = b.findPatch(pa.name);
        if (!pb || !pa.hasValue || !pb->hasValue) continue;
        const std::size_t size =
            std::max(pa.valueUniform ? 1 : pa.value.size(), pb->valueUniform ? 1 : pb->value.size()) /
            static_cast<std::size_t>(a.nComponents);
        if (expand(pa.value, pa.valueUniform, a.nComponents, size) !=
            expand(pb->value, pb->valueUniform, b.nComponents, size))
            return false;
    }
    return true;
}

std::vector<double> FieldData::patchValues(std::size_t i, std::size_t size) const {
    const PatchFieldData& p = patches.at(i);
    if (!p.hasValue) return {};
    return expand(p.value, p.valueUniform, nComponents, size);
}

const PatchFieldData* FieldData::findPatch(const std::string& n) const {
    for (const auto& p : patches)
        if (p.name == n) return &p;
    return nullptr;
}

const Dictionary* findPatchEntry(const Dictionary& bf, const PatchInfo& patch) {
    if (const Entry* e = bf.findEntry(patch.name, false, false); e && e->isDict()) return &e->dict();
    for (const auto& g : patch.groups)
        if (const Entry* e = bf.findEntry(g, false, false); e && e->isDict()) return &e->dict();
    if (const Entry* e = bf.findEntry(patch.name, false, true); e && e->isDict()) return &e->dict();
    return nullptr;
}

std::vector<double> readPatchEntry(const Dictionary& d, const std::string& key, int nComp, std::size_t size) {
    TokenStream ts(d.lookupStream(key), d.sourceName() + ": " + d.path() + "/" + key);
    bool uniform = true;
    std::vector<double> v;
    readFieldValue(ts, nComp, uniform, v);
    // Field(key, dict, size) ignores what follows the value (the hotCylinder
    // tutorial's epsilon misses a ';' before "value").
    if (!uniform && v.size() != size * static_cast<std::size_t>(nComp))
        ts.error("has " + std::to_string(v.size() / static_cast<std::size_t>(nComp)) + " values, patch has " +
                 std::to_string(size) + " faces");
    return expand(v, uniform, nComp, size);
}

std::vector<double> readPatchFunction1Constant(const Dictionary& d, const std::string& key, int nComp,
                                               std::size_t size) {
    if (d.findDict(key))
        throw ParseError(d.sourceName() + ": " + d.path() + "/" + key +
                         ": PatchFunction1 given as a dictionary is not implemented (use uniform, nonuniform or "
                         "constant)");
    TokenStream ts(d.lookupStream(key), d.sourceName() + ": " + d.path() + "/" + key);
    const Token& first = ts.peek();
    if (first.isWord("uniform") || first.isWord("nonuniform")) return readPatchEntry(d, key, nComp, size);
    std::vector<double> v;
    if (first.isWord("constant")) {
        ts.next();
    } else if (first.isWord()) {
        ts.error("PatchFunction1 type '" + first.text + "' is not implemented (use uniform, nonuniform or constant)");
    }
    readValueTuple(ts, nComp, v);
    ts.expectEnd();
    return expand(v, true, nComp, size);
}

namespace {
InternalFieldFunction& internalFieldFunction() {
    static InternalFieldFunction f;
    return f;
}

// "nonuniform List<type> n(...)" of values with nc components each.
std::string listText(const std::vector<double>& v, int nComponents) {
    const auto nc = static_cast<std::size_t>(nComponents);
    std::ostringstream os;
    os.precision(17);
    os << "nonuniform List<"
       << (nc == 1   ? "scalar"
           : nc == 3 ? "vector"
           : nc == 6 ? "symmTensor"
                     : "tensor")
       << "> " << v.size() / nc << "(";
    for (std::size_t i = 0; i < v.size(); i += nc) {
        if (nc == 1) {
            os << v[i] << ' ';
            continue;
        }
        os << '(';
        for (std::size_t c = 0; c < nc; ++c) os << (c ? " " : "") << v[i + c];
        os << ") ";
    }
    os << ")";
    return os.str();
}
}  // namespace

void setInternalFieldFunction(InternalFieldFunction f) { internalFieldFunction() = std::move(f); }

namespace {

bool gCheckDimensions = false;

struct KnownDims {
    const char* name;
    const char* what;
    std::array<double, 7> dims[2];
    int n;
};

// Fields whose dimensions are the same in every OpenFOAM solver (checked
// against every tutorial of v1912, v2412, v2606, OpenFOAM 13 and 14).
const KnownDims kKnownDims[] = {
    {"U", "a velocity", {{0, 1, -1, 0, 0, 0, 0}}, 1},
    {"p", "a pressure", {{0, 2, -2, 0, 0, 0, 0}, {1, -1, -2, 0, 0, 0, 0}}, 2},
    {"p_rgh", "a pressure", {{0, 2, -2, 0, 0, 0, 0}, {1, -1, -2, 0, 0, 0, 0}}, 2},
    {"k", "a turbulent kinetic energy", {{0, 2, -2, 0, 0, 0, 0}}, 1},
    {"epsilon", "a dissipation rate", {{0, 2, -3, 0, 0, 0, 0}}, 1},
    {"omega", "a specific dissipation rate", {{0, 0, -1, 0, 0, 0, 0}}, 1},
    {"nut", "a kinematic viscosity", {{0, 2, -1, 0, 0, 0, 0}}, 1},
    {"nuTilda", "a kinematic viscosity", {{0, 2, -1, 0, 0, 0, 0}}, 1},
};

std::string dimsText(const std::array<double, 7>& e) {
    DimensionSet d;
    d.exponents = e;
    return d.toString();
}

}  // namespace

void setSolverDimensionChecks(bool on) { gCheckDimensions = on; }

void checkWellKnownDimensions(const FieldData& f, const std::string& where) {
    if (!gCheckDimensions || f.className.rfind("vol", 0) != 0) return;
    for (const KnownDims& k : kKnownDims) {
        if (f.name != k.name) continue;
        for (int i = 0; i < k.n; ++i)
            if (f.dimensions.exponents == k.dims[i]) return;
        std::string expected = dimsText(k.dims[0]);
        if (k.n == 2) expected += " (kinematic, divided by density) or " + dimsText(k.dims[1]) + " (Pa)";
        throw ParseError(where + ": dimensions " + f.dimensions.toString() + " are not those of " + f.name + ", " +
                         k.what + ": write " + expected +
                         " [kg m s K mol A cd] (OpenFOAM stops on this too, when it combines the fields)");
    }
}

FieldData readField(const std::string& path, const std::vector<PatchInfo>* patches,
                    const std::vector<label>* patchSizes, long long nValues, const ParseOptions& opts) {
    FileHeader h;
    Dictionary d = readDictionary(path, opts, &h);
    FieldData f;
    // OpenFOAM names a field by its file (the IOobject), not by the header's
    // object entry: the MPPICFoam column tutorial's 0/U.air says "object U".
    f.name = fs::path(path).filename().string();
    if (f.name.size() > 3 && f.name.compare(f.name.size() - 3, 3, ".gz") == 0) f.name.resize(f.name.size() - 3);
    f.className = h.className;
    f.nComponents = fieldComponents(h.className);
    const std::string internalSuffix = "::Internal";
    const bool internalOnly =
        h.className.size() > internalSuffix.size() &&
        h.className.compare(h.className.size() - internalSuffix.size(), internalSuffix.size(), internalSuffix) == 0;
    if (internalOnly)
        f.nComponents = fieldComponents(h.className.substr(0, h.className.size() - internalSuffix.size()));
    if (f.nComponents == 0) throw ParseError(path + ": unsupported field class '" + h.className + "'");

    const std::string ctx = d.sourceName();
    if (gCheckDimensions && !internalOnly && h.className.rfind("vol", 0) == 0) {
        // U written as a scalar field, or p as a vector one: say so before
        // the values fail to read.
        const bool vectorName = f.name == "U";
        const bool scalarName = f.name == "p" || f.name == "p_rgh" || f.name == "k" || f.name == "epsilon" ||
                                f.name == "omega" || f.name == "nut" || f.name == "nuTilda";
        if ((vectorName && f.nComponents != 3) || (scalarName && f.nComponents != 1))
            throw ParseError(ctx + ": class " + h.className + ", but " + f.name + " is a " +
                             (vectorName ? "vector" : "scalar") + " field: write class " +
                             (vectorName ? "volVectorField" : "volScalarField") + " in the FoamFile header");
    }
    if (d.found("dimensions")) {
        f.dimensions = d.get<DimensionSet>("dimensions");
        if (!internalOnly) checkWellKnownDimensions(f, ctx);
    }
    if (internalOnly) {
        // A DimensionedField (e.g. the mesh's V0): its values, no boundary.
        TokenStream ts(d.lookupStream("value"), ctx + ": value");
        readFieldValue(ts, f.nComponents, f.internalUniform, f.internal);
        ts.expectEnd();
        if (!f.internalUniform && nValues >= 0 &&
            f.internal.size() != static_cast<std::size_t>(nValues) * static_cast<std::size_t>(f.nComponents))
            throw ParseError(ctx + ": value has " +
                             std::to_string(f.internal.size() / static_cast<std::size_t>(f.nComponents)) +
                             " values but the mesh has " + std::to_string(nValues));
        return f;
    }

    const Dictionary* internalSpec = d.findDict("internalField");
    if (const Dictionary* spec = internalSpec) {
        // OpenFOAM 14: a field function sets the internal values.
        const std::string type = spec->found("type") ? spec->get<std::string>("type") : "";
        if (!internalFieldFunction() ||
            (type != "zonal" && type != "waveAlpha" && type != "waveVelocity" && type != "surfaces" &&
             type != "coded" && type != "atmosphericBoundaryLayerVelocity" &&
             type != "atmosphericBoundaryLayerTurbulentKineticEnergy" &&
             type != "atmosphericBoundaryLayerTurbulentEpsilon"))
            refuse("fieldFunction", ctx + ": internalField of type '" + type +
                                        "' (an OpenFOAM 14 field function) is not supported; only zonal, "
                                        "surfaces, coded, waveAlpha, waveVelocity and the atmosphericBoundaryLayer "
                                        "functions are");
        internalFieldFunction()(path, *spec, f.nComponents, "", f.internal);
        f.internalUniform = false;
        if (nValues >= 0 &&
            f.internal.size() != static_cast<std::size_t>(nValues) * static_cast<std::size_t>(f.nComponents))
            throw ParseError(ctx + ": the internalField function was evaluated on a mesh with " +
                             std::to_string(f.internal.size() / static_cast<std::size_t>(f.nComponents)) +
                             " cells but the mesh has " + std::to_string(nValues));
    } else {
        TokenStream ts(d.lookupStream("internalField"), ctx + ": internalField");
        readFieldValue(ts, f.nComponents, f.internalUniform, f.internal);
        ts.expectEnd();
        if (!f.internalUniform && nValues >= 0 &&
            f.internal.size() != static_cast<std::size_t>(nValues) * static_cast<std::size_t>(f.nComponents)) {
            throw ParseError(ctx + ": internalField has " +
                             std::to_string(f.internal.size() / static_cast<std::size_t>(f.nComponents)) +
                             " values but the mesh has " + std::to_string(nValues));
        }
    }

    // referenceLevel: OpenFOAM adds it to the internal values and forces
    // it onto every patch value (fixed values included) after reading, and
    // does not write it back.
    std::vector<double> refLevel;
    if (d.found("referenceLevel")) {
        TokenStream ts(d.lookupStream("referenceLevel"), ctx + ": referenceLevel");
        bool uniform = true;
        readFieldValue(ts, f.nComponents, uniform, refLevel);
        ts.expectEnd();
        if (refLevel.size() != static_cast<std::size_t>(f.nComponents))
            throw ParseError(ctx + ": referenceLevel must be a single value");
        for (std::size_t j = 0; j < f.internal.size(); ++j)
            f.internal[j] += refLevel[j % static_cast<std::size_t>(f.nComponents)];
    }

    f.boundaryField = d.subDict("boundaryField");
    // OpenFOAM 14's functionalFixedValue with a zonal or coded value
    // function: the function is evaluated once here, on the patch faces
    // (neither changes in time: a coded function with update code is
    // refused), and the patch is read as fixedValue.
    if (foundationDialect()) {
        // Those conditions below that are evaluated on a patch's faces, given
        // for a patch group (stackPlume's 0/nut `wall`): one entry for each
        // patch of the group without an entry of its own (a patch's own
        // name comes before its groups).
        if (patches) {
            for (const std::string& k : f.boundaryField.keys()) {
                const Dictionary* pd = f.boundaryField.findDict(k);
                if (!pd || !pd->found("type")) continue;
                const std::string pType = pd->get<std::string>("type");
                if (pType != "nutAtmosphericBoundaryLayerWallFunction" && pType != "atmosphericBoundaryLayerVelocity" &&
                    pType != "atmosphericBoundaryLayerTurbulentKineticEnergy" &&
                    pType != "atmosphericBoundaryLayerTurbulentEpsilon")
                    continue;
                if (std::any_of(patches->begin(), patches->end(), [&](const PatchInfo& p) { return p.name == k; }))
                    continue;
                // (an exact entry only: patterns such as ".*" come after groups)
                const std::vector<std::string> keys = f.boundaryField.keys();
                std::vector<std::string> members;
                for (const PatchInfo& p : *patches)
                    if (std::find(p.groups.begin(), p.groups.end(), k) != p.groups.end() &&
                        std::find(keys.begin(), keys.end(), p.name) == keys.end())
                        members.push_back(p.name);
                if (members.empty()) continue;
                const Dictionary group = *pd;
                f.boundaryField.remove(k);
                for (const std::string& m : members) f.boundaryField.set(m, group);
            }
        }
        for (const std::string& k : f.boundaryField.keys()) {
            Dictionary* pd = f.boundaryField.findDict(k);
            if (!pd || !pd->found("type")) continue;
            const std::string pType = pd->get<std::string>("type");
            // OpenFOAM 14's atmospheric boundary layer conditions: inletOutlet
            // with the layer's profile as the inlet value (and the value when
            // none is given); the nut wall function is nutkAtmRoughWallFunction
            // with the layer's z0.
            const bool abl = pType == "atmosphericBoundaryLayerVelocity" ||
                             pType == "atmosphericBoundaryLayerTurbulentKineticEnergy" ||
                             pType == "atmosphericBoundaryLayerTurbulentEpsilon";
            if ((abl || pType == "nutAtmosphericBoundaryLayerWallFunction") && internalFieldFunction() &&
                !keepOf14PatchForms()) {
                if (looksLikePattern(k))
                    refuse("fieldFunction", ctx + ": boundaryField/" + k + ": " + pType +
                                                " under a patch-name pattern is not supported");
                if (const Entry* e = pd->findEntry("libs")) e->markUsed();
                if (abl) {
                    // OpenFOAM 13's atmBoundaryLayerInlet* with the layer's
                    // parameters and OpenFOAM 14's profile (velaOpenFOAM14).
                    // OpenFOAM reads non-mesh constant files from the case's own
                    // constant, also in a decomposed run (processorN has none).
                    fs::path caseRoot = fs::path(path).parent_path().parent_path();
                    if (!fs::exists(caseRoot / "constant" / "atmosphericBoundaryLayerProperties") &&
                        fs::weakly_canonical(fs::absolute(caseRoot)).filename().string().rfind("processor", 0) == 0)
                        caseRoot = fs::weakly_canonical(fs::absolute(caseRoot)).parent_path();
                    const fs::path props = caseRoot / "constant" / "atmosphericBoundaryLayerProperties";
                    if (!fs::exists(props))
                        refuse("fieldFunction",
                               ctx + ": boundaryField/" + k + ": " + pType + " needs " + props.string());
                    ParseOptions po;
                    po.caseDir = caseRoot.string();
                    const Dictionary ablDict = readDictionary(props.string(), po);
                    for (const char* key :
                         {"flowDir", "zDir", "Uref", "Zref", "kappa", "Cmu", "Ulower", "kLower", "epsilonLower"})
                        if (const Entry* e = ablDict.findEntry(key)) pd->set(key, e->stream());
                    // z0 and zGround: constant Function2s, as uniform values.
                    Dictionary spec(*pd);
                    for (const char* key : {"z0", "zGround"}) {
                        spec.setText("type",
                                     key[1] == '0' ? "atmosphericBoundaryLayerZ0" : "atmosphericBoundaryLayerZGround");
                        std::vector<double> v;
                        internalFieldFunction()(path, spec, 1, k, v);
                        pd->setText(key, listText(v, 1));
                    }
                    pd->setText("type", pType == "atmosphericBoundaryLayerVelocity" ? "atmBoundaryLayerInletVelocity"
                                        : pType == "atmosphericBoundaryLayerTurbulentKineticEnergy"
                                            ? "atmBoundaryLayerInletK"
                                            : "atmBoundaryLayerInletEpsilon");
                    pd->setText("velaOpenFOAM14", "true");
                } else {
                    Dictionary spec(*pd);
                    spec.setText("type", "atmosphericBoundaryLayerZ0");
                    std::vector<double> v;
                    internalFieldFunction()(path, spec, 1, k, v);
                    pd->setText("type", "nutkAtmRoughWallFunction");
                    pd->setText("z0", listText(v, 1));
                }
                continue;
            }
            if (pType != "functionalFixedValue") continue;
            // Values Vela wrote (a restart, the refiner's rebuilt case): read
            // as they are.
            if (pd->found("value") && !pd->findDict("value")) continue;
            const Dictionary* spec = pd->findDict("value");
            // (a value already evaluated, as Vela's decomposePar writes it)
            if (!spec && pd->found("value")) continue;
            const std::string type = spec && spec->found("type") ? spec->get<std::string>("type") : "";
            if (!spec || (type != "zonal" && type != "surfaces" && type != "coded") || !internalFieldFunction())
                refuse("fieldFunction", ctx + ": boundaryField/" + k +
                                            ": functionalFixedValue with a value function of type '" + type +
                                            "' is not supported; only zonal, surfaces and coded are");
            if (looksLikePattern(k))
                refuse("fieldFunction", ctx + ": boundaryField/" + k +
                                            ": functionalFixedValue under a patch-name pattern is not supported");
            std::vector<double> v;
            internalFieldFunction()(path, *spec, f.nComponents, k, v);
            pd->setText("value", listText(v, f.nComponents));
        }
        // OpenFOAM 14's atmospheric boundary layer patches, and freestream
        // values given by its atmospheric boundary layer field function: the
        // profile is evaluated here on the patch faces.
        if (foundationVersion() >= 14 && internalFieldFunction()) {
            const auto isAbl = [](const std::string& t) {
                return t == "atmosphericBoundaryLayerVelocity" ||
                       t == "atmosphericBoundaryLayerTurbulentKineticEnergy" ||
                       t == "atmosphericBoundaryLayerTurbulentEpsilon";
            };
            const auto listText = [&](const std::vector<double>& v) {
                const auto nc = static_cast<std::size_t>(f.nComponents);
                std::ostringstream os;
                os.precision(17);
                os << "nonuniform List<"
                   << (nc == 1   ? "scalar"
                       : nc == 3 ? "vector"
                       : nc == 6 ? "symmTensor"
                                 : "tensor")
                   << "> " << v.size() / nc << "(";
                for (std::size_t i = 0; i < v.size(); i += nc) {
                    if (nc == 1) {
                        os << v[i] << ' ';
                        continue;
                    }
                    os << '(';
                    for (std::size_t c = 0; c < nc; ++c) os << (c ? " " : "") << v[i + c];
                    os << ") ";
                }
                os << ")";
                return os.str();
            };
            for (const std::string& k : f.boundaryField.keys()) {
                Dictionary* pd = f.boundaryField.findDict(k);
                if (!pd) continue;
                const std::string t = pd->getOrDefault<std::string>("type", "");
                const Dictionary* fs = pd->findDict("freestreamValue");
                const bool patchAbl = isAbl(t) && !pd->found("value");
                const bool fsAbl = fs && isAbl(fs->getOrDefault<std::string>("type", ""));
                if (!patchAbl && !fsAbl) continue;
                if (looksLikePattern(k))
                    refuse("fieldFunction", ctx + ": boundaryField/" + k +
                                                ": an atmospheric boundary layer profile under a patch-name pattern is "
                                                "not supported");
                std::vector<double> v;
                Dictionary spec;
                spec.setText("type", patchAbl ? t : fs->get<std::string>("type"));
                internalFieldFunction()(path, spec, f.nComponents, k, v);
                if (patchAbl) pd->setText("value", listText(v));
                if (fsAbl) pd->setText("freestreamValue", listText(v));
            }
        }
    }
    for (const Entry* e : d.entries()) {
        const std::string& k = e->keyword();
        if (k == "dimensions" || k == "internalField" || k == "boundaryField" || k == "referenceLevel") continue;
        if (e->isDict())
            f.extra.set(k, e->dict());
        else
            f.extra.set(k, e->stream());
    }

    if (patches) {
        for (std::size_t i = 0; i < patches->size(); ++i) {
            const PatchInfo& pi = (*patches)[i];
            const Dictionary* pd = findPatchEntry(f.boundaryField, pi);
            // OpenFOAM's GeometricBoundaryField::readField applies wildcard
            // entries (".*") to empty patches as the empty condition; only a
            // literal name or group entry sets another type there.
            const auto literal = [&] {
                if (const Entry* e = f.boundaryField.findEntry(pi.name, false, false); e && e->isDict()) return true;
                for (const auto& g : pi.groups)
                    if (const Entry* e = f.boundaryField.findEntry(g, false, false); e && e->isDict()) return true;
                return false;
            };
            // v2412 `useImplicit true` on a coupled patch assembles the
            // coupling into one matrix (implicit AMI/cyclic); VelaCFD couples
            // explicitly through the interface, as with `useImplicit false`.
            if (pd) {
                if (const Entry* e = pd->findEntry("useImplicit"); e && e->isStream()) {
                    if (pd->get<bool>("useImplicit"))
                        notices().approximated(ctx, "boundaryField/" + pi.name + "/useImplicit",
                                               "the implicit coupled-patch assembly is not ported; "
                                               "the patch is coupled through its interface (useImplicit false)");
                }
            }
            // OpenFOAM 13's `internal` patches (internalPolyPatch, a
            // constraint type) take the internal condition.
            if (pi.type == "internal" && (!pd || !literal())) {
                if (pd)
                    for (const std::string& k : pd->keys()) pd->findEntry(k);
                PatchFieldData p;
                p.name = pi.name;
                p.type = "internal";
                p.dict.setText("type", "internal");
                f.patches.push_back(std::move(p));
                continue;
            }
            // OpenFOAM 13 non-conformal couples run as cyclicAMI: the original
            // patch's own condition applies only where OpenFOAM finds no
            // overlap, which the AMI pair does not model.
            if (pi.nonConformalAsAMI) {
                if (pd)
                    for (const std::string& k : pd->keys()) pd->findEntry(k);
                PatchFieldData p;
                p.name = pi.name;
                p.type = "cyclicAMI";
                p.dict.setText("type", "cyclicAMI");
                f.patches.push_back(std::move(p));
                continue;
            }
            if (pi.type == "empty" && (!pd || !literal())) {
                // A wildcard entry used this way counts as read.
                if (pd)
                    for (const std::string& k : pd->keys()) pd->findEntry(k);
                // OpenFOAM gives an empty patch without an entry the empty
                // condition (e.g. blockMesh's defaultFaces).
                PatchFieldData p;
                p.name = pi.name;
                p.type = "empty";
                p.dict.setText("type", "empty");
                f.patches.push_back(std::move(p));
                continue;
            }
            if (!pd) throw ParseError(ctx + ": boundaryField has no entry for patch '" + pi.name + "'");
            PatchFieldData p;
            p.name = pi.name;
            p.dict = *pd;
            p.type = pd->get<std::string>("type");
            // createBaffles copies the patch's coupleGroup into the patch
            // fields; OpenFOAM's conditions do not read it.
            if (const Entry* cg = pd->findEntry("coupleGroup")) cg->markUsed();
            // patchType naming the mesh patch's own type (e.g. fixedFluxPressure
            // on an overset patch) changes nothing: it counts as read.
            if (const Entry* pt = pd->findEntry("patchType"))
                if (pd->getOrDefault<std::string>("patchType", "") == pi.type) pt->markUsed();
            // A generic condition on an empty patch (checkMesh -writeFields:
            // "calculated" with "patchType empty") acts as empty.
            if (pi.type == "empty" && pd->getOrDefault<std::string>("patchType", "") == "empty") {
                p.type = "empty";
                f.patches.push_back(std::move(p));
                continue;
            }
            // OpenFOAM's constraint conditions stop on a patch of another
            // type ("patch type 'patch' not constraint type 'wedge'").
            if (!constraintFieldFits(p.type, pi.type))
                throw ParseError(ctx + ": boundaryField/" + pi.name + ": patch type '" + pi.type +
                                 "' not constraint type '" + p.type + "' (OpenFOAM stops here)");
            const Entry* ve = pd->findEntry("value");
            // `value $internalField;` (setConstraintTypes) of a field whose
            // internal values come from an OpenFOAM 14 field function: a
            // dictionary, which coupled patches never read.
            if (ve && ve->isDict() &&
                (pi.type.rfind("nonConformal", 0) == 0 || pi.type.rfind("cyclic", 0) == 0 ||
                 pi.type.rfind("processor", 0) == 0) &&
                internalSpec) {
                markAllUsed(*ve);
                ve = nullptr;
            }
            if (ve) {
                TokenStream ts(pd->lookupStream("value"), ctx + ": boundaryField/" + pi.name + "/value");
                readFieldValue(ts, f.nComponents, p.valueUniform, p.value);
                ts.expectEnd();
                p.hasValue = true;
                if (!refLevel.empty())
                    for (std::size_t j = 0; j < p.value.size(); ++j)
                        p.value[j] += refLevel[j % static_cast<std::size_t>(f.nComponents)];
                // Fields on empty patches have no values ("nonuniform 0()").
                // (OpenFOAM 13's nonConformalCyclic and nonConformalMappedWall
                // patches have no poly faces: their values are those of the
                // stitched faces.)
                if (patchSizes && i < patchSizes->size() && !p.valueUniform && p.type != "empty" &&
                    pi.type != "nonConformalCyclic" && pi.type != "nonConformalError" &&
                    pi.type != "nonConformalProcessorCyclic" &&
                    pi.type != "nonConformalMappedWall" &&
                    p.value.size() !=
                        static_cast<std::size_t>((*patchSizes)[i]) * static_cast<std::size_t>(f.nComponents)) {
                    throw ParseError(ctx + ": boundaryField/" + pi.name + "/value has " +
                                     std::to_string(p.value.size() / static_cast<std::size_t>(f.nComponents)) +
                                     " values but the patch has " + std::to_string((*patchSizes)[i]) + " faces");
                }
            }
            f.patches.push_back(std::move(p));
        }
    }
    return f;
}

// OpenFOAM 13 writes a Function1 (a sub-dictionary starting with its
// type) with writeKeyword: the keyword padded, at any depth (a scale's
// scale, xScale and value).
static std::string padFunction1Keywords13(const std::string& text) {
    std::string o;
    o.reserve(text.size() + 64);
    std::size_t at = 0;
    while (at < text.size()) {
        std::size_t eol = text.find('\n', at);
        if (eol == std::string::npos) eol = text.size();
        const std::string line = text.substr(at, eol - at);
        const std::size_t ind = line.find_first_not_of(' ');
        bool pad = false;
        // (filmContactAngle's contactAngle is a model, not a Function1: its
        // keyword is not padded.)
        if (ind != std::string::npos && ind >= 8 && line.find(' ', ind) == std::string::npos &&
            line.find(';') == std::string::npos && eol < text.size() &&
            line.compare(ind, std::string::npos, "contactAngle") != 0) {
            const std::string open =
                std::string(ind, ' ') + "{\n" + std::string(ind + 4, ' ') + "type ";
            pad = text.compare(eol + 1, open.size(), open) == 0;
        }
        o += line;
        if (pad) {
            const std::size_t kl = line.size() - ind;
            o.append(kl < 15 ? 16 - kl : 1, ' ');
        }
        if (eol < text.size()) o += '\n';
        at = eol + 1;
    }
    return o;
}

void writeField(const std::string& path, const FieldData& f, const std::string& location, const WriteOptions& opts) {
    std::string s = fileHeader(f.className, location, f.name, opts);
    // v1912 writes `oriented` right after the dimensions and two blank
    // lines before internalField; v2412 and OpenFOAM 13 one blank line
    // after each.
    const bool v1912 = !foundationDialect() && esiVersion() < 2412;
    s += "dimensions      " + f.dimensions.toString() + (v1912 ? ";\n" : ";\n\n");
    // OpenFOAM writes `oriented` (surface fields) between dimensions and
    // internalField, other top-level entries after internalField.
    Dictionary rest = f.extra;
    if (const Entry* e = f.extra.findEntry("oriented")) {
        Dictionary o;
        o.set("oriented", e->stream());
        writeDictionary(s, o, 0, opts);
        if (!v1912) s += "\n";
        rest.remove("oriented");
    }
    if (v1912) s += "\n\n";
    const std::string internalSuffix = "::Internal";
    if (f.className.size() > internalSuffix.size() &&
        f.className.compare(f.className.size() - internalSuffix.size(), internalSuffix.size(), internalSuffix) == 0) {
        // A DimensionedField (e.g. the mesh's V0): values only, no boundary.
        // (OpenFOAM 13 and v2412: one blank line after the dimensions, as
        // elsewhere; v1912 two.)
        const bool oneBlank = !v1912;
        if (v1912) s.resize(s.size() - 1);  // one more blank line than dimensions alone: as before
        s += (oneBlank ? "value           " : "\nvalue           ") +
             fieldValueText(f.internal, f.internalUniform, f.nComponents, f.className, opts) +
             (oneBlank ? ";\n" : ";\n\n");
        s += fileFooter();
        writeFileContents(path, s, opts.compress);
        return;
    }
    s += "internalField   " + fieldValueText(f.internal, f.internalUniform, f.nComponents, f.className, opts) + ";\n\n";
    // OpenFOAM 13/14 write a field's fvFieldSources after boundaryField.
    Dictionary sourcesAfter;
    if (foundationDialect())
        if (const Entry* e = rest.findEntry("sources", false, false); e && e->isDict()) {
            sourcesAfter.set("sources", e->dict());
            rest.remove("sources");
        }
    if (!rest.empty()) {
        writeDictionary(s, rest, 0, opts);
        s += "\n";
    }
    s += "boundaryField\n{\n";
    if (!f.patches.empty()) {
        for (const auto& p : f.patches) {
            s += "    " + p.name + "\n    {\n";
            Dictionary d;
            if (!p.typeInPlace)
                d.setText("type", p.type.empty() ? p.dict.getOrDefault<std::string>("type", "calculated") : p.type);
            for (const Entry* e : p.dict.entries()) {
                if ((e->keyword() == "type" && !p.typeInPlace) || (e->keyword() == "value" && !p.valueInPlace))
                    continue;
                if (e->isDict())
                    d.set(e->keyword(), e->dict());
                else
                    d.set(e->keyword(), e->stream());
            }
            {
                std::string text;
                writeDictionary(text, d, 8, opts);
                // OpenFOAM 13 writes an empty typed list in binary as
                // "List<T> \n0\n" (the tokens come back as "List<T> 0\n()").
                if (foundationDialect() && opts.binary)
                    for (std::size_t at = text.find("> 0\n();"); at != std::string::npos;
                         at = text.find("> 0\n();", at))
                        text.replace(at, 7, "> \n0\n;");
                // OpenFOAM 13 writes a Function1 (a sub-dictionary starting
                // with its type) with writeKeyword: the keyword padded, at
                // any depth (a scale's scale, xScale and value).
                if (foundationDialect()) text = padFunction1Keywords13(text);
                if (p.valueAfterType && p.hasValue && !p.valueInPlace && !p.typeInPlace) {
                    const std::size_t eol = text.find('\n');
                    text.insert(eol == std::string::npos ? text.size() : eol + 1,
                                "        value           " +
                                    fieldValueText(p.value, p.valueUniform, f.nComponents, f.className, opts) + ";\n");
                }
                s += text;
            }
            for (const auto& [key, v] : p.fieldEntries)
                s += "        " + key + std::string(key.size() < 15 ? 16 - key.size() : 1, ' ') +
                     fieldValueText(v, false, f.nComponents, f.className, opts) + ";\n";
            if (p.hasValue && !p.valueInPlace && !(p.valueAfterType && !p.typeInPlace)) {
                s += "        value           " +
                     fieldValueText(p.value, p.valueUniform, f.nComponents, f.className, opts) + ";\n";
            }
            if (!p.trailing.empty()) {
                std::string text;
                writeDictionary(text, p.trailing, 8, opts);
                // As above: a sub-dictionary that starts with its type is
                // written with a padded keyword (OpenFOAM 14's `h`).
                if (foundationDialect())
                    for (const Entry* e : p.trailing.entries()) {
                        // (filmContactAngle's contactAngle is a model, not a
                        // Function1: written as a plain dictionary.)
                        if (!e->isDict() || e->dict().entries().empty() ||
                            e->dict().entries().front()->keyword() != "type" || e->keyword() == "contactAngle")
                            continue;
                        const std::string& kw = e->keyword();
                        const std::string from = "        " + kw + "\n        {\n";
                        const std::size_t at = text.find(from);
                        if (at == std::string::npos) continue;
                        text.replace(
                            at, from.size(),
                            "        " + kw + std::string(kw.size() < 15 ? 16 - kw.size() : 1, ' ') + "\n        {\n");
                    }
                s += text;
            }
            s += "    }\n";
        }
    } else {
        writeDictionary(s, f.boundaryField, 4, opts);
    }
    s += "}\n";
    if (!sourcesAfter.empty()) {
        s += "\n";
        std::string text;
        writeDictionary(text, sourcesAfter, 0, opts);
        s += padFunction1Keywords13(text);
    }
    s += fileFooter();
    writeFileContents(path, s, opts.compress);
}

}  // namespace vela::io
