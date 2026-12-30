// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/fa_io.hpp"

#include <algorithm>
#include <filesystem>
#include <stdexcept>
#include <type_traits>

#include "vela/fv/fv_dicts.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/token.hpp"
#include "vela/io/values.hpp"

namespace fs = std::filesystem;

namespace vela::fa {

namespace {

template <class T>
T tupleAt(const std::vector<double>& v, std::size_t i);
template <>
double tupleAt<double>(const std::vector<double>& v, std::size_t i) {
    return v[i];
}
template <>
P3 tupleAt<P3>(const std::vector<double>& v, std::size_t i) {
    return {v[3 * i], v[3 * i + 1], v[3 * i + 2]};
}
template <class T>
std::vector<T> tuples(const std::vector<double>& v) {
    const std::size_t n = v.size() / static_cast<std::size_t>(nComponents<T>());
    std::vector<T> r(n);
    for (std::size_t i = 0; i < n; ++i) r[i] = tupleAt<T>(v, i);
    return r;
}
void append(std::vector<double>& out, double v) { out.push_back(v); }
void append(std::vector<double>& out, const P3& v) { out.insert(out.end(), v.begin(), v.end()); }

// Field values as FieldData stores them: one tuple when all are equal
// (OpenFOAM writes "uniform" then), else all.
template <class T>
std::vector<double> flatten(const std::vector<T>& v, bool& uniform) {
    uniform = !v.empty();
    for (std::size_t i = 1; uniform && i < v.size(); ++i) uniform = v[i] == v[0];
    std::vector<double> out;
    if (uniform) {
        append(out, v[0]);
    } else {
        for (const T& x : v) append(out, x);
    }
    return out;
}

template <class T>
const char* areaClass();
template <>
const char* areaClass<double>() {
    return "areaScalarField";
}
template <>
const char* areaClass<P3>() {
    return "areaVectorField";
}
template <class T>
const char* volClass();
template <>
const char* volClass<double>() {
    return "volScalarField";
}
template <>
const char* volClass<P3>() {
    return "volVectorField";
}

std::vector<io::PatchInfo> patchInfos(const FaMesh& mesh) {
    std::vector<io::PatchInfo> infos;
    for (const FaPatch& p : mesh.patches) {
        io::PatchInfo pi;
        pi.name = p.name;
        pi.type = p.type;
        if (p.type == "symmetry" || p.type == "empty" || p.type == "processor") pi.groups.push_back(p.type);
        infos.push_back(std::move(pi));
    }
    return infos;
}

}  // namespace

io::FieldData readAreaFieldData(const std::string& path, const FaMesh& mesh) {
    const std::vector<io::PatchInfo> infos = patchInfos(mesh);
    std::vector<label> sizes;
    for (const FaPatch& p : mesh.patches) sizes.push_back(p.size());
    return io::readField(path, &infos, &sizes, mesh.nFaces());
}

// v2412 keeps area fields in <time>/finite-area/; v1912 in <time>/.
std::string areaFieldPath(const std::string& dataDir, const std::string& time, const std::string& name) {
    const fs::path plain = fs::path(dataDir) / time / name;
    const fs::path sub = fs::path(dataDir) / time / "finite-area" / name;
    std::error_code ec;
    if (!fs::exists(plain, ec) && fs::exists(sub, ec)) return sub.string();
    return plain.string();
}

bool areaFieldsInSubdir(const std::string& dataDir, const std::string& time) {
    std::error_code ec;
    return fs::is_directory(fs::path(dataDir) / time / "finite-area", ec);
}

template <class T>
AreaField<T> readAreaField(const std::string& dataDir, const std::string& time, const std::string& name,
                           const FaMesh& mesh, EdgeLookup lookup) {
    const std::string path = areaFieldPath(dataDir, time, name);
    const std::vector<io::PatchInfo> infos = patchInfos(mesh);
    std::vector<label> sizes;
    for (const FaPatch& p : mesh.patches) sizes.push_back(p.size());
    io::FieldData fd = io::readField(path, &infos, &sizes, mesh.nFaces());
    if (fd.nComponents != nComponents<T>())
        throw std::runtime_error(path + ": expected a " + std::string(areaClass<T>()) + ", found " + fd.className);
    AreaField<T> f;
    f.mesh = &mesh;
    f.name = name;
    f.dims = fd.dimensions;
    f.lookup = std::move(lookup);
    f.internal = tuples<T>(fd.internalValues(static_cast<std::size_t>(mesh.nFaces())));
    const int nc = nComponents<T>();
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const FaPatch& patch = mesh.patches[p];
        const io::PatchFieldData& pd = fd.patches[p];
        const std::size_t n = static_cast<std::size_t>(patch.size());
        PatchField<T> pf;
        pf.type = pd.type;
        auto pif = [&] {
            std::vector<T> v(n);
            for (std::size_t i = 0; i < n; ++i)
                v[i] = f.internal[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(patch.start) + i])];
            return v;
        };
        auto entry = [&](const char* key) { return tuples<T>(io::readPatchEntry(pd.dict, key, nc, n)); };
        if (patch.type == "empty") {
            if (pd.type != "empty")
                throw std::runtime_error(path + ": patch " + patch.name + " is empty but its field type is " + pd.type);
            pf.kind = BcKind::Empty;
        } else if (pd.type == "fixedValue") {
            pf.kind = BcKind::FixedValue;
            pf.value = entry("value");
        } else if (pd.type == "clampedPlate") {
            // Read without its value: the patch-internal values.
            if constexpr (!std::is_same_v<T, double>)
                io::refuse("finiteArea", path + ": patch " + patch.name + ": clampedPlate on a vector field");
            pf.kind = BcKind::ClampedPlate;
            pf.value = pif();
        } else if (pd.type == "calculated") {
            pf.kind = BcKind::Calculated;
            pf.value = entry("value");
        } else if (pd.type == "zeroGradient") {
            pf.kind = BcKind::ZeroGradient;
            pf.value = pif();
        } else if (pd.type == "inletOutlet") {
            pf.kind = BcKind::InletOutlet;
            // (v2606 inletOutletFaPatchField: phi defaults to phis.)
            const std::string phiDefault = io::esiVersion() >= 2606 ? "phis" : "phi";
            pf.phiName = pd.dict.getOrDefault<std::string>("phi", phiDefault);
            pf.refValue = entry("inletValue");
            pf.value = pd.dict.found("value") ? entry("value") : pf.refValue;
            pf.refGrad.assign(n, zeroValue<T>());
            pf.valueFraction.assign(n, 0.0);
            if (pf.phiName != phiDefault) pf.writeDict.setText("phi", pf.phiName);
            pf.writeDict.set("inletValue", pd.dict.lookupStream("inletValue"));
        } else if (pd.type == "mixed") {
            pf.kind = BcKind::Mixed;
            pf.refValue = entry("refValue");
            pf.refGrad = entry("refGradient");
            pf.valueFraction = io::readPatchEntry(pd.dict, "valueFraction", 1, n);
            pf.value.assign(n, zeroValue<T>());
            pf.writeDict.set("refValue", pd.dict.lookupStream("refValue"));
            pf.writeDict.set("refGradient", pd.dict.lookupStream("refGradient"));
            pf.writeDict.set("valueFraction", pd.dict.lookupStream("valueFraction"));
        } else if (patch.processor()) {
            if (pd.type != "processor")
                throw std::runtime_error(path + ": patch " + patch.name +
                                         " is a processor patch but its field type is " + pd.type);
            // The values as written (not evaluated on reading, as v1912).
            pf.kind = BcKind::Processor;
            pf.value = entry("value");
        } else if (pd.type == "symmetry" || pd.type == "slip") {
            pf.kind = BcKind::Symmetry;
            pf.value.assign(n, zeroValue<T>());
        } else {
            io::refuse("finiteArea", path + ": patch " + patch.name + ": faPatchField type " + pd.type);
        }
        if (pf.kind != BcKind::Empty && pf.value.size() != n) pf.value.assign(n, zeroValue<T>());
        f.bf.push_back(std::move(pf));
    }
    // Dictionary constructors that evaluate (mixed, symmetry).
    for (std::size_t p = 0; p < f.bf.size(); ++p)
        if (f.bf[p].kind == BcKind::Mixed || f.bf[p].kind == BcKind::Symmetry) f.evaluatePatch(p);
    f.oldInternal = f.internal;
    return f;
}

template <class T>
io::FieldData areaFieldData(const AreaField<T>& f) {
    io::FieldData fd;
    fd.name = f.name;
    fd.className = areaClass<T>();
    fd.nComponents = nComponents<T>();
    fd.dimensions = f.dims;
    fd.internal = flatten(f.internal, fd.internalUniform);
    for (std::size_t p = 0; p < f.bf.size(); ++p) {
        const PatchField<T>& pf = f.bf[p];
        io::PatchFieldData pd;
        pd.name = f.mesh->patches[p].name;
        pd.type = pf.type;
        pd.dict = pf.writeDict;
        pd.hasValue = pf.kind == BcKind::FixedValue || pf.kind == BcKind::ClampedPlate ||
                      pf.kind == BcKind::Calculated || pf.kind == BcKind::Mixed || pf.kind == BcKind::InletOutlet ||
                      pf.kind == BcKind::Processor;
        if (pd.hasValue) pd.value = flatten(pf.value, pd.valueUniform);
        fd.patches.push_back(std::move(pd));
    }
    return fd;
}

io::FieldData edgeFieldData(const FaMesh& mesh, const std::string& name, const io::DimensionSet& dims,
                            const std::vector<double>& values) {
    io::FieldData fd;
    fd.name = name;
    fd.className = "edgeScalarField";
    fd.nComponents = 1;
    fd.dimensions = dims;
    std::vector<double> in(values.begin(), values.begin() + mesh.nInternalEdges());
    fd.internal = flatten(in, fd.internalUniform);
    for (const FaPatch& p : mesh.patches) {
        io::PatchFieldData pd;
        pd.name = p.name;
        // Constraint patches (symmetry, empty) take their own type and
        // write no value.
        pd.type = p.type == "empty" || p.type == "symmetry" || p.type == "processor" ? p.type : "calculated";
        pd.hasValue = pd.type == "calculated" || pd.type == "processor";
        std::vector<double> v(values.begin() + p.start, values.begin() + p.start + p.size());
        if (pd.hasValue) pd.value = flatten(v, pd.valueUniform);
        fd.patches.push_back(std::move(pd));
    }
    return fd;
}

bool readEdgeScalarField(const std::string& dataDir, const std::string& time, const std::string& name,
                         const FaMesh& mesh, std::vector<double>& values) {
    const std::string path = areaFieldPath(dataDir, time, name);
    if (!fs::exists(path)) return false;
    const std::vector<io::PatchInfo> infos = patchInfos(mesh);
    std::vector<label> sizes;
    for (const FaPatch& p : mesh.patches) sizes.push_back(p.size());
    io::FieldData fd = io::readField(path, &infos, &sizes, mesh.nInternalEdges());
    if (fd.nComponents != 1) throw std::runtime_error(path + ": expected an edgeScalarField, found " + fd.className);
    values.assign(static_cast<std::size_t>(mesh.nEdges()), 0.0);
    const std::vector<double> in = fd.internalValues(static_cast<std::size_t>(mesh.nInternalEdges()));
    std::copy(in.begin(), in.end(), values.begin());
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const FaPatch& patch = mesh.patches[p];
        const io::PatchFieldData& pd = fd.patches[p];
        const std::size_t n = static_cast<std::size_t>(patch.size());
        if (pd.type != "calculated" && pd.type != "symmetry" && pd.type != "empty" && pd.type != "processor")
            io::refuse("finiteArea", path + ": patch " + patch.name + ": faePatchField type " + pd.type);
        // faePatchField dictionary constructor: value if present, else zero.
        if (pd.type != "empty" && pd.dict.found("value")) {
            const std::vector<double> v = io::readPatchEntry(pd.dict, "value", 1, n);
            std::copy(v.begin(), v.end(), values.begin() + patch.start);
        }
    }
    return true;
}

template <class T>
io::FieldData volFieldFromArea(const PolyMesh& mesh, const FaMesh& fa, const std::string& name,
                               const io::DimensionSet& dims, const std::vector<T>& area) {
    io::FieldData fd;
    fd.name = name;
    fd.className = volClass<T>();
    fd.nComponents = nComponents<T>();
    fd.dimensions = dims;
    fd.internal = flatten(std::vector<T>(1, zeroValue<T>()), fd.internalUniform);
    std::vector<std::vector<T>> bvals(mesh.patches.size());
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        bvals[p].assign(static_cast<std::size_t>(mesh.patches[p].size), zeroValue<T>());
    for (std::size_t i = 0; i < fa.faceLabels.size(); ++i) {
        const label f = fa.faceLabels[i];
        const label p = mesh.whichPatch(f);
        bvals[static_cast<std::size_t>(p)]
             [static_cast<std::size_t>(f - mesh.patches[static_cast<std::size_t>(p)].start)] = area[i];
    }
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        io::PatchFieldData pd;
        pd.name = mesh.patches[p].name;
        const std::string& t = mesh.patches[p].type;
        if (t == "processor") {
            // Created as dimensioned(Zero) and never evaluated.
            pd.type = t;
            pd.hasValue = true;
            pd.value = flatten(bvals[p], pd.valueUniform);
        } else if (io::isConstraintPatchType(t)) {
            if (t != "empty" && t != "symmetry" && t != "symmetryPlane" && t != "wedge")
                io::refuse("finiteArea", "volume field " + name + " on " + t + " patch " + pd.name);
            pd.type = t;
            pd.hasValue = false;
        } else {
            pd.type = "calculated";
            pd.hasValue = true;
            pd.value = flatten(bvals[p], pd.valueUniform);
        }
        fd.patches.push_back(std::move(pd));
    }
    return fd;
}

std::string faScheme(const io::Dictionary& faSchemes, const std::string& section, const std::string& term) {
    return io::toString(io::schemeFor(faSchemes, section, term));
}

linalg::SolverControls faSolverControls(const io::Dictionary& faSolution, const std::string& field) {
    return fv::solverControls(io::solverDict(faSolution, field));
}

double readDimensionedDouble(const io::Dictionary& dict, const std::string& key) {
    io::TokenStream ts(dict.lookupStream(key), dict.path() + "/" + key);
    if (!ts.eof() && ts.peek().isWord()) ts.next();
    if (!ts.eof() && ts.peek().isPunct('[')) io::readDimensions(ts);
    double v = 0;
    io::readValue(ts, v);
    ts.expectEnd();
    return v;
}

template AreaField<double> readAreaField<double>(const std::string&, const std::string&, const std::string&,
                                                 const FaMesh&, EdgeLookup);
template AreaField<P3> readAreaField<P3>(const std::string&, const std::string&, const std::string&, const FaMesh&,
                                         EdgeLookup);
template io::FieldData areaFieldData<double>(const AreaField<double>&);
template io::FieldData areaFieldData<P3>(const AreaField<P3>&);
template io::FieldData volFieldFromArea<double>(const PolyMesh&, const FaMesh&, const std::string&,
                                                const io::DimensionSet&, const std::vector<double>&);
template io::FieldData volFieldFromArea<P3>(const PolyMesh&, const FaMesh&, const std::string&, const io::DimensionSet&,
                                            const std::vector<P3>&);

// v2606's suffix hint (regionFaModel and fa::option `suffixing`, looked up in
// <model>Coeffs, then in the dictionary): a switch that is false names the
// fields without a suffix, a true one or "default" with "_<region>", any
// other word is the suffix itself. Without the entry: no suffix.
std::string suffixHint(const io::Dictionary& dict, const std::string& coeffsName, const std::string& region) {
    std::string hint;
    const io::Dictionary* coeffs = dict.findDict(coeffsName);
    if (coeffs && coeffs->found("suffixing"))
        hint = coeffs->get<std::string>("suffixing");
    else if (dict.found("suffixing"))
        hint = dict.get<std::string>("suffixing");
    else
        return "";
    bool on = false;
    if (hint == "0" || hint == "1" || io::parseSwitch(hint, on)) return (on || hint == "1") ? "_" + region : "";
    return hint == "default" ? "_" + region : hint;
}

}  // namespace vela::fa
