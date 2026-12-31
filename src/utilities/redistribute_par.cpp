// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela redistributePar`: OpenFOAM v1912's redistributePar in its
// -decompose and -reconstruct modes (run without MPI: the processor count
// is numberOfSubdomains, or the processor directories present).
//  - The processor meshes are the ones decomposePar writes (fvMeshDistribute
//    gives the same numbering); each also gets empty zone files, the
//    `tag` of its processorCyclic patches (lookup3 hash of the cyclic name
//    mod 32768) and procAddressing, the mapDistributePolyMesh from the
//    undecomposed case.
//  - Fields of one time (the start time, -latestTime or -time) are read and
//    written as their real patch field classes (redistributePar links the
//    turbulence and thermophysical libraries): defaults filled in, mixed
//    re-evaluated, processorCyclic patches hold the cell across the cyclic.
//    Point fields and sets are not written.
//  - -reconstruct joins the fields of the selected times like reconstructPar,
//    again in their real form; the processor meshes must carry
//    faceProcAddressing.
//  - Without a mode flag, a decomposed case is redistributed to another
//    processor count (see redistributeCounts).
// Refused: -region/-allRegions,
// clouds, decomposition methods other than simple/hierarchical/manual,
// binary cases and patch types whose written form is not decoded.

#include "vela/utilities/redistribute_par.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "decomposition.hpp"
#include "field_files.hpp"
#include "par_hooks.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/decompose_par.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/renumber_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "redistributePar";

// ---------------------------------------------------------------- list text

// A labelList as OpenFOAM's writeList puts it in an ASCII stream: "N{v}"
// when uniform (N > 1), "N(a b)" up to 10 entries, else one per line.
// Binary streams write every non-empty list as "\nN\n(" + raw labels + ")"
// and an empty one as "\nN\n" (decoded on v1912 binary cases).
bool gBinary = false;

std::string listText(const std::vector<label>& v) {
    if (gBinary) {
        std::string s = "\n" + std::to_string(v.size()) + "\n";
        if (!v.empty()) {
            s += "(";
            for (label x : v) {
                const std::int32_t y = static_cast<std::int32_t>(x);
                s.append(reinterpret_cast<const char*>(&y), sizeof(y));
            }
            s += ")";
        }
        return s;
    }
    std::ostringstream os;
    const std::size_t n = v.size();
    bool uniform = n > 1;
    for (std::size_t i = 1; i < n && uniform; ++i) uniform = v[i] == v[0];
    if (uniform) {
        os << n << "{" << v[0] << "}";
    } else if (n <= 10) {
        os << n << "(";
        for (std::size_t i = 0; i < n; ++i) os << (i ? " " : "") << v[i];
        os << ")";
    } else {
        os << "\n" << n << "\n(\n";
        for (label x : v) os << x << "\n";
        os << ")\n";
    }
    return os.str();
}

// v2412 mapDistributeBase: every sub-list on one line in ASCII
// (writeList without a short-list length), and the flips followed by the
// communicator.
bool gEsi24Maps = false;

std::string oneLineText(const std::vector<label>& v) {
    if (gBinary) return listText(v);
    std::ostringstream os;
    const std::size_t n = v.size();
    bool uniform = n > 1;
    for (std::size_t i = 1; i < n && uniform; ++i) uniform = v[i] == v[0];
    if (uniform) {
        os << n << "{" << v[0] << "}";
    } else {
        os << n << "(";
        for (std::size_t i = 0; i < n; ++i) os << (i ? " " : "") << v[i];
        os << ")";
    }
    return os.str();
}

// A labelListList: always one element per line.
std::string listListText(const std::vector<std::vector<label>>& v) {
    std::string s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (const auto& l : v) s += (gEsi24Maps ? oneLineText(l) : listText(l)) + "\n";
    return s + (gEsi24Maps ? ")" : ")\n");
}

struct DistMap {
    label constructSize = 0;
    std::vector<std::vector<label>> subMap, constructMap;
    bool flip = false;
};

std::string mapText(const DistMap& m) {
    std::string s = std::to_string(m.constructSize) + "\n" + listListText(m.subMap) + "\n" +
                    listListText(m.constructMap) + "\n" + (m.flip ? "1 1" : "0 0") + (gEsi24Maps ? " 0" : "") +
                    "\n\n0()\n" + listText({});
    return s;
}

// ------------------------------------------------------- patch field forms

// Written form of patch field types from the libraries redistributePar
// links (decoded against v1912 on the tutorials): the entries in order.
// "type" and "value" stand for themselves; other entries are written from
// the file (`def` when absent, nothing when there is no default), or always
// as `def` when `fixed` ("@zero": a uniform zero of the field's type,
// "@one": uniform 1). Bool entries are written as 0/1. Other entries are
// dropped. "patchType" follows "type" when given (fvPatchField::write).
struct LibKey {
    const char* key;
    const char* def = nullptr;
    bool fixed = false;
    bool boolean = false;
    bool ifDifferent = false;  // written only when it differs from def
    bool scalar = false;       // a scalar, written at the write precision
};
using LibForm = std::vector<LibKey>;

// compressible::thermalBaffle1D::write (v1912 and v2412): the mixed
// entries (value in place), the mapping entries, the owner side's thickness,
// qs and solid, then qr.
const LibForm& baffle1DForm(bool source = true) {
    static const LibKey T{"type"}, V{"value"};
    static const LibForm form = {T,
                                 {"refValue"},
                                 {"refGradient"},
                                 {"valueFraction"},
                                 {"source", "@zero", true},
                                 V,
                                 {"sampleMode"},
                                 {"sampleWorld"},
                                 {"sampleRegion"},
                                 {"samplePatch"},
                                 {"coupleGroup"},
                                 {"thickness"},
                                 {"qs"},
                                 {"specie"},
                                 {"equationOfState"},
                                 {"thermodynamics"},
                                 {"transport"},
                                 {"qrPrevious"},
                                 {"qr"},
                                 {"qrRelaxation"}};
    // (v1912's mixed condition has no source.)
    static const LibForm noSource = [] {
        LibForm f = form;
        f.erase(f.begin() + 4);
        return f;
    }();
    return source ? form : noSource;
}

const std::map<std::string, LibForm>& libraryForms() {
    static const LibKey T{"type"}, V{"value"};
    // A scalar entry (written at the write precision), default `def`.
    const auto sc = [](const char* key, const char* def = nullptr) {
        return LibKey{key, def, false, false, false, true};
    };
    static const LibForm mixedRadiation = {
        T, {"refValue", "@zero", true}, {"refGradient", "@zero", true}, {"valueFraction", "@one", true}, V};
    static const std::map<std::string, LibForm> forms = {
        {"nutkWallFunction", {T, {"U"}, {"Cmu", "0.09"}, {"kappa", "0.41"}, {"E", "9.8"}, V}},
        {"nutUWallFunction", {T, {"U"}, sc("Cmu", "0.09"), sc("kappa", "0.41"), sc("E", "9.8"), V}},
        {"nutLowReWallFunction", {T, {"U"}, sc("Cmu", "0.09"), sc("kappa", "0.41"), sc("E", "9.8"), V}},
        {"nutUSpaldingWallFunction",
         {T,
          {"U"},
          sc("Cmu", "0.09"),
          sc("kappa", "0.41"),
          sc("E", "9.8"),
          {"maxIter", "10", false, false, true},
          {"tolerance", "0.01", false, false, true, true},
          V}},
        // n follows the value.
        {"nutUBlendedWallFunction",
         {T, {"U"}, sc("Cmu", "0.09"), sc("kappa", "0.41"), sc("E", "9.8"), V, sc("n", "4")}},
        // OpenFOAM 13's atmosphericModels (z0 and zGround are patch fields;
        // atmBoundaryLayer::write).
        {"atmBoundaryLayerInletVelocity",
         {T,
          {"z0"},
          {"flowDir"},
          {"zDir"},
          sc("kappa", "0.41"),
          sc("Cmu", "0.09"),
          sc("Uref"),
          sc("Zref"),
          {"zGround"},
          V}},
        {"atmBoundaryLayerInletK",
         {T,
          {"z0"},
          {"flowDir"},
          {"zDir"},
          sc("kappa", "0.41"),
          sc("Cmu", "0.09"),
          sc("Uref"),
          sc("Zref"),
          {"zGround"},
          V}},
        {"atmBoundaryLayerInletEpsilon",
         {T,
          {"z0"},
          {"flowDir"},
          {"zDir"},
          sc("kappa", "0.41"),
          sc("Cmu", "0.09"),
          sc("Uref"),
          sc("Zref"),
          {"zGround"},
          V}},
        // OpenFOAM 13's atmosphericModels (z0 a patch field; uniform here).
        {"nutkAtmRoughWallFunction", {T, sc("Cmu", "0.09"), sc("kappa", "0.41"), sc("E", "9.8"), {"z0"}, V}},
        {"nutkRoughWallFunction",
         {T, {"U"}, sc("Cmu", "0.09"), sc("kappa", "0.41"), sc("E", "9.8"), {"Cs"}, {"Ks"}, V}},
        {"alphatJayatillekeWallFunction", {T, sc("Prt"), sc("kappa", "0.41"), sc("E", "9.8"), V}},
        {"compressible::alphatJayatillekeWallFunction", {T, sc("Prt", "0.85"), sc("kappa", "0.41"), sc("E", "9.8"), V}},
        {"turbulentMixingLengthFrequencyInlet", {T, sc("mixingLength"), {"phi", "phi"}, {"k", "k"}, V}},
        {"convectiveHeatTransfer", {T, sc("L"), V}},
        // mixed (refValue = value, refGradient 0, valueFraction 1), then
        // temperatureCoupledBase and the lumped mass after the value.
        {"lumpedMassWallTemperature",
         {T,
          {"refValue", "@value", true},
          {"refGradient", "@zero", true},
          {"valueFraction", "@one", true},
          V,
          {"kappaMethod"},
          {"kappa", "none"},
          {"alphaAni", "none"},
          {"alpha", "none"},
          sc("Cp"),
          sc("mass")}},
        {"outletMachNumberPressure",
         {T,
          sc("pBack"),
          {"c1", "0", false, false, true, true},
          {"A1", "0", false, false, true, true},
          {"choked"},
          {"relax", "0", false, false, true, true},
          {"phi", "phi", false, false, true},
          {"rho", "rho", false, false, true},
          {"U", "U", false, false, true},
          {"M", "0", false, false, true, true},
          V}},
        {"epsilonWallFunction", {{"lowReCorrection", "0", false, true}, T, V}},
        {"omegaWallFunction", {{"blended", "1", false, true}, {"beta1", "0.075"}, T, V}},
        {"compressible::alphatWallFunction", {T, {"Prt", "0.85"}, V}},
        {"turbulentMixingLengthDissipationRateInlet", {T, {"mixingLength"}, {"phi", "phi"}, {"k", "k"}, V}},
        {"kqRWallFunction", {T, V}},
        {"fWallFunction", {T, V}},
        {"overset", {T, V}},
        {"cellMotion", {T, V}},
        // freeSurfaceVelocity: fixedGradient's null constructor, value = the cells' values.
        {"freeSurfaceVelocity", {T, {"gradient", "@zero", true}, V}},
        {"freeSurfacePressure", {T, {"pa"}, V}},
        {"v2WallFunction",
         {{"Cv2", "0.193", false, false, false, true}, {"Bv2", "-0.94", false, false, false, true}, T, V}},
        {"outletMappedUniformInletHeatAddition",
         {T,
          {"outletPatch"},
          {"phi", "phi", false, false, true},
          {"Q", nullptr, false, false, false, true},
          {"TMin", "0", false, false, false, true},
          {"TMax", "5000", false, false, false, true},
          V}},
        // MarshakRadiation's autoMap maps only the value: the master keeps
        // refValue (= the read value) at the undecomposed size, the others
        // rebuild it from their value (see marshakOnProc).
        {"MarshakRadiation",
         {T, {"refValue", "@value", true}, {"refGradient", "@zero", true}, {"valueFraction", "@one", true}, V}},
        // Without refValue in the file all three are reset and value = 0.
        {"greyDiffusiveRadiation", mixedRadiation},
        {"compressible::thermalBaffle1D<hConstSolidThermoPhysics>", baffle1DForm(false)},
        {"compressible::thermalBaffle1D<hPowerSolidThermoPhysics>", baffle1DForm(false)},
        {"greyDiffusiveRadiation+ref", {T, {"refValue"}, {"refGradient"}, {"valueFraction"}, V}},
    };
    return forms;
}

// OpenFOAM v2412's written forms where they differ from v1912's: the
// wall functions write their blending and their coefficients only when they
// differ from the defaults (wallFunctionCoefficients, wallFunctionBlenders).
// OpenFOAM 13/14 written forms of the library types decomposePar
// constructs with controlDict libs (atmosphericModels and what it links;
// from their write functions' entry order).
const std::map<std::string, LibForm>& libraryFormsFoundation() {
    static const LibKey T{"type"}, V{"value"};
    const auto sc = [](const char* key, const char* def = nullptr) {
        return LibKey{key, def, false, false, false, true};
    };
    static const LibForm nut = {T, sc("Cmu", "0.09"), sc("kappa", "0.41"), sc("E", "9.8"), V};
    static const LibForm atm = {T,        {"z0"},   {"flowDir"}, {"zDir"}, sc("kappa", "0.41"), sc("Cmu", "0.09"),
                                {"Uref"}, {"Zref"}, {"zGround"}, V};
    static const std::map<std::string, LibForm> forms = {
        {"nutkWallFunction", nut},
        {"nutUWallFunction", nut},
        {"nutLowReWallFunction", nut},
        {"nutkAtmRoughWallFunction", {T, sc("Cmu", "0.09"), sc("kappa", "0.41"), sc("E", "9.8"), {"z0"}, V}},
        // OpenFOAM 14's atmospheric boundary layer conditions.
        {"nutAtmosphericBoundaryLayerWallFunction", nut},
        {"atmosphericBoundaryLayerVelocity", {T, {"phi", "phi", false, false, true}, V}},
        {"atmosphericBoundaryLayerTurbulentKineticEnergy", {T, {"phi", "phi", false, false, true}, V}},
        {"atmosphericBoundaryLayerTurbulentEpsilon", {T, {"phi", "phi", false, false, true}, V}},
        {"epsilonWallFunction", {T, V}},
        {"kqRWallFunction", {T, V}},
        {"compressible::alphatWallFunction", {T, sc("Prt", "0.85"), V}},
        {"atmBoundaryLayerInletVelocity", atm},
        {"atmBoundaryLayerInletK", atm},
        {"atmBoundaryLayerInletEpsilon", atm},
        {"turbulentMixingLengthDissipationRateInlet", {T, sc("mixingLength"), {"phi", "phi"}, {"k", "k"}, V}},
    };
    return forms;
}

const std::map<std::string, LibForm>& libraryForms2412() {
    static const LibKey T{"type"}, V{"value"};
    const auto sd = [](const char* key, const char* def) { return LibKey{key, def, false, false, true, true}; };
    static const LibKey blending{"blending", "stepwise"};
    static const std::map<std::string, LibForm> forms = {
        {"nutkWallFunction", {T, {"U"}, sd("Cmu", "0.09"), sd("kappa", "0.41"), sd("E", "9.8"), blending, V}},
        // atmNutkWallFunction: nutWallFunction's entries (no blending), then
        // boundNut if true and the z0 PatchFunction1.
        {"atmNutkWallFunction",
         {T,
          {"U"},
          sd("Cmu", "0.09"),
          sd("kappa", "0.41"),
          sd("E", "9.8"),
          {"boundNut", "0", false, true, true},
          {"z0", "@patchFunction1"},
          V}},
        {"compressible::thermalBaffle1D<hConstSolidThermoPhysics>", baffle1DForm()},
        {"compressible::thermalBaffle1D<hPowerSolidThermoPhysics>", baffle1DForm()},
        // (acousticWaveTransmissive::write: advectiveSpeed, then the value.)
        {"acousticWaveTransmissive", {T, LibKey{"advectiveSpeed", nullptr, false, false, false, true}, V}},
        {"epsilonWallFunction",
         {T,
          blending,
          {"lowReCorrection", "0", false, true, true},
          sd("Cmu", "0.09"),
          sd("kappa", "0.41"),
          sd("E", "9.8"),
          V}},
        {"omegaWallFunction",
         {T, blending, sd("beta1", "0.075"), sd("Cmu", "0.09"), sd("kappa", "0.41"), sd("E", "9.8"), V}},
        // (thermoTools: Prt, kappa, E only when they differ.)
        {"compressible::alphatWallFunction", {T, sd("Prt", "0.85"), V}},
        {"compressible::alphatJayatillekeWallFunction", {T, sd("Prt", "0.85"), sd("kappa", "0.41"), sd("E", "9.8"), V}},
        // Read: refValue 0, refGradient 0, valueFraction 1; mixed::write
        // (its source 0 too), then the names and alphaMin if different.
        {"permeableAlphaPressureInletOutletVelocity",
         {T,
          {"refValue", "@zero", true},
          {"refGradient", "@zero", true},
          {"valueFraction", "@one", true},
          {"source", "@zero", true},
          V,
          {"phi", "phi", false, false, true},
          {"rho", "rho", false, false, true},
          {"alpha", "none", false, false, true},
          sd("alphaMin", "1")}},
        // Read: refValue 1, refGradient 0, valueFraction 0; then the p
        // PatchFunction1 ("uniform v" written "constant v").
        {"prghPermeableAlphaTotalPressure",
         {T,
          {"refValue", "@one", true},
          {"refGradient", "@zero", true},
          {"valueFraction", "@zero", true},
          {"source", "@zero", true},
          V,
          {"phi", "phi", false, false, true},
          {"rho", "rho", false, false, true},
          {"U", "U", false, false, true},
          {"alpha", "none", false, false, true},
          sd("alphaMin", "1"),
          {"p", "@patchFunction1"}}},
    };
    static const std::map<std::string, LibForm> withAbl = [] {
        // atmBoundaryLayer::write: initABL (off once evaluated), kappa, Cmu,
        // C1, C2, the Function1s flowDir, zDir, Uref, Zref and the
        // PatchFunction1s z0, d; after phi (if not phi), before the value.
        std::map<std::string, LibForm> m = forms;
        const LibForm abl = {T,
                             {"phi", "phi", false, false, true},
                             {"initABL", "0", true},
                             {"kappa", "0.41", false, false, false, true},
                             {"Cmu", "0.09", false, false, false, true},
                             {"C1", "0", false, false, false, true},
                             {"C2", "1", false, false, false, true},
                             {"flowDir", "@function1:3"},
                             {"zDir", "@function1:3"},
                             {"Uref", "@function1:1"},
                             {"Zref", "@function1:1"},
                             {"z0", "@patchFunction1"},
                             {"d", "@patchFunction1"},
                             V};
        for (const char* t : {"atmBoundaryLayerInletVelocity", "atmBoundaryLayerInletK", "atmBoundaryLayerInletEpsilon",
                              "atmBoundaryLayerInletOmega"})
            m[t] = abl;
        return m;
    }();
    return withAbl;
}

void libraryForm(io::PatchFieldData& pd, int nc, label size, const std::vector<double>& full,
                 const io::WriteOptions& wo, const std::string& where, const char* tool = kTool) {
    const bool esi24 = !io::foundationDialect() && io::esiVersion() >= 2412;
    if (io::foundationDialect() && (pd.type.rfind("atmBoundaryLayerInlet", 0) == 0) &&
        pd.dict.findEntry("offset", false, false))
        io::refuse(tool, where + ": " + pd.type + " with offset");
    const auto& forms = io::foundationDialect()                      ? libraryFormsFoundation()
                        : esi24 && libraryForms2412().count(pd.type) ? libraryForms2412()
                                                                     : libraryForms();
    if (esi24 && libraryForms2412().count(pd.type)) {
        // (wallFunctionBlenders: n only with binomial blending.)
        const std::string b = pd.dict.getOrDefault<std::string>("blending", "stepwise");
        if (b != "stepwise" && b != "max" && b != "exponential" && b != "tanh")
            io::refuse(tool, where + ": " + pd.type + " blending " + b);
    }
    if (esi24 && pd.type == "turbulentDigitalFilterInlet") {
        // (v2412 constructs it for scalars and vectors: field_files.cpp's form.)
        writtenForm(pd, {}, nc, size, false, wo, where, tool, "", nullptr);
        return;
    }
    std::string formName = pd.type;
    if (pd.type.rfind("compressible::thermalBaffle1D", 0) == 0) {
        // (Written by createBaffles or a solver: the mixed entries are
        // there; a hand-written file gets them from the constructor.)
        for (const char* k : {"refValue", "refGradient", "valueFraction", "sampleMode"})
            if (!pd.dict.findEntry(k, false, false))
                io::refuse(tool, where + ": " + pd.type + " without " + k + " (createBaffles writes it)");
        for (const char* k : {"offsetMode", "offset", "offsets", "distance", "sampleDatabase"})
            if (pd.dict.findEntry(k, false, false)) io::refuse(tool, where + ": " + pd.type + " with " + k);
    }
    if (pd.type == "MarshakRadiation" || pd.type == "greyDiffusiveRadiation") {
        // writeEntryIfDifferent("T") comes after the value.
        if (const io::Entry* t = pd.dict.findEntry("T", false, false);
            t && !(t->isStream() && t->stream().size() == 1 && t->stream()[0].text == "T"))
            io::refuse(tool, where + ": " + pd.type + " with T other than T");
        if (pd.type == "greyDiffusiveRadiation") {
            if (pd.dict.findEntry("refValue", false, false)) {
                formName += "+ref";
            } else {
                pd.value.assign(1, 0.0);
                pd.valueUniform = true;
                pd.valueInPlace = false;
            }
        }
    }
    const auto it = forms.find(formName);
    if (it == forms.end()) io::refuse(tool, where + ": patch type " + pd.type + " (written form not decoded)");
    const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
    auto uniformText = [&](double v, int n, const char* type) {
        std::vector<double> x(static_cast<std::size_t>(size) * n, 0.0);
        for (double& e : x) e = v;
        return dictFieldText(x, n, type, wo);
    };
    io::Dictionary out;
    bool value = false, inPlace = false;
    for (const LibKey& k : it->second) {
        const std::string key = k.key;
        if (key == "type") {
            out.setText("type", pd.type);
            if (const io::Entry* pt = pd.dict.findEntry("patchType", false, false)) out.set("patchType", pt->stream());
            continue;
        }
        if (key == "value") {
            // The writer puts the value last; a form with entries after it
            // (nutUBlendedWallFunction's n) writes it in place.
            if (!pd.hasValue) io::refuse(tool, where + ": " + pd.type + " without a value");
            value = true;
            if (&k != &it->second.back()) {
                out.setText("value", dictFieldText(full, nc, ltype, wo));
                inPlace = true;
            }
            continue;
        }
        if (k.fixed) {
            const std::string d = k.def;
            out.setText(key, d == "@zero"    ? uniformText(0, nc, ltype)
                             : d == "@one"   ? uniformText(1, 1, "scalar")
                             : d == "@value" ? dictFieldText(full, nc, ltype, wo)
                                             : d);
            continue;
        }
        const io::Entry* e = pd.dict.findEntry(key, false, false);
        if (k.def && std::string(k.def).rfind("@function1:", 0) == 0) {
            writeFunction1(pd.dict, key, std::string(k.def).back() - '0', out, tool, where, &wo);
            continue;
        }
        if (k.def && std::string(k.def) == "@patchFunction1") {
            // A uniform PatchFunction1 (ConstantField): "constant v".
            const io::TokenList* ts = e && e->isStream() ? &e->stream() : nullptr;
            const bool plain = ts && ts->size() == 1 && (*ts)[0].isNumber();
            if (!plain && (!ts || ts->size() != 2 || !((*ts)[0].isWord("uniform") || (*ts)[0].isWord("constant")) ||
                           !(*ts)[1].isNumber()))
                io::refuse(tool, where + ": " + pd.type + " " + key + " other than a uniform scalar");
            std::string t = "constant ";
            io::appendScalar(t, (*ts)[plain ? 0 : 1].number(), wo.precision);
            out.setText(key, t);
            continue;
        }
        if (!e) {
            if (k.def && !k.ifDifferent) out.setText(key, k.def);
            continue;
        }
        if (k.ifDifferent && e->isStream() && e->stream().size() == 1 && e->stream()[0].text == k.def) continue;
        // (writeEntryIfDifferent compares values: numbers and switches.)
        if (k.ifDifferent && k.scalar && e->isStream() && e->stream().size() == 1 && e->stream()[0].isNumber() &&
            e->stream()[0].number() == std::stod(k.def))
            continue;
        if (k.ifDifferent && k.boolean && e->isStream() && e->stream().size() == 1) {
            const std::string w =
                e->stream()[0].isNumber() ? (e->stream()[0].number() != 0 ? "1" : "0") : e->stream()[0].text;
            const bool on = w == "true" || w == "on" || w == "yes" || w == "y" || w == "1";
            if ((on ? "1" : "0") == std::string(k.def)) continue;
        }
        if (k.scalar) {
            const io::TokenList& ts = e->stream();
            if (ts.size() != 1 || !ts[0].isNumber()) io::refuse(tool, where + ": " + key + " is not a number");
            std::string t;
            io::appendScalar(t, ts[0].number(), wo.precision);
            out.setText(key, t);
        } else if (e->isDict()) {
            out.set(key, e->dict());
        } else if (k.boolean) {
            const io::TokenList& ts = e->stream();
            // (A number reads as a switch: 0 off, anything else on.)
            const std::string w = ts.size() != 1     ? ""
                                  : ts[0].isNumber() ? (ts[0].number() != 0 ? "1" : "0")
                                                     : ts[0].text;
            const bool on = w == "true" || w == "on" || w == "yes" || w == "y" || w == "1";
            const bool off = w == "false" || w == "off" || w == "no" || w == "n" || w == "0" || w == "none";
            if (!on && !off) io::refuse(tool, where + ": " + key + " is not a switch");
            out.setText(key, on ? "1" : "0");
        } else {
            out.set(key, e->stream());
        }
    }
    pd.hasValue = value;
    pd.typeInPlace = true;
    if (inPlace) pd.valueInPlace = true;
    pd.dict = std::move(out);
}

// Patch fields as read on a patch without faces, as the fields of every
// processor but the master are first constructed (and the reconstructed
// field on the master), then given their faces by rmap.
// uniformFixedValue with a constant uniformValue (PatchFunction1
// ConstantField): its value is Zero, and that is what is written:
// `constant 0`, value 0 on every face.
void zeroConstantUniformValue(io::PatchFieldData& pd, label size) {
    // pressureInletOutletVelocity: tangentialVelocity read with no faces is
    // empty, rmap skips an empty one, and write() leaves it out.
    if (pd.type == "pressureInletOutletVelocity") pd.dict.remove("tangentialVelocity");
    if (pd.type != "uniformFixedValue") return;
    const io::Entry* e = pd.dict.findEntry("uniformValue", false, false);
    if (!e || !e->isStream() || e->stream().empty() || !e->stream()[0].isWord("constant")) return;
    const io::TokenList& t = e->stream();
    std::size_t nc = 1;
    if (t.size() > 1 && t[1].isPunct('(')) nc = t.size() - 3;
    io::TokenList z{io::Token::makeWord("constant")};
    if (nc == 1) {
        z.push_back(io::Token::makeLabel(0));
    } else {
        z.push_back(io::Token::makePunct('('));
        for (std::size_t k = 0; k < nc; ++k) z.push_back(io::Token::makeLabel(0));
        z.push_back(io::Token::makePunct(')'));
    }
    pd.dict.set("uniformValue", z);
    pd.hasValue = true;
    pd.valueUniform = false;
    pd.value.assign(static_cast<std::size_t>(size) * nc, 0.0);
}

// A processor's MarshakRadiation entries: the master's keep the undecomposed
// size, the others are rebuilt from the processor's value by the
// dictionary constructor.
void marshakOnProc(io::PatchFieldData& pd, const io::PatchFieldData& src, int proc, label size,
                   const io::WriteOptions& wo) {
    if (proc != 0) zeroConstantUniformValue(pd, size);
    if (pd.type != "MarshakRadiation") return;
    for (const char* k : {"refValue", "refGradient", "valueFraction"}) {
        if (proc == 0) {
            pd.dict.set(k, src.dict.findEntry(k, false, false)->stream());
            continue;
        }
        std::vector<double> v;
        if (std::string(k) == "refValue")
            v = pd.value;
        else
            v.assign(static_cast<std::size_t>(size), std::string(k) == "valueFraction" ? 1.0 : 0.0);
        pd.dict.setText(k, dictFieldText(v, 1, "scalar", wo));
    }
}

// The field as redistributePar reads and writes it.
void realForm(io::FieldData& f, FieldKind kind, const std::string& path, const PolyMesh& mesh,
              const io::WriteOptions& wo, const std::vector<std::string>& libNames) {
    if (kind == FieldKind::other) io::refuse(kTool, path + ": field class " + f.className);
    // AMI patches: their values are interpolated across the AMI when the
    // processor fields are built (round-off of the weights included).
    for (const io::PatchFieldData& pd : f.patches)
        if (pd.type == "cyclicAMI" || pd.type == "cyclicACMI" || pd.type == "cyclicPeriodicAMI")
            io::refuse(kTool, path + ": patch " + pd.name + ": " + pd.type + " values (AMI-interpolated)");
    // processorCyclic values are the cells across the cyclic, transformed
    // across a rotational one.
    for (const Patch& mp : mesh.patches)
        if (mp.coupling.transform == "rotational")
            io::refuse(kTool, path + ": rotational cyclic patch " + mp.name +
                                  " (processorCyclic patches need transformed values)");
    // Only dimensions, oriented (a flux: OpenFOAM's GeometricField writes it,
    // and decomposePar negates its values seen from the neighbour side),
    // internalField and boundaryField are written back.
    io::Dictionary kept;
    if (const io::Entry* e = f.extra.findEntry("oriented", false, false);
        e && e->isStream() && !io::foundationDialect())
        kept.set("oriented", e->stream());
    f.extra = std::move(kept);
    if (kind != FieldKind::vol) {
        for (const io::PatchFieldData& pd : f.patches)
            if (!finiteVolumeTypes().count(pd.type) && pd.type != "generic")
                io::refuse(kTool, path + ": " + pd.type + " on a surface field");
        return;
    }
    const int nc = f.nComponents;
    const auto internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
    for (std::size_t p = 0; p < f.patches.size(); ++p) {
        io::PatchFieldData& pd = f.patches[p];
        if (!finiteVolumeTypes().count(pd.type)) {
            const Patch& mp = mesh.patches[p];
            if (pd.type == "kqRWallFunction" || pd.type == "overset" || pd.type == "freeSurfaceVelocity") {
                // zeroGradient's dictionary constructor: value = the cells' values.
                pd.value.clear();
                for (label i = 0; i < mp.size; ++i)
                    for (int k = 0; k < nc; ++k)
                        pd.value.push_back(internal[static_cast<std::size_t>(mesh.owner[mp.start + i] * nc + k)]);
                pd.valueUniform = false;
                pd.valueInPlace = false;
                pd.hasValue = true;
            }
            if (pd.type == "freeSurfacePressure" && !pd.hasValue && pd.dict.findEntry("pa", false, false)) {
                // Without a value it is pa.
                pd.value = io::readPatchEntry(pd.dict, "pa", 1, static_cast<std::size_t>(mp.size));
                pd.valueUniform = false;
                pd.hasValue = true;
            }
            // Types no library redistributePar loads defines (solver-only
            // ones such as tractionDisplacement): generic, as read.
            if (!anyLibraryPatchType(f.className, pd.type) && !libraryForms().count(pd.type)) continue;
            // v2412 moved the coupled-temperature and heat-flux conditions to
            // libthermoTools, which its redistributePar does not link: they
            // are generic there (their entries as read, the value last).
            if (gEsi24Maps && thermoToolsPatchType(pd.type) &&
                libraryPatchType(f.className, pd.type, libNames) == LibraryPatchType::generic) {
                for (const io::Entry* e : pd.dict.entries()) {
                    if (!e->isStream() || e->keyword() == "value") continue;
                    const auto& ts = e->stream();
                    if (!ts.empty() && (ts[0].isWord("uniform") || ts[0].isWord("nonuniform")))
                        io::refuse(kTool, path + ": patch " + mp.name + ": " + pd.type + " with the field entry " +
                                              e->keyword() + " (generic in v2412)");
                }
                spaceGenericEntries(pd, wo);
                pd.valueInPlace = false;
                continue;
            }
            std::vector<double> full;
            if (pd.hasValue) full = f.patchValues(p, static_cast<std::size_t>(mp.size));
            libraryForm(pd, nc, mp.size, full, wo, path + ": patch " + mp.name);
        }
    }
    std::vector<io::PatchFieldData> lib;
    for (std::size_t p = 0; p < f.patches.size(); ++p) lib.push_back(f.patches[p]);
    rewritePatchesAsRead(f, internal, nc, mesh, wo, path, kTool, f.name);
    // Library types were settled above (rewritePatchesAsRead keeps unknown
    // types as they are).
    for (std::size_t p = 0; p < f.patches.size(); ++p)
        if (!finiteVolumeTypes().count(lib[p].type)) f.patches[p] = lib[p];
}

// ----------------------------------------------------------- procAddressing

// mapDistributePolyMesh of a decomposition (all cells start on the master)
// as each processor writes it.
std::vector<std::string> procAddressing(const PolyMesh& mesh, const io::MeshExtras& baseExtras,
                                        const std::vector<label>& cellProc, const std::vector<ProcMesh>& procs) {
    const int nProcs = static_cast<int>(procs.size());
    const label nPatches = static_cast<label>(mesh.patches.size());
    // The last patch that is neither empty nor coupled takes the exposed
    // internal faces (fvMeshDistribute::findNonEmptyPatch).
    label exposedPatch = -1;
    for (label q = nPatches - 1; q >= 0 && exposedPatch < 0; --q) {
        const std::string& t = mesh.patches[q].type;
        if (t != "empty" && t != "cyclic" && t != "cyclicAMI" && t != "cyclicACMI" && t != "cyclicSlip" &&
            t != "processor" && t != "processorCyclic" && t != "nonConformalCyclic")
            exposedPatch = q;
    }
    if (exposedPatch < 0) io::refuse(kTool, "no patch that is neither empty nor coupled");
    for (int p = 0; p < nProcs; ++p)
        if (procs[p].cellAddr.empty()) io::refuse(kTool, "an empty processor domain");

    // Elements sent to each processor, in the order the master sends them.
    std::vector<std::vector<label>> sendPoints(nProcs), sendFaces(nProcs), sendCells(nProcs);
    for (label c = 0; c < mesh.nCells; ++c) sendCells[cellProc[c]].push_back(c);
    {
        std::vector<std::vector<label>> pts(nProcs);
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const label* v = mesh.face(f);
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const int po = cellProc[mesh.owner[f]];
                pts[po].push_back(v[k]);
                if (f < mesh.nInternalFaces()) pts[cellProc[mesh.neighbour[f]]].push_back(v[k]);
            }
        }
        for (int p = 0; p < nProcs; ++p) {
            std::sort(pts[p].begin(), pts[p].end());
            pts[p].erase(std::unique(pts[p].begin(), pts[p].end()), pts[p].end());
            sendPoints[p] = pts[p];
        }
    }
    // Cyclic faces whose partner goes to another processor are cut: they
    // move into the exposed patch, after its other faces.
    std::vector<label> partner(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (label q = 0; q < nPatches; ++q) {
        const Patch& pp = mesh.patches[q];
        if (pp.type != "cyclic") continue;
        std::string nb;
        if (!baseExtras.patches[q].dict.readIfPresent("neighbourPatch", nb))
            io::refuse(kTool, "cyclic patch " + pp.name + " without neighbourPatch");
        for (label r = 0; r < nPatches; ++r)
            if (mesh.patches[r].name == nb)
                for (label i = 0; i < pp.size; ++i) partner[pp.start + i] = mesh.patches[r].start + i;
    }
    auto cut = [&](label f) { return partner[f] >= 0 && cellProc[mesh.owner[f]] != cellProc[mesh.owner[partner[f]]]; };
    for (int p = 0; p < nProcs; ++p) {
        auto& out = sendFaces[p];
        std::vector<label> exposed, cutFaces;  // signed, +1 encoded
        for (label f = 0; f < mesh.nInternalFaces(); ++f) {
            const int po = cellProc[mesh.owner[f]], pn = cellProc[mesh.neighbour[f]];
            if (po == p && pn == p)
                out.push_back(f + 1);
            else if (po == p)
                exposed.push_back(f + 1);
            else if (pn == p)
                exposed.push_back(-(f + 1));
        }
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
            if (cellProc[mesh.owner[f]] == p && cut(f)) cutFaces.push_back(f + 1);
        for (label q = 0; q < nPatches; ++q) {
            const Patch& pp = mesh.patches[q];
            std::vector<label> own;
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                if (cellProc[mesh.owner[f]] == p && !cut(f)) own.push_back(f + 1);
            // The master removes the other cells (exposed faces keep their
            // lower labels); the others get a subset (exposed faces last).
            if (q == exposedPatch && p == 0) out.insert(out.end(), exposed.begin(), exposed.end());
            out.insert(out.end(), own.begin(), own.end());
            if (q == exposedPatch && p != 0) out.insert(out.end(), exposed.begin(), exposed.end());
            if (q == exposedPatch) out.insert(out.end(), cutFaces.begin(), cutFaces.end());
        }
    }

    std::vector<label> patchPoints(static_cast<std::size_t>(nPatches));
    for (label q = 0; q < nPatches; ++q) {
        std::set<label> s;
        const Patch& pp = mesh.patches[q];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k) s.insert(mesh.face(f)[k]);
        patchPoints[q] = static_cast<label>(s.size());
    }

    std::vector<std::string> texts(nProcs);
    for (int p = 0; p < nProcs; ++p) {
        const ProcMesh& pm = procs[p];
        const bool master = p == 0;
        DistMap pm_, fm, cm, qm;
        // Where each element received from the master goes.
        auto construct = [&](const std::vector<label>& sent, const std::vector<label>& addr, bool encoded) {
            std::map<label, label> where;
            for (std::size_t i = 0; i < addr.size(); ++i) where[addr[i]] = static_cast<label>(i);
            std::vector<label> out;
            for (label s : sent) {
                const auto it = where.find(s);
                if (it == where.end()) throw std::runtime_error("redistributePar: inconsistent processor addressing");
                out.push_back(encoded ? it->second + 1 : it->second);
            }
            return out;
        };
        std::vector<label> fpa;
        for (const ProcFace& pf : pm.faces) fpa.push_back(pf.flip ? -(pf.orig + 1) : pf.orig + 1);
        for (DistMap* m : {&pm_, &fm, &cm, &qm}) {
            m->subMap.assign(nProcs, {});
            m->constructMap.assign(nProcs, {});
        }
        pm_.constructSize = pm.mesh.nPoints();
        fm.constructSize = pm.mesh.nFaces();
        fm.flip = true;
        cm.constructSize = pm.mesh.nCells;
        qm.constructSize = static_cast<label>(pm.mesh.patches.size());
        std::vector<label> nonProc;
        for (label q = 0; q < nPatches; ++q) nonProc.push_back(q);
        if (master)
            for (int r = 0; r < nProcs; ++r) {
                pm_.subMap[r] = sendPoints[r];
                fm.subMap[r] = sendFaces[r];
                cm.subMap[r] = sendCells[r];
                qm.subMap[r] = nonProc;
            }
        else
            qm.subMap[p] = nonProc;
        pm_.constructMap[0] = construct(sendPoints[p], pm.pointAddr, false);
        fm.constructMap[0] = construct(sendFaces[p], fpa, true);
        cm.constructMap[0] = construct(sendCells[p], pm.cellAddr, false);
        qm.constructMap[0] = nonProc;
        if (!master) qm.constructMap[p] = nonProc;

        std::string s;
        if (master) {
            s += std::to_string(mesh.nPoints()) + " " + std::to_string(mesh.nFaces()) + " " +
                 std::to_string(mesh.nCells) + "\n";
            std::vector<label> sizes, starts;
            for (const Patch& pp : mesh.patches) {
                sizes.push_back(pp.size);
                starts.push_back(pp.start);
            }
            s += listText(sizes) + "\n" + listText(starts) + "\n" + listText(patchPoints) + "\n";
        } else {
            const std::vector<label> zeros(static_cast<std::size_t>(nPatches), 0);
            s += "0 0 0\n" + listText(zeros) + "\n" + listText(zeros) + "\n" + listText(zeros) + "\n";
        }
        s += mapText(pm_) + "\n" + mapText(fm) + "\n" + mapText(cm) + "\n" + mapText(qm);
        texts[p] = s;
    }
    return texts;
}

void writeProcAddressing(const fs::path& path, const std::string& body, const io::WriteOptions& wo) {
    std::string s = io::fileHeader("mapDistributePolyMesh", "constant/polyMesh", "procAddressing", wo);
    s += (gEsi24Maps ? "" : "\n") + body + io::fileFooter();
    io::writeFileContents(path.string(), s, wo.compress);
}

// processorCyclic patches get the tag v1912 derives from the cyclic name:
// "tag N;" after referPatch, N = lookup3 hash mod 32768 of the owner half of
// the cyclic pair.
void addProcessorCyclicTags(const fs::path& boundaryPath, const std::vector<std::uint32_t>& tags) {
    std::istringstream in(io::readFileContents(boundaryPath.string()));
    std::string line, out;
    std::size_t k = 0;
    bool inProcCyclic = false;
    while (std::getline(in, line)) {
        out += line + "\n";
        if (line.find("type") != std::string::npos && line.find("processorCyclic;") != std::string::npos)
            inProcCyclic = true;
        if (inProcCyclic && line.find("referPatch") != std::string::npos) {
            if (k >= tags.size()) throw std::runtime_error("redistributePar: processorCyclic patches differ");
            out += "        tag             " + std::to_string(tags[k++]) + ";\n";
            inProcCyclic = false;
        }
    }
    if (k != tags.size()) throw std::runtime_error("redistributePar: processorCyclic patches differ");
    io::writeFileContents(boundaryPath.string(), out, false);
}

}  // namespace

void decomposeLibraryForms(io::FieldData& f, const std::string& path, const PolyMesh& mesh, const io::WriteOptions& wo,
                           const std::vector<std::string>& libs, const char* tool) {
    const int nc = f.nComponents;
    std::vector<double> internal;
    for (std::size_t p = 0; p < f.patches.size(); ++p) {
        io::PatchFieldData& pd = f.patches[p];
        if (libraryPatchType(f.className, pd.type, libs) != LibraryPatchType::library) continue;
        if (internal.empty()) internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
        const Patch& mp = mesh.patches[p];
        // (v2412's oversetFvPatchField keeps a value it is given; OpenFOAM
        // 13/14 epsilonWallFunction: wallCellWallFunction's constructor
        // applies a zero-gradient condition too.)
        const bool oversetValue = pd.type == "overset" && pd.hasValue && pd.dict.findEntry("value", false, false) &&
                                  !io::foundationDialect() && io::esiVersion() >= 2412;
        if ((pd.type == "kqRWallFunction" || pd.type == "overset" || pd.type == "freeSurfaceVelocity" ||
             (io::foundationDialect() && pd.type == "epsilonWallFunction")) &&
            !oversetValue) {
            // zeroGradient's dictionary constructor: value = the cells' values.
            pd.value.clear();
            for (label i = 0; i < mp.size; ++i)
                for (int k = 0; k < nc; ++k)
                    pd.value.push_back(internal[static_cast<std::size_t>(mesh.owner[mp.start + i] * nc + k)]);
            pd.valueUniform = false;
            pd.valueInPlace = false;
            pd.hasValue = true;
        }
        if (io::foundationDialect() &&
            (pd.type == "epsilonWallFunction" || pd.type == "epsilonmWallFunction" || pd.type == "omegaWallFunction")) {
            // OpenFOAM 13's wallCellWallFunction: the dictionary constructor
            // sets the value to the cells' values (the file's is ignored);
            // omega writes beta1 and blended (a Switch, as read) first.
            io::Dictionary out;
            if (pd.type == "omegaWallFunction") {
                std::string b1;
                io::appendScalar(b1, pd.dict.getOrDefault<double>("beta1", 0.075), wo.precision);
                out.setText("beta1", b1);
                const io::Entry* bl = pd.dict.findEntry("blended", false, false);
                out.setText("blended", bl && bl->isStream() && bl->stream().size() == 1 ? bl->stream()[0].text
                                                                                        : std::string("false"));
            }
            out.setText("type", pd.type);
            pd.value.clear();
            for (label i = 0; i < mp.size; ++i)
                pd.value.push_back(internal[static_cast<std::size_t>(mesh.owner[mp.start + i])]);
            pd.valueUniform = false;
            pd.valueInPlace = false;
            pd.hasValue = true;
            pd.typeInPlace = true;
            pd.dict = std::move(out);
            continue;
        }
        if (pd.type == "freeSurfacePressure" && !pd.hasValue) {
            // Without a value it is pa.
            if (!pd.dict.findEntry("pa", false, false)) io::refuse(tool, path + ": freeSurfacePressure without pa");
            pd.value = io::readPatchEntry(pd.dict, "pa", 1, static_cast<std::size_t>(mp.size));
            pd.valueUniform = false;
            pd.hasValue = true;
        }
        std::vector<double> full;
        if (pd.hasValue) full = f.patchValues(p, static_cast<std::size_t>(mp.size));
        libraryForm(pd, nc, mp.size, full, wo, path + ": patch " + mp.name, tool);
    }
}

namespace {

// Replace the `location` entry of a case file's header (the text before
// the first closing brace).
void relocate(const fs::path& file, const std::string& location) {
    std::string text = io::readFileContents(file.string());
    const std::size_t end = text.find('}');
    const std::size_t at = text.find("location", 0);
    if (end == std::string::npos || at == std::string::npos || at > end) return;
    const std::size_t semi = text.find(';', at);
    if (semi == std::string::npos || semi > end) return;
    text.replace(at, semi + 1 - at, "location    \"" + location + "\";");
    io::writeFileContents(file.string(), text, false);
}

// A mesh without cells with the undecomposed case's patches (redistributePar
// writes one for every processor that held no mesh).
void writeEmptyMesh(const PolyMesh& base, const io::MeshExtras& baseExtras, const fs::path& dir,
                    const io::WriteOptions& wo, const std::string& location = "constant/polyMesh") {
    PolyMesh empty;
    empty.faceOffsets = {0};
    for (const Patch& p : base.patches) {
        if (p.type == "processor" || p.type == "processorCyclic") continue;
        Patch q;
        q.name = p.name;
        q.type = p.type;
        empty.patches.push_back(q);
    }
    io::MeshExtras ex;
    for (std::size_t q = 0; q < base.patches.size(); ++q)
        if (base.patches[q].type != "processor" && base.patches[q].type != "processorCyclic")
            ex.patches.push_back(baseExtras.patches[q]);
    std::error_code ec;
    fs::create_directories(dir, ec);
    io::writePolyMesh(empty, dir.string(), wo, &ex, location);
    for (const char* f : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing", "boundaryProcAddressing"})
        io::writeFileContents((dir / f).string(),
                              io::fileHeader("labelList", location, f, wo) + "\n0()\n" + io::fileFooter(), wo.compress);
}

// Copy a directory tree, the copies' headers given `location` (files) or
// `location`/<subdirectory> (files in subdirectories).
void copyRelocated(const fs::path& from, const fs::path& to, const std::string& location) {
    std::error_code ec;
    fs::create_directories(to, ec);
    for (const auto& e : fs::directory_iterator(from)) {
        const fs::path dst = to / e.path().filename();
        if (e.is_directory()) {
            copyRelocated(e.path(), dst, location + "/" + e.path().filename().string());
        } else {
            fs::copy_file(e.path(), dst, fs::copy_options::overwrite_existing);
            relocate(dst, location);
        }
    }
}

}  // namespace

// Redistribution between processor counts (no -decompose/-reconstruct,
// processor directories present): the fields of one time joined on the
// undecomposed mesh (the processors' cellProcAddressing), then decomposed
// with the (new) decomposeParDict. As v1912 (no -overwrite), the new
// processor meshes and fields go to the next time (time + deltaT), each
// processor that held no mesh gets an empty one in constant, and -cellDist
// writes the wanted distribution as cellDist on the old processors at the
// time read. The processor meshes are decomposePar's (cell, face and point
// order differ from fvMeshDistribute's).
int uncollateProcessors(const fs::path& root, const char* tool);  // (par.cpp)

void collateProcessors2412(const fs::path& root, int nProcs);  // par.cpp
void releaseUncollated();                                      // par.cpp

int redistributeCounts(const fs::path& root, const std::string& dictFile, bool latest, const std::string& time,
                       bool cellDist, const std::string& region, bool overwrite, bool area);

int redistributeParWork(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".", time, dictFile, region;
        bool decompose = false, reconstruct = false, latest = false, cellDist = false, noZero = false, withZero = false,
             newTimes = false, overwrite = false, noFiniteArea = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-overwrite")
                overwrite = true;
            else if (s == "-parallel" || s == "-constant")
                ;  // -constant: the mesh in constant is always handled (v2412 adds the constant time)
            else if (s == "-decompose")
                decompose = true;
            else if (s == "-reconstruct")
                reconstruct = true;
            else if (s == "-latestTime")
                latest = true;
            else if (s == "-time")
                time = value();
            else if (s == "-noZero")
                noZero = true;
            else if (s == "-withZero")
                withZero = true;
            else if (s == "-newTimes")
                newTimes = true;
            else if (s == "-cellDist")
                cellDist = true;
            else if (s == "-no-finite-area" && !io::foundationDialect() && io::esiVersion() >= 2412)
                noFiniteArea = true;  // v2412+: the finite-area mesh and fields are left alone
            else if (s == "-decomposeParDict")
                dictFile = value();
            else if (s == "-mergeTol")
                (void)value();
            else if (s == "-region") {
                region = value();
                if (region == "region0") region.clear();
                if (!region.empty() && io::foundationDialect()) io::refuse(kTool, "-region " + region);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela redistributePar [-case <dir>] [-decompose | -reconstruct] [-parallel]\n"
                             "       [-latestTime] [-time <ranges>] [-cellDist] [-decomposeParDict <file>]\n"
                             "Decompose or reconstruct a case as OpenFOAM's redistributePar does (run without\n"
                             "MPI: numberOfSubdomains processors).\n";
                return 0;
            } else if (s == "-allRegions" || s == "-dry-run") {
                io::refuse(kTool, s);
            } else {
                throw std::runtime_error("unknown option " + s + " (vela redistributePar -help)");
            }
        }
        if (decompose && reconstruct) throw std::runtime_error("Cannot specify both -decompose and -reconstruct");
        const fs::path root(caseDir);
        std::error_code ec;
        const bool haveProcs = fs::is_directory(root / "processor0", ec);
        bool area = false;
        if (!decompose && !reconstruct && !noFiniteArea) {
            // (v2412+ redistributes the area mesh and fields with the mesh:
            // faMeshDistributor.)
            area = fs::is_directory(root / "processor0" / "constant" / "finite-area", ec);
            for (const auto& e : fs::directory_iterator(root, ec)) {
                const std::string n = e.path().filename().string();
                if (n.rfind("processors", 0) == 0 && fs::is_directory(e.path() / "constant" / "finite-area", ec))
                    area = true;
            }
            if (area && !region.empty()) io::refuse(kTool, "redistributing a decomposed finite-area mesh with -region");
            if (area && !fs::exists(root / "constant/finite-area/faMesh/faBoundary", ec))
                io::refuse(kTool,
                           "redistributing a decomposed finite-area mesh without the undecomposed area mesh "
                           "(constant/finite-area, as makeFaMesh writes it)");
            if (area && !overwrite)
                io::refuse(kTool, "redistributing a decomposed finite-area mesh into a new time (without -overwrite)");
        }
        if (!decompose && !reconstruct && haveProcs)
            return redistributeCounts(root, dictFile, latest, time, cellDist, region, overwrite, area);
        if (!decompose && !reconstruct && !haveProcs && region.empty()) {
            // A collated case (processors<N>): redistributed through
            // uncollated processor directories, the result gathered into
            // processors<new count> (processors<N> stays, as v2412 leaves
            // it).
            const int nCol = uncollateProcessors(root, kTool);
            if (nCol > 0) {
                const fs::path dp = dictFile.empty()           ? root / "system/decomposeParDict"
                                    : fs::exists(dictFile, ec) ? fs::path(dictFile)
                                                               : root / dictFile;
                const int nNew = io::readDictionary(dp.string()).get<int>("numberOfSubdomains");
                if (nNew < nCol) io::refuse(kTool, "redistributing a collated case to fewer processors");
                if (fs::exists(root / ("processors" + std::to_string(nNew)), ec))
                    io::refuse(kTool,
                               "redistributing a collated case over an existing processors" + std::to_string(nNew));
                // (The reconstruction inside would remove the uncollated
                // directories when it ends: they are this run's.)
                releaseUncollated();
                struct Uncollated {
                    fs::path root;
                    int n;
                    bool keep = false;
                    ~Uncollated() {
                        std::error_code e;
                        if (!keep)
                            for (int p = 0; p < n; ++p) fs::remove_all(root / ("processor" + std::to_string(p)), e);
                    }
                } uncollated{root, std::max(nCol, nNew)};
                // (Its steps write processor directories: gathered below.)
                io::fileHandler::Settings& fh = io::fileHandler::settings();
                const io::fileHandler::Kind kind = fh.kind;
                fh.kind = io::fileHandler::Kind::uncollated;
                const int rc = redistributeCounts(root, dictFile, latest, time, cellDist, region, overwrite, area);
                fh.kind = kind;
                if (rc == 0) {
                    // v2412 writes procAddressing as the old-to-new
                    // mapDistributePolyMesh; Vela's processors keep their
                    // addressing to the undecomposed mesh
                    // (cellProcAddressing etc.) and no procAddressing.
                    for (int p = 0; p < nNew; ++p) {
                        const fs::path pd = root / ("processor" + std::to_string(p)) / "constant";
                        fs::remove(pd / "polyMesh/procAddressing", ec);
                        fs::remove(pd / "finite-area/faMesh/procAddressing", ec);
                    }
                    collateProcessors2412(root, nNew);
                    uncollated.keep = true;
                }
                return rc;
            }
        }
        // A region's mesh and fields: constant/<region>/polyMesh, <time>/<region>.
        const fs::path meshRel =
            region.empty() ? fs::path("constant/polyMesh") : fs::path("constant") / region / "polyMesh";
        if (!region.empty() && decompose) io::refuse(kTool, "-decompose -region " + region);
        if (!decompose && !reconstruct) {
            // v1912 then decomposes into the next time without -overwrite and
            // writes empty meshes to the other processors' constant.
            io::refuse(kTool, "no processor directories without -decompose (decompose into a new time)");
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        gBinary = wo.binary;
        gEsi24Maps = !io::foundationDialect() && io::esiVersion() >= 2412;

        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        ParHooks hooks;
        io::WriteOptions fieldOpts = wo;
        hooks.procPatch = marshakOnProc;
        hooks.field = [&](io::FieldData& f, FieldKind kind, const std::string& path, const PolyMesh& mesh,
                          const io::MeshExtras&) {
            realForm(f, kind, path, mesh, fieldOpts, libNames);
            if (reconstruct && kind == FieldKind::vol)
                for (std::size_t p = 0; p < f.patches.size() && p < mesh.patches.size(); ++p)
                    zeroConstantUniformValue(f.patches[p], mesh.patches[p].size);
        };

        if (decompose) {
            const fs::path dictPath = dictFile.empty() ? root / "system/decomposeParDict" : fs::path(dictFile);
            const io::Dictionary dict = io::readDictionary(dictPath.string());
            const int nProcs = dict.get<int>("numberOfSubdomains");
            if (dict.found("weightField")) io::refuse(kTool, "weightField in decomposeParDict");
            // The time: -latestTime / -time if they select one, else the
            // controlDict start time (startFrom firstTime/latestTime: the
            // first/latest time directory).
            std::string t = io::timeName(control.startTime, control);
            if (control.startFrom == "firstTime" || control.startFrom == "latestTime")
                t = io::startTimeDir(caseDir, control).name;
            {
                const auto times = io::listTimes(caseDir);
                if (latest && !times.empty()) t = times.back().name;
                if (!time.empty()) {
                    const auto sel = selectTimeRanges(times, time);
                    if (!sel.empty()) t = sel.front().name;
                }
            }
            const bool esiPlain = !io::foundationDialect() && io::esiVersion() >= 2412;
            if (!esiPlain && fs::is_directory(root / t / "lagrangian", ec)) io::refuse(kTool, "clouds (lagrangian)");
            for (int p = 0; p < nProcs; ++p) {
                const fs::path pd = root / ("processor" + std::to_string(p));
                if (fs::exists(pd, ec)) {
                    std::cout << "Removing existing processor directories\n";
                    fs::remove_all(pd, ec);
                }
            }
            if (esiPlain) {
                // v2412 removes the processor directory its file handler
                // finds (processors<N> when collated) and any other
                // processor<N> left.
                for (const auto& e : fs::directory_iterator(root, ec)) {
                    const std::string n = e.path().filename().string();
                    if (n.rfind("processor", 0) == 0 && e.is_directory()) {
                        std::cout << "Removing existing processor directory:\"" << n << "\"\n";
                        fs::remove_all(e.path(), ec);
                    }
                }
            }
            hooks.meshesWritten = [&, esiPlain](const PolyMesh& mesh, const io::MeshExtras& baseExtras,
                                                const std::vector<label>& cellProc,
                                                const std::vector<ProcMesh>& procs) {
                const auto texts = procAddressing(mesh, baseExtras, cellProc, procs);
                for (std::size_t p = 0; p < procs.size(); ++p) {
                    const fs::path pm = root / ("processor" + std::to_string(p)) / "constant/polyMesh";
                    writeProcAddressing(pm / "procAddressing", texts[p], wo);
                    for (const auto& [file, cls, key] : std::vector<std::tuple<const char*, const char*, const char*>>{
                             {"cellZones", "regIOobject", "cellLabels"},
                             {"faceZones", "regIOobject", "faceLabels"},
                             {"pointZones", "regIOobject", "pointLabels"}})
                        if (!fs::exists(pm / file, ec) && !fs::exists(pm / (std::string(file) + ".gz"), ec))
                            io::writeZones({}, (pm / file).string(), cls, key, wo, "constant/polyMesh");
                    if (esiPlain) continue;  // (decomposePar's processorCyclic patches, as v2412)
                    // processorCyclic tags.
                    std::vector<std::uint32_t> tags;
                    for (std::size_t q = 0; q < procs[p].mesh.patches.size(); ++q) {
                        if (procs[p].mesh.patches[q].type != "processorCyclic") continue;
                        const io::Dictionary& d = procs[p].extras.patches[q].dict;
                        // v1912 ends up hashing the owner half of the
                        // cyclic pair (the lower patch index) on both sides.
                        std::string refer = d.get<std::string>("referPatch");
                        for (std::size_t r = 0; r < mesh.patches.size(); ++r) {
                            if (mesh.patches[r].name != refer) continue;
                            std::string nb;
                            if (!baseExtras.patches[r].dict.readIfPresent("neighbourPatch", nb))
                                io::refuse(kTool, "cyclic patch " + refer + " without neighbourPatch");
                            for (std::size_t r2 = 0; r2 < r; ++r2)
                                if (mesh.patches[r2].name == nb) refer = nb;
                            break;
                        }
                        tags.push_back(foamStringHash(refer) % 32768u);
                    }
                    if (!tags.empty()) addProcessorCyclicTags(pm / "boundary", tags);
                }
            };
            hooks.minPrecision = 10;
            if (fieldOpts.precision > 0) fieldOpts.precision = std::max(fieldOpts.precision, 10);
            std::vector<std::string> args = {"-case", caseDir, "-noSets", "-time", t};
            if (!dictFile.empty()) args.insert(args.end(), {"-decomposeParDict", dictFile});
            if (cellDist) args.push_back("-cellDist");
            std::cout << "Decomposing case (like decomposePar)\n\n";
            if (!fs::is_directory(root / t, ec)) args = {"-case", caseDir, "-noSets", "-time", "-1e300:-1e299"};
            if (noFiniteArea) args.push_back("-no-finite-area");
            if (esiPlain) {
                // v2412 writes what its decomposePar writes (the patch
                // field forms, processorCyclic patches, precision), plus
                // procAddressing and empty zone files.
                setPlainDecomposeMeshesWritten(hooks.meshesWritten);
                io::fileHandler::Settings& fh = io::fileHandler::settings();
                const bool collated = fh.kind == io::fileHandler::Kind::collated;
                if (collated) fh.kind = io::fileHandler::Kind::uncollated;
                int rc = runDecomposeParWith(args, nullptr);
                setPlainDecomposeMeshesWritten({});
                if (collated) {
                    // Gathered into processors<N>/ in v2412's collated form.
                    fh.kind = io::fileHandler::Kind::collated;
                    if (rc == 0) collateProcessors2412(root, nProcs);
                }
                return rc;
            }
            return runDecomposeParWith(args, &hooks);
        }
        // Reconstruct (collated processors<N>/ read through uncollated copies).
        const bool uncollated =
            !haveProcs && io::fileHandler::hasCollated(root.string()) && uncollateProcessors(root, kTool) > 0;
        if (!haveProcs && !uncollated) throw std::runtime_error("No processor directories");
        if (!fs::exists(root / "processor0" / meshRel / "faceProcAddressing", ec))
            io::refuse(kTool, "reconstructing the mesh (processors without faceProcAddressing)");
        // (OpenFOAM merges the processor meshes when the undecomposed mesh is
        // missing or a processor's faceProcAddressing does not fit its faces.)
        if (!fs::exists(root / meshRel / "owner", ec))
            io::refuse(kTool, "reconstructing the mesh (no undecomposed mesh)");
        for (label p = 0; fs::is_directory(root / ("processor" + std::to_string(p)), ec); ++p) {
            const fs::path pm = root / ("processor" + std::to_string(p)) / meshRel;
            if (!fs::exists(pm / "owner", ec)) continue;
            if (!fs::exists(pm / "faceProcAddressing", ec) ||
                io::readSetLabels((pm / "faceProcAddressing").string()).size() !=
                    io::readSetLabels((pm / "owner").string()).size())
                io::refuse(kTool, "reconstructing the mesh (processor" + std::to_string(p) +
                                      "'s faceProcAddressing does not fit its mesh)");
        }
        std::cout << "Reconstructing case (like reconstructParMesh)\n\n";
        std::vector<std::string> args = {"-case", caseDir};
        if (!region.empty())
            args.insert(args.end(),
                        {io::foundationDialect() || io::esiVersion() >= 2412 ? "-region" : "-vela-region", region});
        if (latest) args.push_back("-latestTime");
        if (!time.empty()) args.insert(args.end(), {"-time", time});
        if (noZero) args.push_back("-noZero");
        if (withZero) args.push_back("-withZero");
        if (newTimes) args.push_back("-newTimes");
        // v2412 reconstructs clouds as reconstructPar does (its
        // parLagrangianDistributor writes the same files), but leaves out
        // clouds without particles.
        const bool esiPlain = !io::foundationDialect() && io::esiVersion() >= 2412;
        hooks.skipEmptyClouds = esiPlain;
        if (esiPlain) {
            hooks.cloudPositionClass = "Cloud<passivePositionParticle>";
            hooks.relocateClouds = true;
        }
        if (!esiPlain)
            for (const auto& t : io::listTimes((root / "processor0").string()))
                if (fs::is_directory(root / "processor0" / t.name / "lagrangian", ec))
                    io::refuse(kTool, "clouds (lagrangian)");
        return runReconstructParWith(args, &hooks);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela redistributePar):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

int runRedistributePar(const std::vector<std::string>& argv) {
    // -parallel (mpirun -np <n>): the master does the work, the other
    // processes wait for it.
    const bool par = std::find(argv.begin(), argv.end(), "-parallel") != argv.end();
    if (par) {
        int argc0 = 0;
        char** argv0 = nullptr;
        if (parallel::init(argc0, argv0, true) && parallel::nRanks() > 1) {
            int rc = 0;
            if (parallel::myRank() == 0) {
                rc = parallel::runAlone([&] { return redistributeParWork(argv); });
                io::notices().print(std::cerr, false);
            }
            parallel::barrier();
            return rc;
        }
    }
    const int rc = redistributeParWork(argv);
    io::notices().print(std::cerr, false);
    return rc;
}

int redistributeCounts(const fs::path& root, const std::string& dictFile, bool latest, const std::string& time,
                       bool cellDist, const std::string& region, bool overwrite, bool area) {
    std::error_code ec;
    // A region's mesh and fields: constant/<region>/polyMesh, <time>/<region>.
    const fs::path meshRel =
        region.empty() ? fs::path("constant/polyMesh") : fs::path("constant") / region / "polyMesh";
    const auto regionDir = [&](const std::string& t) { return region.empty() ? fs::path(t) : fs::path(t) / region; };
    // (v1912's decomposePar and reconstructPar take the region through
    // Vela's own option.)
    const char* regionOpt = io::foundationDialect() || io::esiVersion() >= 2412 ? "-region" : "-vela-region";
    std::vector<std::string> regionArgs;
    if (!region.empty()) regionArgs = {regionOpt, region};
    if (cellDist && !region.empty()) io::refuse(kTool, "-cellDist with -region");
    int nOld = 0;
    while (fs::is_directory(root / ("processor" + std::to_string(nOld)), ec)) ++nOld;
    const io::ControlDict control = io::readControlDict(root.string());
    const io::WriteOptions wo = control.writeOptions();
    const fs::path dictPath = [&] {
        if (dictFile.empty()) return fs::absolute(root / "system/decomposeParDict");
        if (fs::exists(dictFile, ec)) return fs::absolute(fs::path(dictFile));
        return fs::absolute(root / dictFile);
    }();
    const io::Dictionary newDict = io::readDictionary(dictPath.string());
    const int nNew = newDict.get<int>("numberOfSubdomains");
    // v2412 splits the decomposed mesh in parallel (PT-Scotch on the old
    // processors' graph); Vela splits the whole mesh with serial scotch.
    if (!io::foundationDialect() && io::esiVersion() >= 2412 &&
        newDict.getOrDefault<std::string>("method", "") == "scotch")
        io::notices().approximated(dictPath.string(), "method",
                                   "scotch when redistributing a decomposed case: the new split is the one serial "
                                   "scotch gives on the whole mesh, not OpenFOAM v2412's parallel PT-Scotch split "
                                   "(the flow is the same; a pressure reference cell may move)");
    // The time: as the solvers pick it (startFrom), -latestTime or -time,
    // among processor0's times.
    const std::string p0 = (root / "processor0").string();
    const auto times = io::listTimes(p0);
    std::string t = io::timeName(control.startTime, control);
    double tv = control.startTime;
    if (control.startFrom == "firstTime" || control.startFrom == "latestTime" || latest) {
        const io::ControlDict c0 = control;
        const auto st = io::startTimeDir(p0, c0);
        t = st.name;
        tv = st.value;
    }
    if (latest && !times.empty()) t = times.back().name, tv = times.back().value;
    if (!time.empty()) {
        const auto sel = selectTimeRanges(times, time);
        if (!sel.empty()) t = sel.front().name, tv = sel.front().value;
    }
    for (int p = 0; p < nOld; ++p) {
        const std::string inst = io::meshInstanceDir((root / ("processor" + std::to_string(p))).string(), region, t);
        const fs::path instRel =
            fs::path(inst).lexically_relative(root / ("processor" + std::to_string(p))).lexically_normal();
        if (instRel.empty() || *instRel.begin() != "constant")
            io::refuse(kTool, "redistributing processor meshes from a time directory (" + inst + ")");
        if (fs::is_directory(root / ("processor" + std::to_string(p)) / t / "lagrangian", ec))
            io::refuse(kTool, "clouds (lagrangian)");
    }
    std::cout << "Redistributing mesh " << (region.empty() ? std::string("region0") : region) << " from " << nOld
              << " to " << nNew << " processors at time " << t << "\n\n";

    // Scratch case: the undecomposed mesh and settings, the processors.
    const fs::path tmp = root / ".velaRedistribute";
    fs::remove_all(tmp, ec);
    fs::create_directories(tmp);
    struct Cleanup {
        fs::path dir;
        ~Cleanup() {
            std::error_code e;
            fs::remove_all(dir, e);
        }
    } cleanup{tmp};
    // constant: the undecomposed mesh and the other files linked (what the
    // decomposition writes there stays in the scratch case).
    fs::create_directories(tmp / "constant");
    for (const auto& e : fs::directory_iterator(root / "constant"))
        if (e.is_directory())
            fs::create_directory_symlink(fs::absolute(e.path()), tmp / "constant" / e.path().filename());
        else
            fs::create_symlink(fs::absolute(e.path()), tmp / "constant" / e.path().filename());
    fs::copy(root / "system", tmp / "system", fs::copy_options::recursive);
    const std::string controlText = io::readFileContents((root / "system/controlDict").string());
    // Joined at full precision.
    io::writeFileContents((tmp / "system/controlDict").string(),
                          controlText + "\nwritePrecision 17;\nwriteFormat ascii;\nwriteCompression off;\n", false);
    for (int p = 0; p < nOld; ++p)
        fs::create_directory_symlink(fs::absolute(root / ("processor" + std::to_string(p))),
                                     tmp / ("processor" + std::to_string(p)));
    std::streambuf* out = std::cout.rdbuf();
    std::ostringstream quiet;
    std::cout.rdbuf(quiet.rdbuf());
    std::vector<std::string> rargs = {"-case", tmp.string(), "-time", t};
    rargs.insert(rargs.end(), regionArgs.begin(), regionArgs.end());
    setAreaFaceAddressingFromVolume(area);
    int rc = runReconstructParWith(rargs, nullptr);
    setAreaFaceAddressingFromVolume(false);
    for (int p = 0; p < nOld; ++p) fs::remove(tmp / ("processor" + std::to_string(p)), ec);
    io::writeFileContents((tmp / "system/controlDict").string(), controlText, false);
    if (rc == 0) {
        if (region.empty()) {
            // (The area mesh follows once the cells are in their final
            // order, below.)
            std::vector<std::string> dargs = {"-case", tmp.string(),        "-decompose",      "-time",
                                              t,       "-decomposeParDict", dictPath.string(), "-cellDist"};
            if (!io::foundationDialect() && io::esiVersion() >= 2412) dargs.push_back("-no-finite-area");
            rc = redistributeParWork(dargs);
        } else {
            // A region: decomposed as decomposePar -region does (the other
            // regions stay out of the scratch case).
            std::vector<std::string> dargs = {"-case",           tmp.string(), "-time", t, "-decomposeParDict",
                                              dictPath.string(), regionOpt,    region};
            rc = runDecomposeParWith(dargs, nullptr);
        }
    }
    std::cout.rdbuf(out);
    if (rc != 0) {
        std::cerr << quiet.str();
        return rc;
    }

    // fvMeshDistribute's cell order: each new processor's cells as they
    // arrive, from the old processors in turn, each in its old order
    // (decomposePar orders them by undecomposed cell). The cells renumbered
    // so (renumberMesh, manual), which also places the pressure reference
    // cell as v1912 does.
    {
        std::vector<int> oldProc(static_cast<std::size_t>(0));
        std::vector<label> oldLocal;
        for (int p = 0; p < nOld; ++p) {
            const std::vector<label> ca =
                io::readSetLabels((root / ("processor" + std::to_string(p)) / meshRel / "cellProcAddressing").string());
            for (std::size_t i = 0; i < ca.size(); ++i) {
                const auto g = static_cast<std::size_t>(ca[i]);
                if (g >= oldProc.size()) oldProc.resize(g + 1, -1), oldLocal.resize(g + 1, -1);
                oldProc[g] = p;
                oldLocal[g] = static_cast<label>(i);
            }
        }
        const fs::path manualDict = fs::absolute(tmp / "renumberMeshDict-redistribute");
        io::writeFileContents(manualDict.string(),
                              "FoamFile { version 2.0; format ascii; class dictionary; object renumberMeshDict; }\n"
                              "method manual;\nmanualCoeffs { dataFile \"velaCellOrder\"; }\nwriteMaps false;\n",
                              false);
        for (int n = 0; n < nNew; ++n) {
            const fs::path pc = tmp / ("processor" + std::to_string(n));
            const std::vector<label> ca = io::readSetLabels((pc / meshRel / "cellProcAddressing").string());
            std::vector<label> order(ca.size());
            for (std::size_t i = 0; i < ca.size(); ++i) order[i] = static_cast<label>(i);
            auto key = [&](label i) {
                const auto g = static_cast<std::size_t>(ca[static_cast<std::size_t>(i)]);
                return std::make_pair(oldProc[g], oldLocal[g]);
            };
            std::stable_sort(order.begin(), order.end(), [&](label a, label b) { return key(a) < key(b); });
            bool identity = true;
            for (std::size_t i = 0; i < order.size() && identity; ++i) identity = order[i] == static_cast<label>(i);
            if (identity) continue;
            std::string body = std::to_string(order.size()) + "\n(\n";
            for (const label c : order) body += std::to_string(c) + "\n";
            body += ")\n";
            io::writeFileContents((pc / "constant/velaCellOrder").string(),
                                  io::fileHeader("labelList", "constant", "velaCellOrder", io::WriteOptions{}) + "\n" +
                                      body + io::fileFooter(),
                                  false);
            fs::create_directory_symlink(fs::absolute(root / "system"), pc / "system");
            std::cout.rdbuf(quiet.rdbuf());
            std::vector<std::string> nargs = {"-case", pc.string(),         "-overwrite",
                                              "-dict", manualDict.string(), "-processorCase"};
            if (!region.empty()) nargs.insert(nargs.end(), {"-region", region});
            const int r = runRenumberMesh(nargs);
            std::cout.rdbuf(out);
            fs::remove(pc / "system", ec);
            if (r != 0) {
                std::cerr << quiet.str();
                return r;
            }
        }
    }

    if (area) {
        // v2412+ faMeshDistributor moves the area faces with their mesh
        // faces; Vela decomposes the undecomposed area mesh and the
        // reconstructed area fields onto the new processor meshes as
        // decomposePar does (the same faces; their order within a
        // processor and the area addressing files may differ).
        io::notices().approximated(dictPath.string(), "numberOfSubdomains",
                                   "the finite-area mesh when redistributing a decomposed case: decomposed onto the "
                                   "new processors as decomposePar does (same area faces per processor), not moved "
                                   "as OpenFOAM's faMeshDistributor does");
        io::WriteOptions fo = wo;
        fo.precision = std::max(wo.precision, 10);
        redistributeAreaMesh2412(tmp.string(), nNew, t, fo, fo.precision, kTool);
    }

    io::MeshExtras baseExtras;
    const PolyMesh base = io::readPolyMesh((tmp / meshRel).string(), &baseExtras, false);
    if (overwrite) {
        // -overwrite: the mesh replaces the processors' meshes (in
        // constant) and the fields of time t are rewritten; processors past
        // the new count get an empty mesh and empty fields, as v2412.
        const std::string meshLoc = meshRel.generic_string();
        for (int n = 0; n < std::max(nOld, nNew); ++n) {
            const std::string pn = "processor" + std::to_string(n);
            const fs::path to = root / pn / meshRel;
            // (The old mesh's patches, to read the fields emptied below.)
            io::MeshExtras oldExtras;
            PolyMesh oldMesh;
            std::vector<label> oldSizes;
            if (n >= nNew) {
                oldMesh = io::readPolyMesh(to.string(), &oldExtras, false);
                for (const Patch& q : oldMesh.patches) oldSizes.push_back(q.size);
            }
            fs::remove_all(to, ec);
            if (area) {
                fs::remove_all(root / pn / "constant/finite-area", ec);
                fs::remove_all(root / pn / t / "finite-area", ec);
                if (n < nNew) {
                    copyRelocated(tmp / pn / "constant/finite-area/faMesh", root / pn / "constant/finite-area/faMesh",
                                  "constant/finite-area/faMesh");
                    if (fs::is_directory(tmp / pn / t / "finite-area", ec))
                        copyRelocated(tmp / pn / t / "finite-area", root / pn / t / "finite-area",
                                      (fs::path(t) / "finite-area").generic_string());
                }
            }
            if (n < nNew) {
                copyRelocated(tmp / pn / meshRel, to, meshLoc);
            } else {
                writeEmptyMesh(base, baseExtras, to, wo, meshLoc);
                for (const auto& [file, cls, key] : std::vector<std::tuple<const char*, const char*, const char*>>{
                         {"cellZones", "regIOobject", "cellLabels"},
                         {"faceZones", "regIOobject", "faceLabels"},
                         {"pointZones", "regIOobject", "pointLabels"}})
                    io::writeZones({}, (to / file).string(), cls, key, wo, meshLoc);
            }
            const fs::path fieldDir = root / pn / regionDir(t);
            std::vector<fs::path> old;
            for (const auto& e : fs::directory_iterator(fieldDir, ec))
                if (e.is_regular_file()) old.push_back(e.path());
            if (n < nNew) {
                for (const fs::path& f : old) fs::remove(f, ec);
                fs::create_directories(fieldDir, ec);
                for (const auto& e : fs::directory_iterator(tmp / pn / regionDir(t), ec)) {
                    if (e.is_directory()) continue;
                    const fs::path dst = fieldDir / e.path().filename();
                    fs::copy_file(e.path(), dst, fs::copy_options::overwrite_existing);
                    relocate(dst, regionDir(t).generic_string());
                }
            } else {
                // Each field with no cells and no faces.
                for (const fs::path& f : old) {
                    io::FieldData fd;
                    try {
                        fd = io::readField(f.string(), &oldExtras.patches, &oldSizes, oldMesh.nCells);
                    } catch (const std::exception&) {
                        continue;  // (not a field)
                    }
                    if (fd.className.rfind("vol", 0) != 0) continue;
                    fd.internal.clear();
                    fd.internalUniform = false;
                    std::vector<io::PatchFieldData> kept;
                    for (const Patch& bp : base.patches)
                        for (io::PatchFieldData& pd : fd.patches)
                            if (pd.name == bp.name) {
                                if (pd.hasValue) {
                                    pd.value.clear();
                                    pd.valueUniform = false;
                                }
                                kept.push_back(pd);
                            }
                    fd.patches = std::move(kept);
                    io::writeField(f.string(), fd, regionDir(t).generic_string(), wo);
                }
            }
        }
        std::cout << "Written redistributed mesh to \"" << meshRel.begin()->string() << "\"\n\nEnd\n\n";
        return 0;
    }
    const std::string tn = io::timeName(tv + control.deltaT, control);
    for (int n = 0; n < nNew; ++n) {
        const std::string pn = "processor" + std::to_string(n);
        const fs::path from = tmp / pn;
        copyRelocated(from / meshRel, root / pn / regionDir(tn) / "polyMesh",
                      (regionDir(tn) / "polyMesh").generic_string());
        for (const auto& e : fs::directory_iterator(from / regionDir(t), ec)) {
            if (e.is_directory()) continue;
            const fs::path dst = root / pn / regionDir(tn) / e.path().filename();
            fs::copy_file(e.path(), dst, fs::copy_options::overwrite_existing);
            relocate(dst, regionDir(tn).generic_string());
        }
        if (n >= nOld) writeEmptyMesh(base, baseExtras, root / pn / meshRel, wo, meshRel.generic_string());
    }
    if (cellDist) {
        // The wanted processor of each cell, on the old processors.
        const io::FieldData whole = io::readField((tmp / t / "cellDist").string(), nullptr, nullptr, base.nCells);
        const std::vector<double> dist = whole.internalValues(static_cast<std::size_t>(base.nCells));
        std::cout << "Writing wanted cell distribution to volScalarField cellDist for postprocessing purposes.\n\n";
        for (int n = 0; n < std::max(nOld, nNew); ++n) {
            const fs::path pd = root / ("processor" + std::to_string(n));
            io::MeshExtras ex;
            const PolyMesh pm = io::readPolyMesh((pd / "constant/polyMesh").string(), &ex, false);
            std::vector<label> cellAddr;
            if (pm.nCells > 0) cellAddr = io::readSetLabels((pd / "constant/polyMesh/cellProcAddressing").string());
            std::vector<label> faceAddr;
            if (pm.nFaces() > 0) faceAddr = io::readSetLabels((pd / "constant/polyMesh/faceProcAddressing").string());
            io::FieldData f;
            f.className = "volScalarField";
            f.name = "cellDist";
            f.nComponents = 1;
            f.internalUniform = false;
            for (label c = 0; c < pm.nCells; ++c) f.internal.push_back(dist[static_cast<std::size_t>(cellAddr[c])]);
            for (const Patch& p : pm.patches) {
                io::PatchFieldData pd2;
                pd2.name = p.name;
                pd2.type = p.type == "processor"               ? "processor"
                           : io::isConstraintPatchType(p.type) ? p.type
                                                               : "zeroGradient";
                pd2.dict.setText("type", pd2.type);
                if (p.type == "processor") {
                    // The neighbouring processor's cell values.
                    pd2.hasValue = true;
                    pd2.valueUniform = false;
                    for (label i = 0; i < p.size; ++i) {
                        const label g = std::abs(faceAddr[p.start + i]) - 1;
                        const label own = cellAddr[pm.owner[p.start + i]];
                        const label other = base.owner[g] == own ? base.neighbour[g] : base.owner[g];
                        pd2.value.push_back(dist[static_cast<std::size_t>(other)]);
                    }
                }
                f.patches.push_back(std::move(pd2));
            }
            fs::create_directories(pd / t, ec);
            io::writeField((pd / t / "cellDist").string(), f, t, wo);
        }
    }
    std::cout << "Written redistributed mesh to \"" << tn << "\"\n\nEnd\n\n";
    return 0;
}

}  // namespace vela::utilities
