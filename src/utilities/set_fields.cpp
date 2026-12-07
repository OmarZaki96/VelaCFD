// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setFields`: OpenFOAM's setFields. Sets the values of fields in the
// start time directory from system/setFieldsDict: defaultFieldValues over
// the whole field, then each region's fieldValues over the cells (or the
// boundary faces) its topoSet source selects.
//
// Boundary values (matched against OpenFOAM v1912's setFields):
//  - every fieldValues entry reads the field file again, sets the values
//    and writes it, so later entries see what earlier ones wrote;
//  - reading a field evaluates "mixed" patches from the cells next to them
//    (value = f refValue + (1-f)(cell + refGradient/deltaCoeffs)), and
//    gives inletOutlet/outletInlet patches without a value their
//    inlet/outlet value;
//  - after setting cells, a patch takes the values of the cells next to it
//    unless it fixes or mixes its value (fixedValue, inletOutlet, mixed,
//    totalPressure and the other fixed-value and mixed types of OpenFOAM's
//    finiteVolume library); types OpenFOAM does not load in setFields
//    (wall functions, contact angles, ...) do take them;
//  - face sources set the value of the selected boundary faces on every
//    patch type and leave the cells alone;
//  - patch types that do not write a value (zeroGradient, fixedGradient,
//    slip, cyclic, ...) are written without one.
#include "vela/utilities/set_fields.hpp"

#include <algorithm>
#include <iostream>
#include <set>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/topo_sources.hpp"

namespace vela::utilities {

namespace {

// Patch types whose value setting cells does not change.
const std::set<std::string>& keepValueTypes() {
    static const std::set<std::string> s = {"fixedValue",
                                            "uniformFixedValue",
                                            "totalPressure",
                                            "uniformTotalPressure",
                                            "fixedMean",
                                            "fixedMeanOutletInlet",
                                            "flowRateInletVelocity",
                                            "flowRateOutletVelocity",
                                            "surfaceNormalFixedValue",
                                            "movingWallVelocity",
                                            "rotatingWallVelocity",
                                            "translatingWallVelocity",
                                            "noSlip",
                                            "pressureInletVelocity",
                                            "pressureInletUniformVelocity",
                                            "pressureDirectedInletVelocity",
                                            "pressureDirectedInletOutletVelocity",
                                            "timeVaryingMappedFixedValue",
                                            "fixedProfile",
                                            "turbulentInlet",
                                            "uniformInletOutlet",
                                            "inletOutlet",
                                            "outletInlet",
                                            "mixed",
                                            "directionMixed",
                                            "freestream",
                                            "freestreamPressure",
                                            "freestreamVelocity",
                                            "variableHeightFlowRate",
                                            "variableHeightFlowRateInletVelocity",
                                            "prghPressure",
                                            "prghTotalPressure",
                                            "prghTotalHydrostaticPressure",
                                            "prghUniformDensityHydrostaticPressure",
                                            "totalTemperature",
                                            "inletOutletTotalTemperature",
                                            "turbulentIntensityKineticEnergyInlet",
                                            "interstitialInletVelocity",
                                            "outletPhaseMeanVelocity",
                                            "outletMappedUniformInlet",
                                            "waveTransmissive",
                                            "advective",
                                            "codedFixedValue",
                                            "codedMixed",
                                            "swirlFlowRateInletVelocity",
                                            "cylindricalInletVelocity",
                                            "mapped",
                                            "mappedField",
                                            "mappedFixedInternalValue",
                                            "mappedFixedPushedInternalValue",
                                            "fanPressure",
                                            "plenumPressure",
                                            "fixedPressureCompressibleDensity",
                                            "uniformDensityHydrostaticPressure",
                                            "syringePressure",
                                            "fixedJump",
                                            "fixedJumpAMI",
                                            "fan",
                                            "uniformJump",
                                            "uniformJumpAMI"};
    return s;
}

// Patch types OpenFOAM writes without a value entry.
const std::set<std::string>& noValueTypes() {
    static const std::set<std::string> s = {"zeroGradient",
                                            "fixedGradient",
                                            "slip",
                                            "partialSlip",
                                            "noSlip",
                                            "fixedNormalSlip",
                                            "empty",
                                            "symmetry",
                                            "symmetryPlane",
                                            "wedge",
                                            "cyclic",
                                            "cyclicAMI",
                                            "cyclicACMI",
                                            "cyclicSlip",
                                            "cyclicPeriodicAMI",
                                            "fixedInternalValue",
                                            "processor",
                                            "processorCyclic"};
    return s;
}

const char* classForValueType(const std::string& t, int& nComp) {
    if (t == "volScalarFieldValue") return nComp = 1, "volScalarField";
    if (t == "volVectorFieldValue") return nComp = 3, "volVectorField";
    if (t == "volSphericalTensorFieldValue") return nComp = 1, "volSphericalTensorField";
    if (t == "volSymmTensorFieldValue") return nComp = 6, "volSymmTensorField";
    if (t == "volTensorFieldValue") return nComp = 9, "volTensorField";
    return nullptr;
}

struct FieldValue {
    std::string valueType;  // volScalarFieldValue, ...
    std::string className;  // volScalarField, ...
    std::string name;
    std::vector<double> value;
};

std::vector<FieldValue> readFieldValues(const io::Dictionary& parent, const std::string& key) {
    const io::TokenList& toks = parent.lookupStream(key);
    io::TokenStream ts(toks, parent.path() + "/" + key);
    std::vector<FieldValue> out;
    if (ts.peek().isLabel()) ts.next();
    ts.expectPunct('(');
    while (!ts.peek().isPunct(')')) {
        FieldValue fv;
        io::readValue(ts, fv.valueType);
        int nComp = 0;
        const char* cls = classForValueType(fv.valueType, nComp);
        if (!cls) {
            io::refuse("setFields", key + ": " + fv.valueType +
                                        " (volScalarFieldValue, volVectorFieldValue, volSphericalTensorFieldValue, "
                                        "volSymmTensorFieldValue and volTensorFieldValue are supported)");
        }
        fv.className = cls;
        io::readValue(ts, fv.name);
        if (nComp == 1) {
            double v;
            io::readValue(ts, v);
            fv.value = {v};
        } else {
            ts.expectPunct('(');
            for (int c = 0; c < nComp; ++c) {
                double v;
                io::readValue(ts, v);
                fv.value.push_back(v);
            }
            ts.expectPunct(')');
        }
        out.push_back(std::move(fv));
    }
    ts.next();
    ts.expectEnd();
    return out;
}

class SetFields {
public:
    SetFields(io::Case& c, const MeshGeometry& geo, std::string timeName)
        : case_(c), mesh_(c.readMesh()), geo_(geo), time_(std::move(timeName)) {}

    // Apply one fieldValues entry: cells (all if `cells` is null) or faces.
    void apply(const FieldValue& fv, const std::vector<char>* cells, const std::vector<char>* faces) {
        // Like OpenFOAM, a field missing from the time directory is looked
        // for in constant/ (e.g. shallowWaterFoam's h0) and written back there.
        std::string where = time_;
        if (!case_.hasField(fv.name, where) && case_.hasField(fv.name, "constant")) where = "constant";
        const std::string path = case_.dataDir() + "/" + where + "/" + fv.name;
        io::FieldData f;
        bool found = case_.hasField(fv.name, where);
        if (found) {
            f = case_.readField(fv.name, where);
            found = f.className == fv.className;
        }
        if (!found) {
            std::cerr << "--> VelaCFD Warning: Field " << fv.name << " not found (as a " << fv.className << ")\n";
            return;
        }
        const int nc = f.nComponents;
        const std::size_t nC = static_cast<std::size_t>(mesh_.nCells);
        f.internal = f.internalValues(nC);
        f.internalUniform = false;
        for (std::size_t p = 0; p < f.patches.size(); ++p) onRead(f, p);

        if (!faces) {
            std::cout << "    Setting internal values of " << fv.className << " " << fv.name << "\n";
            for (std::size_t c = 0; c < nC; ++c)
                if (!cells || (*cells)[c])
                    for (int k = 0; k < nc; ++k) f.internal[c * nc + k] = fv.value[k];
            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                auto& pd = f.patches[p];
                if (!pd.hasValue || keepValueTypes().count(pd.type)) continue;
                const Patch& patch = mesh_.patches[p];
                for (label i = 0; i < patch.size; ++i) {
                    const label o = mesh_.owner[patch.start + i];
                    for (int k = 0; k < nc; ++k) pd.value[i * nc + k] = f.internal[o * nc + k];
                }
            }
        } else {
            std::cout << "    Setting patchField values of " << fv.className << " " << fv.name << "\n";
            for (label face = 0; face < mesh_.nInternalFaces(); ++face) {
                if ((*faces)[face]) {
                    std::cerr << "--> VelaCFD Warning: Ignoring internal face " << face
                              << ". Suppressing further warnings.\n";
                    break;
                }
            }
            for (std::size_t p = 0; p < mesh_.patches.size(); ++p) {
                const Patch& patch = mesh_.patches[p];
                auto& pd = f.patches[p];
                label n = 0;
                for (label i = 0; i < patch.size; ++i) {
                    if (!(*faces)[patch.start + i]) continue;
                    ++n;
                    if (!pd.hasValue) continue;
                    for (int k = 0; k < nc; ++k) pd.value[i * nc + k] = fv.value[k];
                }
                if (n > 0) std::cout << "    On patch " << patch.name << " set " << n << " values\n";
            }
        }
        for (auto& pd : f.patches) pd.valueUniform = false;
        io::writeField(path, f, where, case_.control().writeOptions());
    }

private:
    // What constructing the patch field does to its value.
    void onRead(io::FieldData& f, std::size_t p) {
        auto& pd = f.patches[p];
        const Patch& patch = mesh_.patches[p];
        const int nc = f.nComponents;
        const std::size_t n = static_cast<std::size_t>(patch.size);
        if (noValueTypes().count(pd.type) || patch.type == "empty") {
            pd.hasValue = false;
            pd.value.clear();
            return;
        }
        if (pd.type == "mixed") {
            const auto ref = io::readPatchEntry(pd.dict, "refValue", nc, n);
            const auto grad = io::readPatchEntry(pd.dict, "refGradient", nc, n);
            const auto frac = io::readPatchEntry(pd.dict, "valueFraction", 1, n);
            pd.value.assign(n * nc, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                const label face = patch.start + static_cast<label>(i);
                const label o = mesh_.owner[face];
                const double delta = deltaCoeff(face);
                for (int k = 0; k < nc; ++k) {
                    const double pi = f.internal[o * nc + k];
                    pd.value[i * nc + k] =
                        frac[i] * ref[i * nc + k] + (1.0 - frac[i]) * (pi + grad[i * nc + k] / delta);
                }
            }
            pd.hasValue = true;
            return;
        }
        if (!pd.hasValue && pd.type == "fixedFluxPressure") {
            // Constructed from the cells next to it plus gradient/deltaCoeffs
            // (gradient 0 when not given, and then written).
            if (!pd.dict.found("gradient")) pd.dict.set("gradient", io::tokenize("uniform 0"));
            const auto grad = io::readPatchEntry(pd.dict, "gradient", nc, n);
            pd.value.assign(n * nc, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                const label face = patch.start + static_cast<label>(i);
                const label o = mesh_.owner[face];
                const double delta = deltaCoeff(face);
                for (int k = 0; k < nc; ++k) pd.value[i * nc + k] = f.internal[o * nc + k] + grad[i * nc + k] / delta;
            }
            pd.hasValue = true;
            return;
        }
        if (!pd.hasValue) {
            const char* key = pd.type == "inletOutlet"   ? "inletValue"
                              : pd.type == "outletInlet" ? "outletValue"
                                                         : nullptr;
            if (key && pd.dict.found(key)) {
                pd.value = io::readPatchEntry(pd.dict, key, nc, n);
                pd.hasValue = true;
            }
            return;
        }
        pd.value = f.patchValues(p, n);
    }

    // 1 / (n . (Cf - C)) of a boundary face, as fvPatch::deltaCoeffs.
    double deltaCoeff(label face) const {
        const Vec3& sf = geo_.faceAreas[face];
        return 1.0 / (dot(sf, geo_.faceCentres[face] - geo_.cellCentres[mesh_.owner[face]]) / mag(sf));
    }

    io::Case& case_;
    const PolyMesh& mesh_;
    const MeshGeometry& geo_;
    std::string time_;
};

void printUsage() {
    std::cout << "Usage: vela setFields [-case <dir>] [-dict <file>]\n"
                 "Set field values from system/setFieldsDict (defaultFieldValues, then each region's\n"
                 "fieldValues), as OpenFOAM's setFields does. Supported region sources:\n   ";
    for (const auto& s : supportedTopoSources()) std::cout << " " << s;
    std::cout << "\n";
}

}  // namespace

int runSetFields(const std::vector<std::string>& args) {
    std::string caseDir = ".", dictPath;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if ((a == "-case" || a == "-dict") && i + 1 < args.size()) {
            (a == "-case" ? caseDir : dictPath) = args[++i];
        } else if (a == "-help" || a == "--help" || a == "-h") {
            printUsage();
            return 0;
        } else {
            std::cerr << "--> VelaCFD FATAL ERROR (vela setFields):\nunknown option " << a << "\n";
            printUsage();
            return 1;
        }
    }
    try {
        io::Case c(caseDir);
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        std::cout << "Create time\n\nCreate mesh for time = " << start.name << "\n\n";
        const PolyMesh& mesh = c.readMesh();
        const MeshGeometry geo = computeGeometry(mesh);
        if (dictPath.empty()) dictPath = c.dir() + "/system/setFieldsDict";
        std::cout << "Reading setFieldsDict\n\n";
        const io::Dictionary dict = io::readDictionary(dictPath, c.parseOptions());

        SetFields sf(c, geo, start.name);
        std::cout << "Setting field default values\n";
        if (dict.found("defaultFieldValues"))
            for (const auto& fv : readFieldValues(dict, "defaultFieldValues")) sf.apply(fv, nullptr, nullptr);
        std::cout << "\nSetting field region values\n";

        TopoContext ctx;
        ctx.mesh = &mesh;
        ctx.extras = &c.meshExtras();
        ctx.geometry = &geo;
        ctx.polyMeshDir = io::polyMeshDir(c.dataDir());
        ctx.timeDir = c.dataDir() + "/" + start.name;
        // regions ( <source> { ... } <source> { ... } ): a list, not a
        // dictionary (the same source may appear twice), kept as tokens.
        const io::TokenList& regions = dict.lookupStream("regions");
        std::vector<std::pair<std::string, io::Dictionary>> sources;
        {
            std::size_t i = 0;
            if (i < regions.size() && regions[i].isLabel()) ++i;
            if (i >= regions.size() || !regions[i].isPunct('('))
                throw std::runtime_error(dictPath + ": regions must be a list ( source { ... } ... )");
            for (++i; i < regions.size() && !regions[i].isPunct(')');) {
                if (!regions[i].isWord() || i + 1 >= regions.size() || !regions[i + 1].isPunct('{'))
                    throw std::runtime_error(dictPath + ": regions: expected <source> { ... }, found '" +
                                             regions[i].toString() + "'");
                const std::string type = regions[i].text;
                std::string body;
                int depth = 0;
                for (i += 1; i < regions.size(); ++i) {
                    if (regions[i].isPunct('{') && depth++ == 0) continue;
                    if (regions[i].isPunct('}') && --depth == 0) break;
                    body += regions[i].toString() + " ";
                }
                ++i;
                io::Dictionary d = io::parseDictionary(body, dictPath, c.parseOptions());
                d.setName(type);
                sources.emplace_back(type, std::move(d));
            }
        }
        for (const auto& [type, rd] : sources) {
            std::vector<char> selected;
            const SetKind kind = topoSourceKind(type);
            if (kind == SetKind::point) io::refuse("setFields", "point source " + type + " in setFieldsDict");
            std::string line = applyTopoSource(type, rd, ctx, selected);
            std::string::size_type pos = 0;
            while ((pos = line.find('\n', pos)) != std::string::npos) line.replace(pos, 1, "\n    "), pos += 5;
            std::cout << "    " << line << "\n";
            for (const auto& fv : readFieldValues(rd, "fieldValues")) {
                if (kind == SetKind::cell)
                    sf.apply(fv, &selected, nullptr);
                else
                    sf.apply(fv, nullptr, &selected);
            }
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setFields):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
