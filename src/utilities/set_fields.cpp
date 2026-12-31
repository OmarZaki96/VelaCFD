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
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <memory>
#include <regex>
#include <set>
#include <stdexcept>

#include "ami_log.hpp"
#include "field_files.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/utilities/create_non_conformal_couples.hpp"
#include "vela/utilities/create_zones.hpp"
#include "vela/utilities/topo_sources.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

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

const char* classForValueType(const std::string& t, int& nComp) {
    if (t == "volScalarFieldValue") return nComp = 1, "volScalarField";
    if (t == "volVectorFieldValue") return nComp = 3, "volVectorField";
    if (t == "volSphericalTensorFieldValue") return nComp = 1, "volSphericalTensorField";
    if (t == "volSymmTensorFieldValue") return nComp = 6, "volSymmTensorField";
    if (t == "volTensorFieldValue") return nComp = 9, "volTensorField";
    // v2412 finite-area fields (set only when the case has an area mesh).
    if (t == "areaScalarFieldValue") return nComp = 1, "areaScalarField";
    if (t == "areaVectorFieldValue") return nComp = 3, "areaVectorField";
    if (t == "areaSphericalTensorFieldValue") return nComp = 1, "areaSphericalTensorField";
    if (t == "areaSymmTensorFieldValue") return nComp = 6, "areaSymmTensorField";
    if (t == "areaTensorFieldValue") return nComp = 9, "areaTensorField";
    return nullptr;
}

struct FieldValue {
    std::string valueType;  // volScalarFieldValue, ...
    std::string className;  // volScalarField, ...
    std::string name;
    std::vector<double> value;
};

// OpenFOAM Foundation setFieldsDict (defaultValues / zones): `field value;`
// entries, the field class from the number of components.
std::vector<FieldValue> readFoundationValues(const io::Dictionary& d) {
    std::vector<FieldValue> out;
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        FieldValue fv;
        fv.name = e->keyword();
        for (const io::Token& t : e->stream()) {
            if (t.isPunct('(') || t.isPunct(')')) continue;
            if (!t.isNumber()) throw std::runtime_error(d.path() + "/" + fv.name + ": expected a value");
            fv.value.push_back(t.number());
        }
        const std::size_t n = fv.value.size();
        fv.valueType = n == 1   ? "volScalarFieldValue"
                       : n == 3 ? "volVectorFieldValue"
                       : n == 6 ? "volSymmTensorFieldValue"
                       : n == 9 ? "volTensorFieldValue"
                                : "";
        int nComp = 0;
        const char* cls = classForValueType(fv.valueType, nComp);
        if (!cls) throw std::runtime_error(d.path() + "/" + fv.name + ": 1, 3, 6 or 9 components expected");
        fv.className = cls;
        out.push_back(std::move(fv));
    }
    return out;
}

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

// OpenFOAM's template argument name of a field of nc components.
const char* templateTypeName(const std::string& cls, int nc) {
    if (cls.find("SphericalTensor") != std::string::npos) return "Foam::SphericalTensor<double>";
    return nc == 1   ? "double"
           : nc == 3 ? "Foam::Vector<double>"
           : nc == 6 ? "Foam::SymmTensor<double>"
                     : "Foam::Tensor<double>";
}

class SetFields {
public:
    SetFields(io::Case& c, const MeshGeometry& geo, std::string timeName)
        : case_(c), mesh_(c.readMesh()), geo_(geo), time_(std::move(timeName)) {
        precision_ = c.control().writePrecision;
    }

    // v2412 with a finite-area mesh: area fields are set in a second pass.
    void setAreaMesh(const fa::FaMesh* m) { areaMesh_ = m; }

    // -parallel: the processor patches.
    void setProcessorPatches(std::vector<parallel::ProcessorPatch> pp) { procPatches_ = std::move(pp); }

    // v2412 setAreaFieldType: the internal values of an area field
    // (<time>/finite-area/<name>, else constant/finite-area/<name>) on the
    // given area faces (all if null); other fields are skipped.
    void applyArea(const FieldValue& fv, const std::vector<label>* areaFaces) {
        if (fv.className.rfind("area", 0) != 0) {
            std::cout << "Skip " << fv.className << " for finite-volume\n";
            return;
        }
        std::string where = time_;
        const auto file = [&](const std::string& w) {
            return case_.dataDir() + "/" + (case_.region().empty() ? w : w + "/" + case_.region()) + "/finite-area";
        };
        if (!fs::exists(file(where) + "/" + fv.name) && fs::exists(file("constant") + "/" + fv.name))
            where = "constant";
        const std::string dir = file(where);
        const std::string path = dir + "/" + fv.name;
        if (!fs::exists(path))
            io::refuse("setFields",
                       "area field " + fv.name + " not found (OpenFOAM v2412's warning is not matched yet)");
        io::FieldData f = fa::readAreaFieldData(path, *areaMesh_);
        if (f.className != fv.className)
            io::refuse("setFields", "area field " + fv.name + " is a " + f.className + ", not a " + fv.className);
        for (const auto& pd : f.patches)
            if (pd.type == "processor") io::refuse("setFields", "area fields of a decomposed case");
        std::cout << "    - set internal values of " << fv.className << ": " << fv.name << " = " << valueText(fv)
                  << "\n";
        const int nc = f.nComponents;
        const std::size_t nF = static_cast<std::size_t>(areaMesh_->nFaces());
        f.internal = f.internalValues(nF);
        f.internalUniform = false;
        const auto set = [&](std::size_t i) {
            for (int k = 0; k < nc; ++k) f.internal[i * nc + k] = fv.value[k];
        };
        if (!areaFaces || areaFaces->size() == nF) {
            for (std::size_t i = 0; i < nF; ++i) set(i);
        } else {
            for (label i : *areaFaces) set(static_cast<std::size_t>(i));
        }
        io::Dictionary keep;
        if (const io::Entry* e = f.extra.findEntry("oriented")) keep.set("oriented", e->stream());
        f.extra = keep;
        const std::string loc = (case_.region().empty() ? where : where + "/" + case_.region()) + "/finite-area";
        io::writeField(path, f, loc, case_.control().writeOptions());
    }

    // Apply one fieldValues entry: cells (all if `cells` is null) or faces.
    void apply(const FieldValue& fv, const std::vector<char>* cells, const std::vector<char>* faces) {
        if (fv.className.rfind("area", 0) == 0) {
            if (!esi2412_ || !areaMesh_)
                io::refuse("setFields", fv.className + "Value outside a v2412 case with a finite-area mesh");
            std::cout << "Skip " << fv.className << " for finite-volume\n";
            return;
        }
        // Like OpenFOAM, a field missing from the time directory is looked
        // for in constant/ (e.g. shallowWaterFoam's h0) and written back there.
        std::string where = time_;
        if (!case_.hasField(fv.name, where) && case_.hasField(fv.name, "constant")) where = "constant";
        const std::string rdir = case_.region().empty() ? where : where + "/" + case_.region();
        const std::string path = case_.dataDir() + "/" + rdir + "/" + fv.name;
        io::FieldData f;
        bool found = case_.hasField(fv.name, where);
        if (found) {
            f = case_.readField(fv.name, where);
            found = f.className == fv.className;
        }
        if (!found) {
            if (setVolFields_ && !case_.hasField(fv.name, where)) {
                std::cout
                    << "--> FOAM Warning : \n"
                    << (faces ? "    From function void setPatchFields(const Foam::fvMesh&, const "
                                "Foam::dictionary&, const Foam::labelList&)\n    in file setVolFields.C at line 327\n"
                              : "    From function void setVolFields(const Foam::fvMesh&, const Foam::dictionary&, "
                                "const Foam::labelList&, const Foam::PtrDictionary<Foam::List<Foam::wordRe> >&)\n"
                                "    in file setVolFields.C at line 269\n")
                    << "    Field " << fv.name << " not found\n";
            } else if (esi2412_) {
                io::refuse("setFields", "field " + fv.name + " not found as a " + fv.className +
                                            " (OpenFOAM v2412's warning is not matched yet)");
            } else {
                std::cerr << "--> VelaCFD Warning: Field " << fv.name << " not found (as a " << fv.className << ")\n";
            }
            return;
        }
        // OpenFOAM 13 with writeOptionalEntries: the defaults the patch
        // fields look up as the field is constructed.
        const auto printDefaults = [&] {
            if (!setVolFields_ || !optionalEntries_) return;
            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                const auto& pd = f.patches[p];
                if ((pd.type == "inletOutlet" || pd.type == "outletInlet") && !pd.dict.found("phi"))
                    std::cout << "Default: phi phi in \"" << where << "/" << fv.name << "/" << mesh_.patches[p].name
                              << "\"\n";
            }
        };
        const int nc = f.nComponents;
        const std::size_t nC = static_cast<std::size_t>(mesh_.nCells);
        f.internal = f.internalValues(nC);
        f.internalUniform = false;
        const std::vector<double> original = f.internal;  // the cell values as read
        for (std::size_t p = 0; p < f.patches.size(); ++p) onRead(f, p);

        if (!faces) {
            if (esi2412_)
                std::cout << "    - set internal values of " << fv.className << ": " << fv.name << " = "
                          << valueText(fv) << "\n";
            else if (setVolFields_)
                std::cout << "    Setting " << fv.className << "::Internal " << fv.name << "\n";
            else
                std::cout << "    Setting internal values of " << fv.className << " " << fv.name << "\n";
            printDefaults();
            for (std::size_t c = 0; c < nC; ++c)
                if (!cells || (*cells)[c])
                    for (int k = 0; k < nc; ++k) f.internal[c * nc + k] = fv.value[k];
            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                auto& pd = f.patches[p];
                // (extrapolatePatches: forced, whatever the condition.)
                if (!pd.hasValue || (keepValueTypes().count(pd.type) && !extrapolates(p, fv.name))) continue;
                const Patch& patch = mesh_.patches[p];
                for (label i = 0; i < patch.size; ++i) {
                    const label o = mesh_.owner[patch.start + i];
                    for (int k = 0; k < nc; ++k) pd.value[i * nc + k] = f.internal[o * nc + k];
                }
            }
        } else {
            if (esi2412_)
                std::cout << "    - set boundary values of " << fv.className << ": " << fv.name << " = "
                          << valueText(fv) << "\n";
            else if (setVolFields_)
                std::cout << "    Setting " << fv.className << "::Boundary " << fv.name << "\n";
            else
                std::cout << "    Setting patchField values of " << fv.className << " " << fv.name << "\n";
            printDefaults();
            for (label face = 0; face < mesh_.nInternalFaces(); ++face) {
                if (!(*faces)[face]) continue;
                if (esi2412_) {
                    std::cout << "--> FOAM Warning : \n"
                                 "    From bool setFaceFieldType(const fieldDescription&, const Foam::fvMesh&, "
                                 "const Foam::labelList&, Foam::Istream&) [with Type = "
                              << templateTypeName(fv.className, nc)
                              << "; Foam::labelList = Foam::List<int>]\n"
                                 "    in file setFields.C at line 386\n"
                                 "    Ignoring internal face "
                              << face << ". Suppressing further warnings.\n";
                } else if (setVolFields_) {
                    // OpenFOAM 13's warning, in its place in the log.
                    const std::string type = templateTypeName(fv.className, nc);
                    std::cout << "--> FOAM Warning : \n"
                                 "    From function void setPatchField(const Foam::word&, const Foam::IOobject&, "
                                 "const Foam::fvMesh&, const Foam::labelList&, Foam::Istream&) [with Type = "
                              << type
                              << "; Foam::labelList = Foam::List<int>]\n"
                                 "    in file setVolFields.C at line 150\n"
                                 "    Ignoring internal face "
                              << face << ". Suppressing further warnings.\n";
                } else if (io::foundationDialect()) {
                    // OpenFOAM 13's setFields with the deprecated entries
                    // (setCellField.H), in its place in the log.
                    std::cout << "--> FOAM Warning : \n"
                                 "    From function bool setFaceFieldType(const Foam::word&, const Foam::fvMesh&, "
                                 "const Foam::labelList&, Foam::Istream&) [with Type = "
                              << templateTypeName(fv.className, nc)
                              << "; Foam::labelList = Foam::List<int>]\n"
                                 "    in file setCellField.H at line 269\n"
                                 "    Ignoring internal face "
                              << face << ". Suppressing further warnings.\n";
                } else {
                    std::cerr << "--> VelaCFD Warning: Ignoring internal face " << face
                              << ". Suppressing further warnings.\n";
                }
                break;
            }
            for (std::size_t p = 0; p < mesh_.patches.size(); ++p) {
                const Patch& patch = mesh_.patches[p];
                auto& pd = f.patches[p];
                // OpenFOAM 13: empty patches have no fvPatch faces.
                if ((setVolFields_ || io::foundationDialect()) && patch.type == "empty") continue;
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
        if (!procPatches_.empty()) evaluateProcessor(f, !faces);
        for (auto& pd : f.patches) pd.valueUniform = false;
        // v2412 evaluates the coupled patches, which builds each cyclicAMI
        // couple's weights (logged) on the first field, and writes the
        // values of the coupled patches (cyclicAMI, overset).
        if (esi2412_) {
            if (!amiLogged_) {
                amiLogged_ = true;
                // (Info prints at writePrecision.)
                const std::streamsize old = std::cout.precision(precision_);
                logAllAmiCreation(mesh_, geo_, "setFields");
                std::cout.precision(old);
            }
            evaluateCoupled2412(f);
        }
        // OpenFOAM v2412's fixedFluxPressure writes its gradient (0 when
        // not given), ahead of the value.
        if (esi2412_)
            for (auto& pd : f.patches)
                if (pd.type == "fixedFluxPressure" && !pd.dict.found("gradient")) {
                    io::Dictionary d;
                    for (const io::Entry* e : pd.dict.entries()) {
                        if (e->keyword() == "value") d.set("gradient", io::tokenize("uniform 0"));
                        if (e->isDict())
                            d.set(e->keyword(), e->dict());
                        else
                            d.set(e->keyword(), e->stream());
                    }
                    if (!d.found("gradient")) d.set("gradient", io::tokenize("uniform 0"));
                    pd.dict = d;
                }
        // OpenFOAM v1912 and the ESI releases write every patch field
        // back in its written form (defaulted entries, value constructed
        // where the file had none); the values are setFields'.
        if (!io::foundationDialect() && !setVolFields_ && fv.className.rfind("vol", 0) == 0) {
            if (!libNamesRead_) {
                libNamesRead_ = true;
                const fs::path root(case_.dir());
                if (controlDictLibs(root, case_.dir())) libNames_ = controlDictLibNames(root, case_.dir());
            }
            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                io::PatchFieldData& pd = f.patches[p];
                const Patch& patch = mesh_.patches[p];
                if (patch.type == "empty" || (esi2412_ && pd.type == "totalPressure")) continue;
                if (libraryPatchType(fv.className, pd.type, libNames_) != LibraryPatchType::builtIn) continue;
                if (patch.type != "patch" && patch.type != "wall") continue;
                std::vector<double> pi;
                for (label i = 0; i < patch.size; ++i)
                    for (int k = 0; k < nc; ++k) pi.push_back(original[mesh_.owner[patch.start + i] * nc + k]);
                // (Values the constructor sets, from the cells as read, stay:
                // keep-value types ignore setFields' assignment.)
                const bool had = pd.hasValue && (!keepValueTypes().count(pd.type) || extrapolates(p, fv.name));
                const std::vector<double> v = pd.value;
                writtenForm(pd, pi, nc, patch.size, true, case_.control().writeOptions(),
                            path + ": patch " + pd.name, "setFields", fv.name, nullptr, true);
                if (had) {
                    pd.value = v;
                    pd.hasValue = true;
                }
            }
        }
        // totalPressure (v2412) writes rho, psi and gamma with their
        // defaults, ahead of p0 (the value is setFields').
        if (esi2412_)
            for (std::size_t p = 0; p < f.patches.size(); ++p) {
                io::PatchFieldData& pd = f.patches[p];
                if (pd.type != "totalPressure" || !pd.hasValue) continue;
                const std::vector<double> v = pd.value;
                writtenForm(pd, v, f.nComponents, mesh_.patches[p].size, true, case_.control().writeOptions(),
                            path + ": patch " + pd.name, "setFields");
                pd.value = v;
                pd.hasValue = true;
            }
        // genericPatchField (v2412) writes its other entries as
        // primitiveEntry does: every token separated by a space.
        if (esi2412_) {
            if (!libNamesRead_) {
                libNamesRead_ = true;
                const fs::path root(case_.dir());
                if (controlDictLibs(root, case_.dir())) libNames_ = controlDictLibNames(root, case_.dir());
            }
            for (io::PatchFieldData& pd : f.patches)
                if (libraryPatchType(fv.className, pd.type, libNames_) == LibraryPatchType::generic)
                    spaceGenericEntries(pd, case_.control().writeOptions());
        }
        // The field is written as OpenFOAM writes a GeometricField: other
        // top-level entries (e.g. from an #include) are not kept.
        {
            io::Dictionary keep;
            if (const io::Entry* e = f.extra.findEntry("oriented")) keep.set("oriented", e->stream());
            f.extra = keep;
        }
        io::writeField(path, f, rdir, case_.control().writeOptions());
    }

    // OpenFOAM 13's extrapolatePatches { <patch or regex> (<field names
    // or quoted regexes>); }: the patches whose values setVolFields sets
    // from their cells whatever their condition.
    void setExtrapolatePatches(const io::Dictionary& d) {
        extrapolate_.assign(mesh_.patches.size(), {});
        for (std::size_t p = 0; p < mesh_.patches.size(); ++p) {
            const io::Entry* e = d.findEntry(mesh_.patches[p].name);
            if (!e) continue;
            if (e->isDict()) throw std::runtime_error(d.path() + ": " + e->keyword() + ": a list of fields expected");
            for (const io::Token& t : e->stream())
                if (t.isStringOrWord()) extrapolate_[p].push_back(t);
        }
    }

    // OpenFOAM 13's setVolFields/setPatchFields (defaultValues and zones)
    // rather than setCellField (the deprecated entries).
    void useSetVolFields(bool on, bool optionalEntries) {
        setVolFields_ = on;
        optionalEntries_ = optionalEntries;
    }

private:
    bool setVolFields_ = false, optionalEntries_ = false;
    bool esi2412_ = !io::foundationDialect() && io::esiVersion() >= 2412;
    const fa::FaMesh* areaMesh_ = nullptr;
    int precision_ = 6;

    // The value as OpenFOAM's Info prints it: "1", "(1 0 0)".
    std::string valueText(const FieldValue& fv) const {
        auto g = [&](double x) {
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.*g", precision_, x);
            return std::string(buf);
        };
        if (fv.value.size() == 1) return g(fv.value[0]);
        std::string s = "(";
        for (std::size_t i = 0; i < fv.value.size(); ++i) s += (i ? " " : "") + g(fv.value[i]);
        return s + ")";
    }
    std::vector<std::vector<io::Token>> extrapolate_;
    bool amiLogged_ = false;
    bool libNamesRead_ = false;
    std::vector<std::string> libNames_;
    std::unique_ptr<Couplings> couplings_;
    std::vector<parallel::ProcessorPatch> procPatches_;

    // Processor patch values as OpenFOAM writes them, once setFields has
    // set cell values: OpenFOAM 13/14 the cells next to them, v2412 the
    // neighbouring processor's cells (its processor patch evaluates to the
    // neighbour field). A patch read without a value, by a face source,
    // takes the cells next to it. Every process calls this for the same
    // fields (v2412 exchanges values).
    void evaluateProcessor(io::FieldData& f, bool cellsSet) {
        const int nc = f.nComponents;
        const bool neighbour = cellsSet && esi2412_;
        std::size_t nSlots = 0;
        for (const auto& q : procPatches_) nSlots += static_cast<std::size_t>(q.size);
        std::vector<double> v(nSlots * static_cast<std::size_t>(nc));
        for (const auto& q : procPatches_)
            for (label k = 0; k < q.size; ++k) {
                const std::size_t o = static_cast<std::size_t>(mesh_.owner[q.start + k]);
                for (int j = 0; j < nc; ++j)
                    v[static_cast<std::size_t>(q.ghostStart + k) * nc + j] = f.internal[o * nc + j];
            }
        if (neighbour) {
            for (int j0 = 0; j0 < nc; j0 += 3) {
                std::vector<Vec3> send(nSlots);
                for (std::size_t g = 0; g < nSlots; ++g) {
                    const double* x = &v[g * nc];
                    send[g] = Vec3{static_cast<scalar>(x[j0]), static_cast<scalar>(j0 + 1 < nc ? x[j0 + 1] : 0),
                                   static_cast<scalar>(j0 + 2 < nc ? x[j0 + 2] : 0)};
                }
                const std::vector<Vec3> got = parallel::exchangeFaceVectors(procPatches_, send);
                for (std::size_t g = 0; g < nSlots; ++g) {
                    v[g * nc + j0] = got[g].x;
                    if (j0 + 1 < nc) v[g * nc + j0 + 1] = got[g].y;
                    if (j0 + 2 < nc) v[g * nc + j0 + 2] = got[g].z;
                }
            }
        }
        for (const auto& q : procPatches_) {
            auto& pd = f.patches[static_cast<std::size_t>(q.patchi)];
            if (!cellsSet && pd.hasValue) continue;
            pd.value.assign(v.begin() + static_cast<std::ptrdiff_t>(q.ghostStart) * nc,
                            v.begin() + static_cast<std::ptrdiff_t>(q.ghostStart + q.size) * nc);
            pd.hasValue = true;
        }
    }

    // coupledFvPatchField::evaluate of v2412: overset patches take the
    // cells next to them; cyclicAMI faces w*own + (1-w)*neighbour, the
    // neighbour value interpolated with the AMI weights, then rotated.
    void evaluateCoupled2412(io::FieldData& f) {
        const int nc = f.nComponents;
        for (std::size_t p = 0; p < f.patches.size(); ++p) {
            auto& pd = f.patches[p];
            const Patch& patch = mesh_.patches[p];
            if (pd.type == "overset") {
                pd.hasValue = true;
                pd.value.assign(static_cast<std::size_t>(patch.size) * nc, 0.0);
                for (label i = 0; i < patch.size; ++i) {
                    const label o = mesh_.owner[patch.start + i];
                    for (int k = 0; k < nc; ++k) pd.value[i * nc + k] = f.internal[o * nc + k];
                }
            }
            if (pd.type != "cyclicAMI" || patch.type != "cyclicAMI") continue;
            if (!couplings_) couplings_ = std::make_unique<Couplings>(buildCouplings(mesh_, geo_));
            const Couplings& cp = *couplings_;
            const label g0 = cp.patchGhostStart[p];
            if (g0 < 0) io::refuse("setFields", "cyclicAMI patch " + patch.name + " without a coupling");
            pd.hasValue = true;
            pd.value.assign(static_cast<std::size_t>(patch.size) * nc, 0.0);
            for (label i = 0; i < patch.size; ++i) {
                const label g = g0 + i;
                const label o = mesh_.owner[patch.start + i];
                double nbr[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
                for (label d = cp.donorOffsets[g]; d < cp.donorOffsets[g + 1]; ++d)
                    for (int k = 0; k < nc; ++k) nbr[k] += cp.donorWeights[d] * f.internal[cp.donorCells[d] * nc + k];
                if (cp.ghostTransform[g] >= 0) {
                    const Tensor& R = cp.transforms[static_cast<std::size_t>(cp.ghostTransform[g])];
                    if (nc == 3) {
                        const Vec3 v = transform(R, Vec3{static_cast<scalar>(nbr[0]), static_cast<scalar>(nbr[1]),
                                                         static_cast<scalar>(nbr[2])});
                        nbr[0] = v.x;
                        nbr[1] = v.y;
                        nbr[2] = v.z;
                    } else if (nc != 1) {
                        io::refuse("setFields", "rotated cyclicAMI patch " + patch.name + " with a " + f.className);
                    }
                }
                const double w = cp.weight[g];
                for (int k = 0; k < nc; ++k) pd.value[i * nc + k] = w * f.internal[o * nc + k] + (1.0 - w) * nbr[k];
            }
        }
    }

    // wordReListMatcher: a word matches literally, a quoted string as a
    // regular expression.
    bool extrapolates(std::size_t p, const std::string& field) const {
        if (p >= extrapolate_.size()) return false;
        for (const io::Token& t : extrapolate_[p])
            if (t.isWord() ? t.text == field : std::regex_match(field, std::regex(t.text))) return true;
        return false;
    }

    // What constructing the patch field does to its value.
    void onRead(io::FieldData& f, std::size_t p) {
        auto& pd = f.patches[p];
        const Patch& patch = mesh_.patches[p];
        const int nc = f.nComponents;
        const std::size_t n = static_cast<std::size_t>(patch.size);
        // (OpenFOAM 13's non-conformal cyclics are coupled: no value either.)
        if (noValuePatchTypes().count(pd.type) || patch.type == "empty" || pd.type == "nonConformalCyclic" ||
            pd.type == "nonConformalProcessorCyclic") {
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
    std::cout << "Usage: vela setFields [-case <dir>] [-region <name>] [-dict <file>]\n"
                 "Set field values from system/setFieldsDict (defaultFieldValues, then each region's\n"
                 "fieldValues), as OpenFOAM's setFields does. Supported region sources:\n   ";
    for (const auto& s : supportedTopoSources()) std::cout << " " << s;
    std::cout << "\n";
}

}  // namespace

// OpenFOAM Foundation (v11+) setFieldsDict: defaultValues { field value; }
// then zones { <name> { type box|sphere|cylinder|lookup; zoneType cell|face;
// ...; values { field value; } } }. Cells (faces) are selected by their
// centres; lookup takes the cellZone (faceZone) of that name.
void setFoundationZones(const io::Dictionary& dict, const io::Case& c, const PolyMesh& mesh, const MeshGeometry& geo,
                        SetFields& sf) {
    (void)geo;
    sf.useSetVolFields(io::foundationDialect(), io::foundationDialect() && writeOptionalEntries(c.dir()));
    if (const io::Dictionary* ep = dict.findDict("extrapolatePatches")) sf.setExtrapolatePatches(*ep);
    if (const io::Dictionary* dv = dict.findDict("defaultValues")) {
        std::cout << "Setting field default values\n";
        for (const auto& fv : readFoundationValues(*dv)) sf.apply(fv, nullptr, nullptr);
        std::cout << "\n";
    }
    const io::Dictionary* zones = dict.findDict("zones");
    if (!zones) return;
    std::cout << "Setting field zone values\n";
    io::MeshExtras extras = c.meshExtras();
    const bool optional = io::foundationDialect() && writeOptionalEntries(c.dir());
    for (const io::Entry* ze : zones->entries()) {
        if (!ze->isDict()) continue;
        ze->markUsed();
        const io::Dictionary& z = ze->dict();
        std::cout << "Zone: " << ze->keyword() << "\n";
        // zoneGenerator::New, as a cell zone unless zoneType is given.
        const GeneratedZone g =
            generateZone(mesh, extras, ze->keyword(), z, c.dir(), z.found("zoneType") ? nullptr : "cell",
                         optional ? "system/setFieldsDict/" + ze->keyword() : std::string());
        const io::Dictionary* vals = z.findDict("values");
        if (!vals) throw std::runtime_error(z.path() + ": values expected");
        if (g.hasCells) {
            std::vector<char> sel(static_cast<std::size_t>(mesh.nCells), 0);
            for (label i : g.cells) sel[static_cast<std::size_t>(i)] = 1;
            for (const auto& fv : readFoundationValues(*vals)) sf.apply(fv, &sel, nullptr);
        }
        if (g.hasFaces) {
            std::vector<char> sel(static_cast<std::size_t>(mesh.nFaces()), 0);
            for (label i : g.faces) sel[static_cast<std::size_t>(i)] = 1;
            for (const auto& fv : readFoundationValues(*vals)) sf.apply(fv, nullptr, &sel);
        }
    }
}

// -parallel: the counts in a source's report ("with 312 cells") are the
// totals over the processors, as OpenFOAM reduces them. Every process
// reports the same text with its own counts.
std::string globalCounts(const std::string& line) {
    static const std::regex count(R"(with (\d+) (cells|faces|points))");
    std::string out;
    std::size_t last = 0;
    for (auto it = std::sregex_iterator(line.begin(), line.end(), count); it != std::sregex_iterator(); ++it) {
        const long long n = parallel::sum(std::stoll((*it)[1].str()));
        out += line.substr(last, static_cast<std::size_t>(it->position()) - last) + "with " + std::to_string(n) + " " +
               (*it)[2].str();
        last = static_cast<std::size_t>(it->position() + it->length());
    }
    return out + line.substr(last);
}

int runSetFields(const std::vector<std::string>& args) {
    std::string caseDir = ".", dictPath, region;
    bool parallelRun = false;
    std::string dictArg;  // -dict as given (v2412 and OpenFOAM 13 log it)
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        if (a == "-parallel") {
            parallelRun = true;
        } else if ((a == "-case" || a == "-dict") && i + 1 < args.size()) {
            (a == "-case" ? caseDir : dictPath) = args[++i];
            if (a == "-dict") dictArg = dictPath;
        } else if (a == "-region" && i + 1 < args.size()) {
            region = args[++i];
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
        // -parallel (mpirun -np <n>): each process sets the fields of its
        // processor directory (the case reads the processor's mesh and
        // fields, system/ from the case); only the first one logs, with the
        // totals of all of them; processor patch values are evaluated.
        if (parallelRun) {
            int argc0 = 0;
            char** argv0 = nullptr;
            if (!parallel::init(argc0, argv0, true))
                throw std::runtime_error("-parallel: this VelaCFD was built without MPI (VELA_ENABLE_MPI)");
            if (parallel::myRank() != 0) {
                static std::ostream* null = new std::ostream(nullptr);
                std::cout.rdbuf(null->rdbuf());
            }
        }
        // -region: the mesh, fields and system/<region>/setFieldsDict of
        // one region of a multi-region case.
        io::Case c(caseDir, region);
        const io::TimeDir start = io::startTimeDir(caseDir, c.control());
        std::cout << "Create time\n\n";
        printTimeDefaults(caseDir);
        const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
        if (esi2412) printOptimisationSwitches(c.control(), "setFields");
        // Source messages print numbers as Info does: at writePrecision.
        if (esi2412) setFormatNumberPrecision(c.control().writePrecision);
        std::cout << "Create mesh" << (region.empty() ? "" : " " + region) << " for time = " << start.name << "\n\n";
        const PolyMesh& mesh = c.readMesh();
        // OpenFOAM 13 stitches non-conformal couples while loading the mesh.
        // (Its patch-group lookups warn about a patch named like a group first.)
        if (io::foundationDialect()) {
            const std::string stitch =
                nonConformalStitchLog13(caseDir, region, start.name, c.control().writeOptions().precision, "setFields");
            if (!stitch.empty()) patchGroupWarnings(c.meshExtras().patches);
            std::cout << stitch;
        }
        const MeshGeometry geo = computeGeometry(mesh);
        if (dictPath.empty())
            dictPath = c.dir() + (region.empty() ? "/system/setFieldsDict" : "/system/" + region + "/setFieldsDict");
        const bool of13 = io::foundationDialect();
        // v2412 faMesh::TryNew: an area mesh in constant/finite-area/faMesh.
        std::unique_ptr<fa::FaMesh> areaMesh;
        if (esi2412 && region.empty()) {
            const fs::path faDir = fs::path(c.constantDir()) / "finite-area" / "faMesh";
            if (fs::exists(faDir / "faceLabels")) {
                areaMesh = std::make_unique<fa::FaMesh>(fa::FaMesh::read(c.dataDir()));
                std::cout << "Detected finite-area mesh\n";
            } else if (fs::exists(fs::path(c.constantDir()) / "faMesh")) {
                io::refuse("setFields", "a v2412 case with a finite-area mesh in constant/faMesh");
            }
        } else if (esi2412 && fs::exists(fs::path(c.constantDir()) / "finite-area")) {
            io::refuse("setFields", "-region with a finite-area mesh");
        }
        // OpenFOAM 13 logs systemDictIO's path (the -dict text, plus
        // setFieldsDict when it names a directory); v2412 the file name.
        std::string logged = "setFieldsDict";
        if (!dictArg.empty() && (of13 || esi2412)) {
            const fs::path given(dictArg);
            const bool dir = fs::is_directory(given.is_absolute() ? given : fs::path(caseDir) / given);
            logged = of13 ? (dir ? (given / "setFieldsDict").string() : dictArg)
                          : (dir ? std::string("setFieldsDict") : given.filename().string());
        }
        std::cout << (of13 ? "Reading \"" + logged + "\"\n\n" : "Reading " + logged + "\n\n");
        const io::Dictionary dict = io::readDictionary(dictPath, c.parseOptions());

        SetFields sf(c, geo, start.name);
        sf.setAreaMesh(areaMesh.get());
        if (parallelRun && parallel::nRanks() > 1)
            sf.setProcessorPatches(parallel::processorPatches(mesh, c.meshExtras()));
        if (dict.found("zones") || dict.found("defaultValues")) {
            setFoundationZones(dict, c, mesh, geo, sf);
            std::cout << (of13 ? "\nEnd\n\n" : "\nEnd\n");
            if (parallelRun) std::cout << "Finalising parallel run\n";
            return 0;
        }
        if (of13 && io::foundationVersion() >= 14) {
            // OpenFOAM 14 reads only defaultValues and zones: the v1912
            // defaultFieldValues/regions entries are left unread, and the
            // fields stay as they are.
            if (dict.found("defaultFieldValues") || dict.found("regions"))
                std::cerr << "vela setFields: notice: OpenFOAM 14 reads only 'defaultValues' and 'zones'; "
                             "'defaultFieldValues' and 'regions' are ignored, as OpenFOAM 14 does, and no "
                             "field is changed\n";
            std::cout << "\nEnd\n\n";
            if (parallelRun) std::cout << "Finalising parallel run\n";
            return 0;
        }
        if (esi2412) {
            // v2412: the defaults block only when given; a finite-area mesh
            // would set area fields too.
            if (dict.found("defaultFieldValues")) {
                std::cout << "Setting volume field default values\n";
                const std::vector<FieldValue> defs = readFieldValues(dict, "defaultFieldValues");
                for (const auto& fv : defs) sf.apply(fv, nullptr, nullptr);
                if (areaMesh) {
                    std::cout << "Setting area field default values\n";
                    for (const auto& fv : defs) sf.applyArea(fv, nullptr);
                }
                std::cout << "\n";
            }
            std::cout << "Setting field region values\n\n";
        } else {
            std::cout << "Setting field default values\n";
            // OpenFOAM 13 still reads the v1912 entries, with a note each.
            if (of13 && dict.found("defaultFieldValues"))
                std::cout << "    The 'defaultFieldValues' entry is deprecated, please use 'default'\n";
            if (dict.found("defaultFieldValues"))
                for (const auto& fv : readFieldValues(dict, "defaultFieldValues")) sf.apply(fv, nullptr, nullptr);
            std::cout << "\nSetting field region values\n";
            if (of13 && dict.found("regions"))
                std::cout << "    The 'regions' entry is deprecated, please use 'zones'\n";
        }

        TopoContext ctx;
        ctx.mesh = &mesh;
        ctx.extras = &c.meshExtras();
        ctx.geometry = &geo;
        ctx.polyMeshDir = io::polyMeshDir(c.dataDir(), region);
        ctx.timeDir = c.dataDir() + "/" + start.name + (region.empty() ? "" : "/" + region);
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
            if (esi2412) line = esi2412Message(line);
            if (io::foundationDialect()) line = foundation13Message(line);
            if (parallel::nRanks() > 1) line = globalCounts(line);
            std::string::size_type pos = 0;
            while ((pos = line.find('\n', pos)) != std::string::npos) line.replace(pos, 1, "\n    "), pos += 5;
            std::cout << "    " << line << "\n";
            if (esi2412) {
                long long n = 0;
                for (char s : selected) n += s ? 1 : 0;
                long long nCells = mesh.nCells;
                if (parallel::nRanks() > 1) n = parallel::sum(n), nCells = parallel::sum(nCells);
                if (kind == SetKind::cell)
                    std::cout << "    Selected " << n << "/" << nCells << " cells\n";
                else
                    std::cout << "    Selected " << n << " faces\n";
            }
            const std::vector<FieldValue> vals = readFieldValues(rd, "fieldValues");
            for (const auto& fv : vals) {
                if (kind == SetKind::cell)
                    sf.apply(fv, &selected, nullptr);
                else
                    sf.apply(fv, nullptr, &selected);
            }
            // v2412: a face source sets the area fields on the area faces
            // whose mesh faces it selected.
            if (areaMesh && kind == SetKind::face) {
                std::vector<label> areaFaces;
                const auto& labels = areaMesh->faceLabels;
                for (std::size_t i = 0; i < labels.size(); ++i)
                    if (selected[static_cast<std::size_t>(labels[i])]) areaFaces.push_back(static_cast<label>(i));
                std::cout << "    Selected " << areaFaces.size() << "/" << labels.size() << " area faces\n";
                for (const auto& fv : vals) sf.applyArea(fv, &areaFaces);
            }
        }
        std::cout << (of13 || esi2412 ? "\nEnd\n\n" : "\nEnd\n");
        if (parallelRun) std::cout << "Finalising parallel run\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setFields):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
