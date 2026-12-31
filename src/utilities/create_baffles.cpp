// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createBaffles`: OpenFOAM v1912's createBaffles (system/
// createBafflesDict), matched black-box:
//  - each baffle selects internal faces with an orientation (a faceZone and
//    its flipMap, or the faces whose cell-to-cell segment crosses a plate);
//  - every selected face becomes two boundary faces: the master one, on
//    the side the orientation points away from, keeps the face, the slave
//    one is the reversed face (first vertex kept) owned by the other cell;
//  - patchPairs makes the patches <baffle>_master and <baffle>_slave
//    (coupled types get each other as neighbourPatch); `patches` names
//    them. New patches are appended, in the group of the baffle; an
//    existing patch only receives faces;
//  - boundary faces are regrouped by patch, in original face order (a
//    baffle face counts as its internal face);
//  - the selected faces leave every face zone; each baffle gets a face
//    zone of its name with its master (flip 0) and slave (flip 1) faces;
//  - fields: new patches take the baffle's patchFields entry for the field,
//    else their constraint type, else calculated 0; faces added to an
//    existing patch get 0 in its per-face entries.
#include "vela/utilities/create_baffles.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "ami_log.hpp"
#include "coupled_order13.hpp"
#include "field_files.hpp"
#include "par_hooks.hpp"
#include "searchable_surface_line.hpp"
#include "vela/utilities/create_zones.hpp"
#ifndef VELA_SINGLE_PRECISION
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#include "searchable_surface_line.hpp"
#include "tri_surface_io.hpp"
#endif
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/thermal_baffle.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createBaffles";

struct NewPatch {
    std::string name;
    io::Dictionary info;         // patch dictionary (without patchFields)
    io::Dictionary patchFields;  // field name -> patch field dictionary
    std::string baffle;          // the group the patch joins (inGroups)
    bool pair = false;           // from patchPairs: in the baffle's coupleGroup
    bool fieldGroup = false;     // patchPairs with sameGroup: its patchFields get coupleGroup too
};

// The patch dictionary and patchFields of a patchPairs / master / slave entry.
void splitPatchDict(const io::Dictionary& d, io::Dictionary& info, io::Dictionary& fields) {
    for (const io::Entry* e : d.entries()) {
        if (e->keyword() == "patchFields" && e->isDict()) {
            fields = e->dict();
        } else if (e->keyword() == "name") {
            continue;
        } else if (e->isDict()) {
            info.set(e->keyword(), e->dict());
        } else {
            info.set(e->keyword(), e->stream());
        }
    }
}

double comp(const Vec3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; }

// ------------------------------------------------- thermal baffle forms
// controlDict `libs (thermalBaffleModels)` makes createBaffles build the
// baffle conditions as their own classes: thermalBaffle1D writes its solid
// on the owner side (the lower patch index of the pair), thermalBaffle (3-D)
// its region model on the first patch naming the region, whose
// construction extrudes and writes the region mesh.

bool isThermalBaffle1D(const std::string& t) { return t.rfind("compressible::thermalBaffle1D", 0) == 0; }
bool isThermalBaffle3D(const std::string& t) { return t == "compressible::thermalBaffle"; }

std::string wordOf(const io::Dictionary& d, const std::string& key, const std::string& where) {
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e || !e->isStream() || e->stream().size() != 1)
        throw std::runtime_error(where + ": entry " + key + " missing or not a single word");
    return e->stream()[0].isNumber() ? e->stream()[0].text : e->stream()[0].text;
}

std::string numberText(double v, const io::WriteOptions& wo) {
    std::string t;
    io::appendScalar(t, v, wo.precision);
    return t;
}

// A sub-dictionary entry (v1912: as `writeKeyword << dict << nl`).
void setSubDict(io::Dictionary& out, const std::string& key, const io::Dictionary& d, bool v1912) {
    out.set(v1912 ? std::string(1, io::kOldStyleDictMark) + key : key, d);
}

// The mixed entries a baffle writes before its own: refValue (= the value),
// refGradient, valueFraction, v2412 source, then the value.
void mixedBase(io::Dictionary& out, const io::PatchFieldData& pd, const std::vector<double>& v, double fraction,
               bool v2412, label size, const io::WriteOptions& wo, const std::string& where) {
    for (const char* k : {"refValue", "refGradient", "valueFraction"})
        if (pd.dict.findEntry(k, false, false)) io::refuse(kTool, where + ": " + pd.type + " with " + k);
    out.setText("type", pd.type);
    out.setText("refValue", dictFieldText(v, 1, "scalar", wo));
    const std::vector<double> zero(static_cast<std::size_t>(size), 0.0), frac(static_cast<std::size_t>(size), fraction);
    out.setText("refGradient", dictFieldText(zero, 1, "scalar", wo));
    out.setText("valueFraction", dictFieldText(frac, 1, "scalar", wo));
    if (v2412) out.setText("source", dictFieldText(zero, 1, "scalar", wo));
    out.setText("value", dictFieldText(v, 1, "scalar", wo));
}

void thermalBaffle1DForm(io::PatchFieldData& pd, bool owner, label size, bool v2412, const io::WriteOptions& wo,
                         const std::string& where) {
    if (pd.type != "compressible::thermalBaffle1D<hConstSolidThermoPhysics>")
        io::refuse(kTool, where + ": " + pd.type + " (written form of hConstSolidThermoPhysics only)");
    if (!pd.hasValue) io::refuse(kTool, where + ": " + pd.type + " without a value");
    const io::Dictionary& d = pd.dict;
    for (const char* k : {"offset", "offsets", "offsetMode", "distance", "sampleWorld", "sampleDatabase"})
        if (d.findEntry(k, false, false)) io::refuse(kTool, where + ": " + pd.type + " with " + k);
    const std::string mode = d.getOrDefault<std::string>("sampleMode", "nearestPatchFace");
    if (mode != "nearestPatchFace") io::refuse(kTool, where + ": " + pd.type + " sampleMode " + mode);
    io::Dictionary out;
    mixedBase(out, pd,
              pd.value.size() == 1 ? std::vector<double>(static_cast<std::size_t>(size), pd.value[0]) : pd.value, 0.0,
              v2412, size, wo, where);
    // mappedPatchBase.
    out.setText("sampleMode", mode);
    for (const char* k : {"sampleRegion", "samplePatch", "coupleGroup"})
        if (const io::Entry* e = d.findEntry(k, false, false)) out.set(k, e->stream());
    if (owner) {
        for (const char* k : {"thickness", "qs"}) {
            if (!d.findEntry(k, false, false)) throw std::runtime_error(where + ": " + pd.type + " needs " + k);
            out.setText(k, dictFieldText(io::readPatchEntry(d, k, 1, static_cast<std::size_t>(size)), 1, "scalar", wo));
        }
        // The solid (hConst, rhoConst, constIso) in its write order.
        const auto sub = [&](const char* name) -> const io::Dictionary& {
            const io::Dictionary* s = d.findDict(name);
            if (!s) throw std::runtime_error(where + ": " + pd.type + " needs the sub-dictionary " + name);
            return *s;
        };
        const auto one = [&](const char* dict, std::initializer_list<const char*> keys) {
            io::Dictionary o;
            for (const char* k : keys) o.setText(k, numberText(sub(dict).get<double>(k), wo));
            out.set(dict, o);
        };
        one("specie", {"molWeight"});
        one("equationOfState", {"rho"});
        one("thermodynamics", {"Cp", "Hf"});
        one("transport", {"kappa"});
    }
    const std::vector<double> qrPrev = d.findEntry("qrPrevious", false, false)
                                           ? io::readPatchEntry(d, "qrPrevious", 1, static_cast<std::size_t>(size))
                                           : std::vector<double>(static_cast<std::size_t>(size), 0.0);
    out.setText("qrPrevious", dictFieldText(qrPrev, 1, "scalar", wo));
    out.setText("qr", d.getOrDefault<std::string>("qr", "none"));
    out.setText("qrRelaxation", numberText(d.getOrDefault<double>("qrRelaxation", 1.0), wo));
    pd.dict = std::move(out);
    pd.typeInPlace = true;
    pd.valueInPlace = true;
}

void thermalBaffle3DForm(io::PatchFieldData& pd, bool owner, label size, bool v2412, const io::WriteOptions& wo,
                         const std::string& where) {
    if (!pd.hasValue) io::refuse(kTool, where + ": " + pd.type + " without a value");
    const io::Dictionary& d = pd.dict;
    for (const char* k : {"thicknessLayers", "kappaLayers", "thicknessLayer", "kappaLayer", "logInterval",
                          "writePrecision", "updateHeader", "writeToFile", "useUserTime", "verbose", "prefix", "field",
                          "setAverage", "functions", "kappaValue", "alphaValue"})
        if (d.findEntry(k, false, false)) io::refuse(kTool, where + ": " + pd.type + " with " + k);
    io::Dictionary out;
    mixedBase(out, pd,
              pd.value.size() == 1 ? std::vector<double>(static_cast<std::size_t>(size), pd.value[0]) : pd.value, 1.0,
              v2412, size, wo, where);
    const std::string Tnbr = d.getOrDefault<std::string>("Tnbr", "T");
    const std::string qrNbr = d.getOrDefault<std::string>("qrNbr", "none");
    const std::string qr = d.getOrDefault<std::string>("qr", "none");
    const bool inertia = d.getOrDefault<bool>("thermalInertia", false);
    const std::string kMethod = wordOf(d, "kappaMethod", where);
    const auto name = [&](const char* k) { return d.getOrDefault<std::string>(k, v2412 ? "" : "none"); };
    if (v2412) {
        if (Tnbr != "T") out.setText("Tnbr", Tnbr);
        if (qrNbr != "none") out.setText("qrNbr", qrNbr);
        if (qr != "none") out.setText("qr", qr);
        out.setText("logInterval", "-1");
        if (inertia) out.setText("thermalInertia", "true");
        out.setText("writePrecision", std::to_string(wo.precision > 0 ? wo.precision : 6));
        out.setText("updateHeader", "1");
        out.setText("writeToFile", "0");
        out.setText("useUserTime", "1");
        out.setText("kappaMethod", kMethod);
        for (const char* k : {"kappa", "alphaAni", "alpha"})
            if (!name(k).empty()) out.setText(k, name(k));
    } else {
        out.setText("Tnbr", Tnbr);
        out.setText("qrNbr", qrNbr);
        out.setText("qr", qr);
        out.setText("thermalInertia", inertia ? "true" : "false");
        out.setText("thicknessLayers", "0()");
        out.setText("kappaLayers", "0()");
        out.setText("kappaMethod", kMethod);
        for (const char* k : {"kappa", "alphaAni", "alpha"}) out.setText(k, name(k));
    }
    if (owner) {
        const std::string model = wordOf(d, "extrudeModel", where);
        out.setText("extrudeModel", model);
        out.setText("nLayers", std::to_string(d.get<label>("nLayers")));
        out.setText("expansionRatio", numberText(d.get<double>("expansionRatio"), wo));
        out.setText("columnCells", wordOf(d, "columnCells", where));
        const io::Dictionary* coeffs = d.findDict(model + "Coeffs");
        if (!coeffs) throw std::runtime_error(where + ": " + pd.type + " needs " + model + "Coeffs");
        setSubDict(out, model + "Coeffs", *coeffs, !v2412);
        out.setText("region", wordOf(d, "region", where));
        if (v2412 && !d.getOrDefault<bool>("internal", true)) out.setText("internal", "false");
        out.setText("active", wordOf(d, "active", where));
        for (const char* k : {"thermoType", "mixture", "radiation"}) {
            const io::Dictionary* s = d.findDict(k);
            if (!s) throw std::runtime_error(where + ": " + pd.type + " needs the sub-dictionary " + k);
            setSubDict(out, k, *s, !v2412);
        }
    }
    pd.dict = std::move(out);
    pd.typeInPlace = true;
    pd.valueInPlace = true;
}

// The log of the region model a thermalBaffle builds (extrude model,
// thermo, radiation), as OpenFOAM prints it while constructing it.
void thermalBaffleLog(const io::Dictionary& d, bool v2412, const std::string& where) {
    const std::string model = wordOf(d, "extrudeModel", where);
    const io::WriteOptions plain;
    std::string coeffs, thermo;
    io::writeDictionary(coeffs, d.subDict(model + "Coeffs"), 4, plain);
    io::writeDictionary(thermo, d.subDict("thermoType"), 4, plain);
    std::cout << "Selecting extrudeModel " << model << "\nSelected extrudeModel for " << model << " using coeffs \n{\n"
              << coeffs << "}\n\n    Selecting region model functions\n    none\n\nThe thermal baffle is 3D"
              << (v2412 ? "" : " ") << "\n\nSelecting thermodynamics package \n{\n"
              << thermo << "}\n\n";
    const io::Dictionary& rad = d.subDict("radiation");
    const std::string rm = rad.getOrDefault<std::string>("radiationModel", "none");
    std::cout << "Selecting radiationModel " << rm << "\n";
    if (rm == "opaqueSolid") {
        std::cout << "Selecting absorptionEmissionModel "
                  << rad.getOrDefault<std::string>("absorptionEmissionModel", "none") << "\nSelecting scatterModel "
                  << rad.getOrDefault<std::string>("scatterModel", "none") << "\n";
    }
}

bool coupledType(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip";
}

}  // namespace

int runCreateBaffles(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, region, dictArg, meshName;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
                dictArg = dictPath;
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-mesh" && i + 1 < argv.size()) {
                meshName = argv[++i];
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createBaffles [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]\n"
                             "Turn internal faces into boundary faces on two patches (system/createBafflesDict),\n"
                             "as OpenFOAM's createBaffles does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela createBaffles -help)");
            }
        }
        const fs::path root(caseDir);
        fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (dictPath.empty()) {
            dictPath = (root / "system" / regionPath / "createBafflesDict").string();
        } else if (io::isFoundationCase(caseDir) && fs::path(dictPath).filename() == fs::path(dictPath) &&
                   !fs::is_directory(root / dictPath)) {
            // OpenFOAM 13: a bare file name is read from system/[<region>/]
            // (system/meshes/<name>[/<region>]/ under -mesh <name>).
            dictPath = (root / "system" / (meshName.empty() ? fs::path() : fs::path("meshes") / meshName) / regionPath /
                        dictPath)
                           .string();
        } else if (fs::is_directory(fs::path(dictPath).is_relative() ? root / dictPath : fs::path(dictPath))) {
            dictPath = ((fs::path(dictPath).is_relative() ? root / dictPath : fs::path(dictPath)) / "createBafflesDict")
                           .string();
        } else if (fs::path(dictPath).is_relative()) {
            dictPath = (root / dictPath).string();
        }
        // OpenFOAM 13 -mesh <name>: the mesh in constant/meshes/<name>[/<region>]
        // (the dictionary stays system/[<region>/]).
        const std::string regionArg = region;  // as given, for the log
        if (!meshName.empty()) {
            if (!io::isFoundationCase(caseDir)) io::refuse(kTool, "-mesh outside OpenFOAM 13 cases");
            regionPath = fs::path("meshes") / meshName / regionPath;
            region = regionPath.string();
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // createBaffles writes points at writePrecision
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh" << (regionArg.empty() ? std::string() : " " + regionArg)
                  << " for time = " << start.name << "\n\n";

        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nInternal = mesh.nInternalFaces();
        const bool overset = oversetLoaded(io::readDictionary((root / "system" / "controlDict").string()));

        io::ParseOptions po;
        po.caseDir = caseDir;
        // (what reading logs, OpenFOAM 13's #calc lines, follows the
        // "Reading" line)
        std::ostringstream readLog;
        std::streambuf* const coutBuf = std::cout.rdbuf(readLog.rdbuf());
        io::Dictionary dict;
        try {
            dict = io::readDictionary(dictPath, po);
        } catch (...) {
            std::cout.rdbuf(coutBuf);
            throw;
        }
        std::cout.rdbuf(coutBuf);
        // OpenFOAM 13's dictionary: owner/neighbour patches (directly in the
        // baffle or in `patches`), `type surface`, `fields` (default off).
        // An OpenFOAM 13 case is read the OpenFOAM 13 way whatever spelling
        // its dictionary uses (OpenFOAM 13 still takes master/slave).
        bool foundation = io::isFoundationCase(caseDir);
        if (const io::Dictionary* bs = dict.findDict("baffles"))
            for (const io::Entry* be : bs->entries()) {
                if (!be->isDict()) continue;
                const io::Dictionary& bd = be->dict();
                const io::Dictionary* pd = bd.findDict("patches");
                if (bd.found("owner") || (pd && pd->found("owner")) ||
                    bd.getOrDefault<std::string>("type", "") == "surface")
                    foundation = true;
            }
        if (foundation)
            std::cout << "Reading \"" << (dictArg.empty() ? std::string("createBafflesDict") : dictArg) << "\"\n\n";
        else
            std::cout << "Reading baffle criteria from createBafflesDict\n\n";
        std::cout << readLog.str();
        if (foundation) overwrite = true;  // OpenFOAM 13 always overwrites
        const bool writeFields = !foundation || dict.getOrDefault<bool>("fields", false);
        if (writeFields && !meshName.empty()) io::refuse(kTool, "fields with -mesh");
        const bool internalOnly = dict.getOrDefault<bool>("internalFacesOnly", false);
        if (internalOnly) std::cout << "Not converting faces on non-coupled patches.\n\n";
        const bool esi2412 = !foundation && !io::foundationDialect() && io::esiVersion() >= 2412;
        // The ESI log (v1912 as v2412, but for its warning's wording): the
        // fields per class (ReadFields, names sorted), then the zones, then
        // the patches.
        const bool esiLog = !foundation && !io::foundationDialect();
        if (esiLog) {
            std::cout << "Reading geometric fields\n\n";
            if (writeFields) {
                std::error_code fec;
                const fs::path fdir = root / start.name / regionPath;
                if (fs::is_directory(fdir, fec)) {
                    const auto present = fieldsIn(fdir, false);
                    for (const char* cls :
                         {"volScalarField", "volVectorField", "volSphericalTensorField", "volSymmTensorField",
                          "volTensorField", "surfaceScalarField", "surfaceVectorField", "surfaceSphericalTensorField",
                          "surfaceSymmTensorField", "surfaceTensorField"}) {
                        std::set<std::string> names;
                        for (const auto& [file, c] : present)
                            if (c == cls)
                                names.insert(file.size() > 3 && file.compare(file.size() - 3, 3, ".gz") == 0
                                                 ? file.substr(0, file.size() - 3)
                                                 : file);
                        if (names.empty()) continue;
                        std::cout << "Reading " << cls << ":";
                        for (const std::string& n : names) std::cout << " " << n;
                        std::cout << "\n";
                    }
                }
            }
        }
        std::vector<std::string> zoneNames2412;
        for (const io::Zone& z : extras.faceZones) zoneNames2412.push_back(z.name);
        // OpenFOAM 13 lists the fields as it reads them, before the baffles.
        if (foundation && writeFields) {
            std::cout << "Reading geometric fields\n\n";
            printFoundationFieldReads(root / start.name / regionPath, extras.patches);
            std::cout << "\n";
        }
        // OpenFOAM 13's log comes in blocks: the zones, the patches, the
        // conversions.
        std::vector<std::string> zoneLines, patchLines;
        const MeshGeometry geo = computeGeometry(mesh);

        // Patches: the existing ones, then the new ones in creation order.
        std::vector<std::string> patchNames;
        for (const Patch& p : mesh.patches) patchNames.push_back(p.name);
        std::vector<NewPatch> newPatches;
        auto patchIndex = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < patchNames.size(); ++p)
                if (patchNames[p] == n) return static_cast<label>(p);
            return -1;
        };
        auto addPatch = [&](const std::string& name, const io::Dictionary& info, const io::Dictionary& fields,
                            const std::string& baffle, bool pair, bool fieldGroup = false) -> label {
            const label existing = patchIndex(name);
            if (existing >= 0) {
                if (foundation) {
                    // Settings beyond the name and patchFields: OpenFOAM 13
                    // warns and leaves the patch as it is.
                    patchLines.push_back("Patch '" + name + "' already exists in the mesh");
                    for (const std::string& k : info.keys())
                        if (k != "name" && k != "patchFields") {
                            std::cerr << "--> FOAM Warning : Patch settings found in " << dictPath << " for patch '"
                                      << name << "', but this patch already exists so these settings will not be "
                                      << "used\n";
                            break;
                        }
                } else if (esi2412) {
                    patchLines.push_back("Patch '" + name +
                                         "' already exists.  Only moving patch faces - type will remain the same");
                } else {
                    std::cout << "Patch '" << name
                              << "' already exists.  Only moving patch faces - type will remain the same\n";
                }
                return existing;
            }
            if (foundation) patchLines.push_back("Adding patch '" + name + "' to the mesh");
            patchNames.push_back(name);
            newPatches.push_back({name, info, fields, baffle, pair, fieldGroup});
            return static_cast<label>(patchNames.size()) - 1;
        };

        // Selected faces: face -> (master patch, slave patch, flip, baffle).
        struct Baffle {
            std::vector<std::pair<label, label>> pairs;  // (master, slave) patches
            bool flip;
            std::size_t baffle;
        };
        std::map<label, Baffle> baffled;
        std::vector<std::string> baffleNames;
        std::vector<std::pair<label, label>> bafflePairs;  // first (owner, neighbour) patches per baffle
        const io::Dictionary& baffles = dict.subDict("baffles");
        for (const io::Entry* be : baffles.entries()) {
            if (!be->isDict()) continue;
            const std::string& bname = be->keyword();
            const io::Dictionary& bd = be->dict();
            const std::string type = bd.get<std::string>("type");
            std::vector<std::pair<label, bool>> sel;  // face, flip
            std::size_t zoneCount = 0;                // OpenFOAM 13: the faces the selection puts in its zone
            if (type == "faceZone") {
                const std::string zn = bd.get<std::string>("zoneName");
                const io::Zone* zone = nullptr;
                for (const io::Zone& z : extras.faceZones)
                    if (z.name == zn) zone = &z;
                // A missing zone selects no faces, as in OpenFOAM.
                zoneCount = zone ? zone->labels.size() : 0;
                for (std::size_t i = 0; zone && i < zone->labels.size(); ++i) {
                    const label f = zone->labels[i];
                    if (f >= nInternal && internalOnly) {
                        // (OpenFOAM 13 converts the faces of coupled
                        // patches all the same.)
                        const label pi = mesh.whichPatch(f);
                        const std::string& pt = pi >= 0 ? mesh.patches[static_cast<std::size_t>(pi)].type : "";
                        if (!foundation || pt != "cyclic") continue;
                    }
                    sel.emplace_back(f, i < zone->flipMap.size() && zone->flipMap[i]);
                }
            } else if ((type == "searchableSurface" || (foundation && type == "surface")) &&
                       bd.get<std::string>("surface") == "plate") {
                // The faces whose owner-to-neighbour centre segment crosses
                // the plate; the master side is the one the plate normal
                // (+ along its zero span) points away from.
                const Vec3 o = bd.get<Vec3>("origin"), span = bd.get<Vec3>("span");
                int ax = -1;
                for (int k = 0; k < 3; ++k)
                    if (comp(span, k) == 0) ax = k;
                if (ax < 0) throw std::runtime_error(dictPath + ": baffle " + bname + ": plate span has no zero");
                for (label f = 0; f < nInternal; ++f) {
                    const Vec3& a = geo.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const Vec3& b =
                        geo.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    const double da = comp(a, ax) - comp(o, ax), db = comp(b, ax) - comp(o, ax);
                    if ((da < 0) == (db < 0) || da == db) continue;
                    const double t = da / (da - db);
                    bool inside = true;
                    for (int k = 0; k < 3; ++k) {
                        if (k == ax) continue;
                        const double x = comp(a, k) + t * (comp(b, k) - comp(a, k));
                        const double lo = std::min(comp(o, k), comp(o, k) + comp(span, k)),
                                     hi = std::max(comp(o, k), comp(o, k) + comp(span, k));
                        if (x < lo || x > hi) inside = false;
                    }
                    if (inside) sel.emplace_back(f, db < da);
                }
            } else if (type == "searchableSurface" && bd.get<std::string>("surface") == "triSurfaceMesh") {
#ifdef VELA_SINGLE_PRECISION
                io::refuse(kTool, "triSurfaceMesh selections in single-precision builds");
#else
                // searchableSurfaceSelection on a triSurfaceMesh: the internal
                // faces whose owner-to-neighbour centre segment hits the
                // surface (triSurfaceSearch's octree findLine, nearest hit);
                // flipped when the hit triangle's normal opposes the segment.
                for (const Patch& pt : mesh.patches)
                    if (pt.size > 0 && isCoupledPatchType(pt.type))
                        io::refuse(kTool,
                                   "baffle " + bname + ": triSurfaceMesh selection on a mesh with coupled patches");
                if (!bd.found("name")) io::refuse(kTool, "baffle " + bname + ": triSurfaceMesh without a name");
                const std::string sname = bd.get<std::string>("name");
                const fs::path sp = root / "constant" / "triSurface" / sname;
                const TriSurfaceData surf = readTriSurface(sp.string(), kTool);
                std::vector<Vec3> tp;
                for (const auto& q : surf.points) tp.push_back(Vec3{q[0], q[1], q[2]});
                auto triP = [&](std::size_t t, int k) {
                    return tp[static_cast<std::size_t>(surf.faces[t][static_cast<std::size_t>(k)])];
                };
                octree::Tree tree;
                {
                    std::vector<char> used(tp.size(), 0);
                    for (const auto& tf : surf.faces)
                        for (int v : tf) used[static_cast<std::size_t>(v)] = 1;
                    std::vector<Vec3> upts;
                    for (std::size_t i = 0; i < tp.size(); ++i)
                        if (used[i]) upts.push_back(tp[i]);
                    if (!surf.faces.empty())
                        tree.build(
                            octree::searchDomain(upts), static_cast<label>(surf.faces.size()),
                            [&](label t, const octree::Box& b) {
                                return trigeom::triOverlapsBox(triP(static_cast<std::size_t>(t), 0),
                                                               triP(static_cast<std::size_t>(t), 1),
                                                               triP(static_cast<std::size_t>(t), 2), b);
                            },
                            10);
                }
                for (label f = 0; f < nInternal && !tree.empty(); ++f) {
                    const Vec3& a = geo.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const Vec3& b =
                        geo.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    Vec3 hp;
                    const label idx = tree.findLine(
                        false, a, b, 1e-14,
                        [&](label ti, const Vec3& st, const Vec3& en, Vec3& pt) {
                            double t;
                            const std::size_t k = static_cast<std::size_t>(ti);
                            return trigeom::triIntersect(triP(k, 0), triP(k, 1), triP(k, 2), st, en - st, 1e-14, pt,
                                                         t) &&
                                   t <= 1;
                        },
                        hp);
                    if (idx < 0) continue;
                    // triangle::unitNormal (zero below ROOTVSMALL), dotted with
                    // the segment.
                    const std::size_t k = static_cast<std::size_t>(idx);
                    const Vec3 p0 = triP(k, 0), p1 = triP(k, 1), p2 = triP(k, 2);
                    const double e1[3] = {p1.x - p0.x, p1.y - p0.y, p1.z - p0.z};
                    const double e2[3] = {p2.x - p0.x, p2.y - p0.y, p2.z - p0.z};
                    double n[3] = {0.5 * (e1[1] * e2[2] - e1[2] * e2[1]), 0.5 * (e1[2] * e2[0] - e1[0] * e2[2]),
                                   0.5 * (e1[0] * e2[1] - e1[1] * e2[0])};
                    const double m = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
                    for (double& c : n) c = m < 1e-150 ? 0.0 : c / m;
                    const double d = n[0] * (static_cast<double>(b.x) - a.x) + n[1] * (static_cast<double>(b.y) - a.y) +
                                     n[2] * (static_cast<double>(b.z) - a.z);
                    sel.emplace_back(f, d < 0);
                }
#endif
            } else if (foundation && type == "surface") {
                // OpenFOAM 13 searchableSurfaceSelection: the internal faces
                // whose owner-to-neighbour centre segment hits the surface,
                // flipped when the surface normal there opposes the segment.
                for (const Patch& pt : mesh.patches)
                    if (pt.size > 0 && isCoupledPatchType(pt.type))
                        io::refuse(kTool, "baffle " + bname + ": surface selection on a mesh with coupled patches");
#ifdef VELA_SINGLE_PRECISION
                io::refuse(kTool, "surface selections in single-precision builds");
#else
                const SurfaceLine line = searchableSurfaceLine(bd, caseDir);
                for (label f = 0; f < nInternal; ++f) {
                    const Vec3& a = geo.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const Vec3& b =
                        geo.cellCentres[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    const auto n = line(a, b);
                    if (n) sel.emplace_back(f, dot(*n, b - a) < 0);
                }
#endif
            } else {
                io::refuse(kTool, "baffle " + bname + ": selection type " + type +
                                      (type == "searchableSurface" ? " " + bd.get<std::string>("surface") : ""));
            }
            // faceSelection: `flip` turns every selected face round.
            if (bd.getOrDefault<bool>("flip", false))
                for (auto& fs_ : sel) fs_.second = !fs_.second;
            std::sort(sel.begin(), sel.end());
            std::vector<std::pair<label, label>> pairs;
            if (bd.isDict("patchPairs")) {
                io::Dictionary info, fields;
                splitPatchDict(bd.subDict("patchPairs"), info, fields);
                io::Dictionary mi = info, si = info;
                if (coupledType(info.get<std::string>("type"))) {
                    mi.setText("neighbourPatch", bname + "_slave");
                    si.setText("neighbourPatch", bname + "_master");
                }
                // The halves' coupleGroup: the baffle's name, or (sameGroup
                // off, 3D thermal baffles) <name>Group_master / _slave.
                const bool sameGroup = info.getOrDefault<bool>("sameGroup", true);
                const std::string gm = sameGroup ? bname : bname + "Group_master";
                const std::string gs = sameGroup ? bname : bname + "Group_slave";
                const std::string pt = info.get<std::string>("type");
                if (pt == "mappedWall" || pt == "mappedPatch") {
                    mi.setText("coupleGroup", gm);
                    si.setText("coupleGroup", gs);
                }
                const label m = addPatch(bname + "_master", mi, fields, gm, true, sameGroup);
                pairs.emplace_back(m, addPatch(bname + "_slave", si, fields, gs, true, sameGroup));
            } else {
                // master/slave, then master2/slave2, ... (OpenFOAM 13: owner
                // and neighbour, in `patches` or in the baffle itself).
                const io::Dictionary& pd = bd.isDict("patches") ? bd.subDict("patches") : bd;
                const bool on = pd.isDict("owner");
                for (int k = 1;; ++k) {
                    const std::string suffix = k == 1 ? "" : std::to_string(k);
                    if (on && k > 1) break;
                    if (!pd.isDict((on ? "owner" : "master") + suffix)) break;
                    const io::Dictionary& md = pd.subDict((on ? "owner" : "master") + suffix);
                    const io::Dictionary& sd = pd.subDict((on ? "neighbour" : "slave") + suffix);
                    io::Dictionary mi, mf, si, sf;
                    splitPatchDict(md, mi, mf);
                    splitPatchDict(sd, si, sf);
                    const label m = addPatch(md.get<std::string>("name"), mi, mf, bname, false);
                    pairs.emplace_back(m, addPatch(sd.get<std::string>("name"), si, sf, bname, false));
                }
            }
            for (const auto& [f, flip] : sel) {
                if (baffled.count(f)) io::refuse(kTool, "a face in more than one baffle");
                baffled[f] = {pairs, flip, baffleNames.size()};
            }
            if (type != "faceZone") zoneCount = sel.size();
            if (foundation)
                zoneLines.push_back("Created zone '" + bname + "' with " + std::to_string(zoneCount) + " faces");
            else if (esiLog) {
                // (an existing zone of the baffle's name, else a new one)
                std::size_t zi = 0;
                while (zi < zoneNames2412.size() && zoneNames2412[zi] != bname) ++zi;
                if (zi == zoneNames2412.size()) zoneNames2412.push_back(bname);
                zoneLines.push_back("Created zone " + bname + " at index " + std::to_string(zi) + " with " +
                                    std::to_string(sel.size()) + " faces");
            } else
                std::cout << "Created zone " << bname << " at index " << extras.faceZones.size() + baffleNames.size()
                          << " with " << sel.size() << " faces\n";
            bafflePairs.push_back(pairs.empty() ? std::pair<label, label>{-1, -1} : pairs[0]);
            baffleNames.push_back(bname);
        }

        // New boundary faces: per patch, (sort key, face, owner, flipped).
        struct BFace {
            label key;     // order within the patch
            label orig;    // original face
            bool reverse;  // reversed (slave side)
            label owner;
            int baffle;  // baffle index, -1 for an original boundary face
            bool slave;
            label rot = 0;  // first vertex (OpenFOAM 13 cyclic ordering)
        };
        std::vector<std::vector<BFace>> byPatch(patchNames.size());
        // A master face keeps its face's place; slave faces and the extra
        // copies of a boundary face (master2, ...) are new faces, after all
        // the others, in face order.
        label added = mesh.nFaces();
        bool movedBoundary = false;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label k = 0; k < mesh.patches[p].size; ++k) {
                const label f = mesh.patches[p].start + k;
                if (baffled.count(f)) continue;
                byPatch[p].push_back({f, f, false, mesh.owner[static_cast<std::size_t>(f)], -1, false});
            }
        for (const auto& [f, b] : baffled) {
            const label o = mesh.owner[static_cast<std::size_t>(f)];
            const int bi = static_cast<int>(b.baffle);
            if (f >= nInternal && foundation) {
                // OpenFOAM 13: the face moves to the owner patch, or the
                // neighbour patch where the zone flips it.
                movedBoundary = true;
                const auto& pr = b.pairs[0];
                byPatch[static_cast<std::size_t>(b.flip ? pr.second : pr.first)].push_back(
                    {f, f, false, o, bi, b.flip});
                continue;
            }
            if (f >= nInternal) {
                // A boundary face goes to every master patch, or every slave
                // patch where the zone flips it.
                static const bool masterOnly = std::getenv("VELA_CREATE_BAFFLES_BOUNDARY_MASTER") != nullptr;
                const bool toSlave = b.flip && !masterOnly;
                movedBoundary = true;
                for (std::size_t k = 0; k < b.pairs.size(); ++k)
                    byPatch[static_cast<std::size_t>(toSlave ? b.pairs[k].second : b.pairs[k].first)].push_back(
                        {k == 0 ? f : added++, f, false, o, bi, toSlave});
                continue;
            }
            const label n = mesh.neighbour[static_cast<std::size_t>(f)];
            byPatch[static_cast<std::size_t>(b.pairs[0].first)].push_back({f, f, b.flip, b.flip ? n : o, bi, false});
            byPatch[static_cast<std::size_t>(b.pairs[0].second)].push_back(
                {added++, f, !b.flip, b.flip ? o : n, bi, true});
            // master2/slave2, ...: added faces, the same two sides (each
            // patch gets its faces in face order, so one counter will do).
            for (std::size_t k = 1; k < b.pairs.size(); ++k) {
                byPatch[static_cast<std::size_t>(b.pairs[k].first)].push_back(
                    {added++, f, b.flip, b.flip ? n : o, bi, false});
                byPatch[static_cast<std::size_t>(b.pairs[k].second)].push_back(
                    {added++, f, !b.flip, b.flip ? o : n, bi, true});
            }
        }
        for (auto& v : byPatch)
            std::stable_sort(v.begin(), v.end(), [](const BFace& a, const BFace& b) { return a.key < b.key; });
        auto faceVerts = [&](const BFace& bf) {
            const label* v = mesh.face(bf.orig);
            const label n = mesh.faceSize(bf.orig);
            std::vector<label> f{v[0]};
            for (label k = 1; k < n; ++k) f.push_back(v[bf.reverse ? n - k : k]);
            return f;
        };
        if (foundation) {
            // OpenFOAM 13 orders the new cyclic patches by walking them.
            for (std::size_t p = mesh.patches.size(); p < patchNames.size(); ++p) {
                const NewPatch& nw = newPatches[p - mesh.patches.size()];
                if (nw.info.get<std::string>("type") != "cyclic") continue;
                const label q = patchIndex(nw.info.get<std::string>("neighbourPatch"));
                if (q < 0) throw std::runtime_error("patch " + nw.name + ": neighbourPatch not found");
                if (static_cast<std::size_t>(q) < p) continue;  // the owner half orders both
                if (static_cast<std::size_t>(q) < mesh.patches.size())
                    io::refuse(kTool, "patch " + nw.name + ": a cyclic whose neighbour patch exists already");
                auto& own = byPatch[p];
                auto& nbr = byPatch[static_cast<std::size_t>(q)];
                if (own.empty() || own.size() != nbr.size()) continue;
                FaceVerts fo, fn;
                for (const BFace& bf : own) fo.push_back(faceVerts(bf));
                for (const BFace& bf : nbr) fn.push_back(faceVerts(bf));
                std::vector<label> om, op, nm, np;
                order13(mesh.points, fo, fn, om, op, nm, np);
                auto apply = [](std::vector<BFace>& v, const std::vector<label>& map, const std::vector<label>& pt) {
                    std::vector<BFace> r(v.size());
                    for (std::size_t i = 0; i < v.size(); ++i) {
                        r[static_cast<std::size_t>(map[i])] = v[i];
                        r[static_cast<std::size_t>(map[i])].rot = pt[i];
                    }
                    v.swap(r);
                };
                apply(own, om, op);
                apply(nbr, nm, np);
            }
        }
        // v2412 builds the cyclicACMI couples' AMI (and logs it) when the
        // mesh changes, before the field warning.
        std::ostringstream pendingWarning;
        if (foundation) {
            for (const std::string& l : zoneLines) std::cout << l << "\n";
            std::cout << "\n";
            for (const std::string& l : patchLines) std::cout << l << "\n";
            std::cout << "\n";
            std::vector<label> nConverted(baffleNames.size(), 0);
            for (const auto& [f, b] : baffled) ++nConverted[b.baffle];
            for (std::size_t b = 0; b < baffleNames.size(); ++b) {
                const auto [m, n] = bafflePairs[b];
                std::cout << "Converted " << nConverted[b] << " faces into boundary faces on ";
                if (m == n)
                    std::cout << "patch '" << patchNames[static_cast<std::size_t>(m)] << "'\n";
                else
                    std::cout << "patches '" << patchNames[static_cast<std::size_t>(m)] << "' and '"
                              << patchNames[static_cast<std::size_t>(n)] << "'\n";
            }
            std::cout << "\n";
        } else if (esiLog) {
            for (const std::string& l : zoneLines) std::cout << l << "\n";
            for (const std::string& l : patchLines) std::cout << l << "\n";
            // A warning per baffle, master/slave pair and patch whose faces
            // in the baffle's zone become baffle faces.
            {
                const bool v1912Form = io::esiVersion() < 2006;
                std::vector<std::set<std::size_t>> withBoundary(baffleNames.size());
                std::vector<const std::vector<std::pair<label, label>>*> bpairs(baffleNames.size(), nullptr);
                for (const auto& [f, b] : baffled) {
                    if (f < nInternal) continue;
                    const label pi = mesh.whichPatch(f);
                    if (pi < 0) continue;
                    withBoundary[b.baffle].insert(static_cast<std::size_t>(pi));
                    bpairs[b.baffle] = &b.pairs;
                }
                for (std::size_t b = 0; b < baffleNames.size(); ++b)
                    for (std::size_t k = 0; bpairs[b] && k < bpairs[b]->size(); ++k)
                        for (std::size_t pi : withBoundary[b]) {
                            const Patch& pt = mesh.patches[pi];
                            if (!v1912Form && isCoupledPatchType(pt.type)) continue;
                            const std::string pm = patchNames[static_cast<std::size_t>((*bpairs[b])[k].first)];
                            const std::string ps = patchNames[static_cast<std::size_t>((*bpairs[b])[k].second)];
                            if (v1912Form)
                                std::cout << "--> FOAM Warning : \n    From function void createFaces(bool, const "
                                             "Foam::fvMesh&, const Foam::faceZone&, const labelList&, const "
                                             "labelList&, Foam::polyTopoChange&, Foam::bitSet&, Foam::label&)\n    in "
                                             "file createBaffles.C at line 401\n    Found boundary face (in patch "
                                          << pt.name;
                            else
                                std::cout << "--> FOAM Warning : \n    From void createFaces(bool, const "
                                             "Foam::fvMesh&, const Foam::faceZone&, const Foam::labelUList&, const "
                                             "Foam::labelUList&, Foam::polyTopoChange&, Foam::bitSet&, "
                                             "Foam::label&)\n    in file createBaffles.C at line 399\n    Found "
                                             "boundary face (patch "
                                          << pt.name;
                            std::cout << ") in faceZone " << baffleNames[b] << " to convert to baffle patches " << pm
                                      << "/" << ps
                                      << "\n    Set internalFacesOnly to true in the createBaffles control "
                                         "dictionary if you don't wish to convert boundary faces.\n";
                        }
            }
            // The baffle patches (sorted), and whether any was empty before.
            std::set<std::string> bp;
            bool anyEmpty = false;
            for (const auto& [f, b] : baffled)
                for (const auto& [m, n] : b.pairs)
                    for (label q : {m, n}) {
                        bp.insert(patchNames[static_cast<std::size_t>(q)]);
                        if (static_cast<std::size_t>(q) >= mesh.patches.size() ||
                            mesh.patches[static_cast<std::size_t>(q)].size == 0)
                            anyEmpty = true;
                    }
            // (one conversion per face and master/slave pair)
            std::size_t nConverted = 0;
            for (const auto& [f, b] : baffled) nConverted += std::max<std::size_t>(1, b.pairs.size());
            std::cout << "Converted " << nConverted << " faces into boundary faces in patches " << bp.size() << "(";
            bool first = true;
            for (const std::string& n : bp) {
                std::cout << (first ? "" : " ") << n;
                first = false;
            }
            std::cout << ")\n\n";
            if (anyEmpty)
                pendingWarning
                    << (esi2412 ? "--> FOAM Warning : \n    From int main(int, char**)\n    in file "
                                  "createBaffles.C at line 861\n"
                                : "--> FOAM Warning : \n    From function int main(int, char**)\n    in file "
                                  "createBaffles.C at line 867\n")
                    << "    Setting field on boundary faces to zero.\nYou might have to edit these fields.\n";
        } else {
            std::cout << "Converted " << baffled.size() << " faces into boundary faces\n";
        }

        PolyMesh out;
        out.points = mesh.points;
        out.nCells = mesh.nCells;
        out.faceOffsets.push_back(0);
        std::vector<label> newInternal(static_cast<std::size_t>(nInternal), -1);
        // OpenFOAM 13 maps every zone through the topology change: each new
        // face made from a zone face joins the zone, flipped when the face
        // was reversed.
        std::vector<std::vector<std::pair<label, bool>>> newFromFace;
        if (foundation) newFromFace.resize(static_cast<std::size_t>(mesh.nFaces()));
        auto pushFace = [&](label f, bool reverse, label rot = 0) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            std::vector<label> fv{v[0]};
            for (label k = 1; k < n; ++k) fv.push_back(v[reverse ? n - k : k]);
            for (label k = 0; k < n; ++k) out.faceVertices.push_back(fv[static_cast<std::size_t>((k + rot) % n)]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        };
        for (label f = 0; f < nInternal; ++f) {
            if (baffled.count(f)) continue;
            newInternal[static_cast<std::size_t>(f)] = static_cast<label>(out.owner.size());
            pushFace(f, false);
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
            out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
        }
        std::vector<io::PatchInfo> infos = extras.patches;
        std::vector<std::vector<std::pair<label, bool>>> baffleZone(baffleNames.size());  // new face, slave
        std::vector<label> newBoundary(static_cast<std::size_t>(mesh.nFaces()), -1);
        for (std::size_t p = 0; p < patchNames.size(); ++p) {
            Patch np;
            np.name = patchNames[p];
            if (p < mesh.patches.size()) {
                np = mesh.patches[p];
            } else {
                const NewPatch& nw = newPatches[p - mesh.patches.size()];
                np.type = nw.info.get<std::string>("type");
                io::PatchInfo info = patchEntry(nw.name, nw.info, kTool, overset);
                // Groups: the type's, then the baffle's.
                std::vector<std::string> groups;
                if (const io::Entry* g = info.dict.findEntry("inGroups", false, false))
                    for (const io::Token& t : g->stream())
                        if (t.isWord() && t.text != "List<word>") groups.push_back(t.text);
                if (std::find(groups.begin(), groups.end(), nw.baffle) == groups.end()) groups.push_back(nw.baffle);
                // (OpenFOAM 13 writes the word list with its type.)
                std::string g = (io::foundationDialect() ? "List<word> " : "") + std::to_string(groups.size()) + "(";
                for (std::size_t k = 0; k < groups.size(); ++k) g += (k ? " " : "") + groups[k];
                info.dict.setText("inGroups", g + ")");
                info.groups = groups;
                // patchPairs patches are in the baffle's coupleGroup, which
                // coupled patches write.
                if (nw.pair && coupledType(np.type)) info.dict.setText("coupleGroup", nw.baffle);
                // OpenFOAM 13: transformType (none for a new cyclic without
                // one; it has no `unknown`).
                if (foundation && np.type == "cyclic" && !nw.info.found("transform") &&
                    info.dict.findEntry("transform", false, false)) {
                    info.dict.remove("transform");
                    if (!info.dict.findEntry("transformType", false, false)) info.dict.setText("transformType", "none");
                }
                infos.push_back(info);
            }
            np.start = static_cast<label>(out.owner.size());
            for (const BFace& bf : byPatch[p]) {
                if (bf.baffle >= 0) {
                    baffleZone[static_cast<std::size_t>(bf.baffle)].emplace_back(static_cast<label>(out.owner.size()),
                                                                                 bf.slave);
                    if (foundation)
                        newFromFace[static_cast<std::size_t>(bf.orig)].emplace_back(
                            static_cast<label>(out.owner.size()), bf.reverse);
                } else
                    newBoundary[static_cast<std::size_t>(bf.orig)] = static_cast<label>(out.owner.size());
                pushFace(bf.orig, bf.reverse, bf.rot);
                out.owner.push_back(bf.owner);
            }
            np.size = static_cast<label>(out.owner.size()) - np.start;
            out.patches.push_back(np);
        }
        io::MeshExtras ox = extras;
        ox.patches = infos;
        {
            bool acmi = false;
            for (const Patch& p : out.patches) acmi = acmi || (p.type == "cyclicACMI" && p.size > 0);
            if (acmi && !esi2412) io::refuse(kTool, "cyclicACMI baffles outside the v2412 dialect (the ACMI log)");
            if (acmi) {
                PolyMesh amiMesh = out;
                std::vector<const io::Dictionary*> dicts;
                for (const auto& info : infos) dicts.push_back(&info.dict);
                readPatchCouplings(amiMesh, dicts);
                logAllAmiCreation(amiMesh, computeGeometry(amiMesh), kTool, true);
            }
        }
        std::cout << pendingWarning.str();
        for (io::Zone& z : ox.faceZones) {
            if (foundation) {
                std::map<label, bool> m;
                for (std::size_t i = 0; i < z.labels.size(); ++i) {
                    const label f = z.labels[i];
                    const bool fl = i < z.flipMap.size() && z.flipMap[i];
                    const label nf = f < nInternal ? newInternal[static_cast<std::size_t>(f)]
                                                   : newBoundary[static_cast<std::size_t>(f)];
                    if (nf >= 0) m[nf] = fl;
                    for (const auto& [g, rev] : newFromFace[static_cast<std::size_t>(f)]) m[g] = fl != rev;
                }
                io::Zone nz{z.name, z.type, {}, {}};
                nz.oriented = z.oriented;
                for (const auto& [g, fl] : m) {
                    nz.labels.push_back(g);
                    if (z.oriented) nz.flipMap.push_back(fl);
                }
                z = nz;
                continue;
            }
            io::Zone nz{z.name, z.type, {}, {}};
            for (std::size_t i = 0; i < z.labels.size(); ++i) {
                const label f = z.labels[i];
                const label nf =
                    f < nInternal ? newInternal[static_cast<std::size_t>(f)] : newBoundary[static_cast<std::size_t>(f)];
                if (nf < 0) continue;
                nz.labels.push_back(nf);
                nz.flipMap.push_back(i < z.flipMap.size() && z.flipMap[i]);
            }
            z = nz;
        }
        for (std::size_t b = 0; b < baffleNames.size(); ++b) {
            auto& v = baffleZone[b];
            std::sort(v.begin(), v.end());
            io::Zone z{baffleNames[b], "faceZone", {}, {}};
            for (const auto& [f, s] : v) {
                z.labels.push_back(f);
                z.flipMap.push_back(s);
            }
            // A zone of the baffle's name is replaced in place.
            auto it = std::find_if(ox.faceZones.begin(), ox.faceZones.end(),
                                   [&](const io::Zone& zz) { return zz.name == z.name; });
            if (it != ox.faceZones.end())
                *it = z;
            else
                ox.faceZones.push_back(z);
        }

        // Fields of the start time.
        struct BaffleRegion {
            label patch;
            std::string patchName, coupleGroup, region;
            label nLayers;
            scalar thickness;
            bool internal;
        };
        std::vector<BaffleRegion> baffleRegions;
        const fs::path tdir = root / start.name / regionPath;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        std::vector<label> sizes;
        for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
        std::error_code ec;
        // controlDict `libs` make their patch types real classes, which
        // write their own form (e.g. wall functions' Cmu, kappa, E) or do
        // more (thermalBaffle builds a region mesh): refused.
        const std::vector<std::string> libNames =
            controlDictLibs(root, caseDir) ? controlDictLibNames(root, caseDir) : std::vector<std::string>{};
        auto refuseLibraryType = [&](const std::string& cls, const std::string& type, const std::string& where) {
            // (v2412 builds its own library types, e.g. the permeable
            // pressure/velocity ones, with their own written forms.)
            if (esi2412 && libNames.empty() && libraryPatchType(cls, type, libNames) == LibraryPatchType::library)
                io::refuse(kTool, where + ": patch type " + type + " (OpenFOAM v2412's own written form)");
            if (libNames.empty()) return;
            // (Library types take their written form below, refused there
            // where it is not decoded.)
            if (isThermalBaffle1D(type) || isThermalBaffle3D(type)) return;
            const LibraryPatchType how = libraryPatchType(cls, type, libNames);
            if (how == LibraryPatchType::unknown)
                io::refuse(kTool, where + ": patch type " + type + " with controlDict libs (its own written form)");
        };
        if (writeFields && fs::is_directory(tdir, ec)) {
            // OpenFOAM 13 reads <field>.orig when <field> is missing (and
            // writes <field>).
            const auto present = fieldsIn(tdir, foundation);
            for (const auto& [file, cls] : present) {
                std::string name = file;
                const bool orig = name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0;
                if (orig) {
                    name.resize(name.size() - 5);
                    if (present.count(name)) continue;
                }
                if (kindOf(cls) != FieldKind::vol)
                    io::refuse(kTool, (tdir / file).string() + ": " + cls + " (only volume fields yet)");
                if (esi2412) {
                    // v2412 maps a patch's other field entries onto faces
                    // moved into it (as lists): refused for patches that
                    // already had faces.
                    const io::FieldData lf =
                        io::readField((tdir / file).string(), &extras.patches, &sizes, mesh.nCells, po);
                    std::set<label> grown;
                    for (const auto& [f, b] : baffled)
                        for (const auto& [m, n] : b.pairs)
                            for (label q : {m, n})
                                if (static_cast<std::size_t>(q) < mesh.patches.size() &&
                                    mesh.patches[static_cast<std::size_t>(q)].size > 0)
                                    grown.insert(q);
                    for (label q : grown) {
                        const io::PatchFieldData& pp = lf.patches[static_cast<std::size_t>(q)];
                        for (const io::Entry* e : pp.dict.entries())
                            if (e->keyword() != "value" && e->isStream() && !e->stream().empty() &&
                                (e->stream()[0].isWord("uniform") || e->stream()[0].isWord("nonuniform")))
                                io::refuse(kTool, (tdir / file).string() + ": patch " +
                                                      mesh.patches[static_cast<std::size_t>(q)].name + ": entry " +
                                                      e->keyword() + " mapped onto the faces moved into it (v2412)");
                    }
                    if (libNames.empty())
                        for (const io::PatchFieldData& pp : lf.patches)
                            refuseLibraryType(cls, pp.type, (tdir / file).string());
                }
                if (!libNames.empty()) {
                    const io::FieldData lf =
                        io::readField((tdir / file).string(), &extras.patches, &sizes, mesh.nCells, po);
                    for (const io::PatchFieldData& pp : lf.patches)
                        refuseLibraryType(cls, pp.type, (tdir / file).string());
                    for (const NewPatch& nw : newPatches)
                        if (nw.patchFields.isDict(name))
                            refuseLibraryType(cls, nw.patchFields.subDict(name).getOrDefault<std::string>("type", ""),
                                              (tdir / file).string());
                }
                const std::string path = (tdir / file).string();
                io::FieldData f = io::readField(path, &extras.patches, &sizes, mesh.nCells, po);
                const int nc = f.nComponents;
                const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
                const std::vector<double> internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                // (OpenFOAM 14 evaluates pressureInletOutletVelocity without a
                // value on the original faces.)
                if (foundation && nc == 3)
                    evaluateUnsetPatchValues(f, internal, nc, mesh, wo, path, kTool, "pressureInletOutletVelocity");
                io::FieldData o = f;
                o.patches.clear();
                for (std::size_t p = 0; p < patchNames.size(); ++p) {
                    const Patch& np = out.patches[p];
                    // Cell values next to the faces, and whether a cyclic
                    // patch is the owner half.
                    std::vector<double> pi;
                    for (label i = 0; i < np.size; ++i) {
                        const label c = out.owner[static_cast<std::size_t>(np.start + i)];
                        for (int k = 0; k < nc; ++k) pi.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                    }
                    io::PatchFieldData pd;
                    bool fromDict = false;  // (from the baffle's patchFields)
                    pd.name = np.name;
                    if (p < mesh.patches.size()) {
                        pd = f.patches[p];
                        // As OpenFOAM reads it (values it constructs on the
                        // original faces), before faces come or go.
                        {
                            std::vector<double> piOrig;
                            for (label i = 0; i < mesh.patches[p].size; ++i) {
                                const label c = mesh.owner[static_cast<std::size_t>(mesh.patches[p].start + i)];
                                for (int k = 0; k < nc; ++k)
                                    piOrig.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                            }
                            writtenForm(pd, piOrig, nc, mesh.patches[p].size, true, wo, path + ": patch " + np.name,
                                        kTool);
                        }
                        const io::Dictionary srcDict = pd.dict;
                        const bool grew = static_cast<label>(byPatch[p].size()) != mesh.patches[p].size ||
                                          std::any_of(byPatch[p].begin(), byPatch[p].end(),
                                                      [](const BFace& bf) { return bf.baffle >= 0; });
                        if (grew) {
                            // Faces added to an existing patch take their
                            // cell's value; other uniform entries stay as
                            // they are.
                            const bool added = std::any_of(byPatch[p].begin(), byPatch[p].end(),
                                                           [](const BFace& bf) { return bf.baffle >= 0; });
                            for (const io::Entry* e : srcDict.entries()) {
                                if (e->isDict()) continue;
                                const io::TokenList& t = e->stream();
                                const bool isValue = e->keyword() == "value";
                                if (t.empty() || !(t[0].isWord("nonuniform") || (isValue && t[0].isWord("uniform"))))
                                    continue;
                                int enc = nc;
                                if (t[0].isWord("nonuniform") && t.size() > 1) enc = listComponents(t[1]);
                                if (enc == 0 || (!isValue && added))
                                    io::refuse(kTool, path + ": patch " + np.name + ": nonuniform " + e->keyword() +
                                                          " on a patch that receives baffle faces");
                                const std::vector<double> full = io::readPatchEntry(
                                    srcDict, e->keyword(), enc, static_cast<std::size_t>(mesh.patches[p].size));
                                std::vector<double> v;
                                for (std::size_t i = 0; i < byPatch[p].size(); ++i) {
                                    const BFace& bf = byPatch[p][i];
                                    const label li = bf.baffle >= 0 ? -1 : bf.orig - mesh.patches[p].start;
                                    for (int k = 0; k < enc; ++k)
                                        v.push_back(
                                            li < 0 ? pi[i * static_cast<std::size_t>(nc) + static_cast<std::size_t>(k)]
                                                   : full[static_cast<std::size_t>(li * enc + k)]);
                                }
                                const char* et = enc == 1   ? "scalar"
                                                 : enc == 3 ? "vector"
                                                 : enc == 6 ? "symmTensor"
                                                            : "tensor";
                                pd.dict.setText(e->keyword(),
                                                v.empty() ? listText(v, enc, et, wo) : entryText(v, enc, et, wo));
                                if (isValue) {
                                    pd.value = v;
                                    pd.valueUniform = false;
                                }
                            }
                        }
                    } else {
                        const NewPatch& nw = newPatches[p - mesh.patches.size()];
                        if (nw.patchFields.isDict(name)) {
                            fromDict = true;
                            pd.dict = nw.patchFields.subDict(name);
                            pd.type = pd.dict.get<std::string>("type");
                            if (nw.fieldGroup && !finiteVolumeTypes().count(pd.type) &&
                                !pd.dict.findEntry("coupleGroup", false, false)) {
                                // Generic patch fields (e.g. wall functions) write the
                                // coupleGroup createBaffles gives them.
                                // (dictionary::set appends it; generic fields write
                                // their entries in order, then value.)
                                io::Dictionary dd;
                                for (const io::Entry* e : pd.dict.entries()) {
                                    if (e->keyword() == "value") continue;
                                    if (e->isDict())
                                        dd.set(e->keyword(), e->dict());
                                    else
                                        dd.set(e->keyword(), e->stream());
                                }
                                dd.setText("coupleGroup", nw.baffle);
                                if (const io::Entry* v = pd.dict.findEntry("value", false, false))
                                    dd.set("value", v->stream());
                                pd.dict = std::move(dd);
                            }
                            pd.hasValue = pd.dict.findEntry("value", false, false) != nullptr;
                            if (pd.hasValue) {
                                pd.value = io::readPatchEntry(pd.dict, "value", nc, static_cast<std::size_t>(np.size));
                                pd.valueUniform = false;
                            }
                        } else if (io::isConstraintPatchType(np.type)) {
                            pd.type = np.type;
                            pd.dict.setText("type", np.type);
                            if (np.type == "cyclicACMI") {
                                // (v2412 writes its value: zero, as any new
                                // baffle face's)
                                pd.hasValue = true;
                                pd.valueUniform = false;
                                pd.value.assign(static_cast<std::size_t>(np.size * nc), 0.0);
                                setFieldEntry(pd.dict, "value", pd.value, nc, ltype, wo, np.size > 0);
                            }
                        } else {
                            pd.type = "calculated";
                            pd.dict.setText("type", "calculated");
                            pd.hasValue = true;
                            pd.valueUniform = false;
                            pd.value.assign(static_cast<std::size_t>(np.size * nc), 0.0);
                            setFieldEntry(pd.dict, "value", pd.value, nc, ltype, wo, np.size > 0);
                        }
                    }
                    bool owner = true;
                    if (const io::Entry* e = infos[p].dict.findEntry("neighbourPatch", false, false))
                        if (e->isStream() && !e->stream().empty())
                            for (std::size_t q = 0; q < patchNames.size(); ++q)
                                if (patchNames[q] == e->stream()[0].text) owner = p < q;
                    if (!(isThermalBaffle1D(pd.type) || isThermalBaffle3D(pd.type)))
                    {
                        // (An existing patch was written in its form on the
                        // original faces above; its values are mapped now.)
                        writtenForm(pd, pi, nc, np.size, owner, wo, path + ": patch " + np.name, kTool, "", nullptr,
                                    fromDict, p >= mesh.patches.size());
                        // (A baffle without faces: its entries as empty lists.)
                        if (fromDict && np.size == 0) emptyPatchEntries(pd, nc, wo);
                    }
                    o.patches.push_back(std::move(pd));
                }
                if (!libNames.empty()) {
                    // The thermal baffles (controlDict libs thermalBaffleModels).
                    std::set<std::string> regions;
                    std::vector<std::string> types;
                    for (io::PatchFieldData& pd : o.patches) {
                        types.push_back(pd.type);
                        if (isThermalBaffle1D(pd.type) || isThermalBaffle3D(pd.type)) {
                            if (foundation) io::refuse(kTool, path + ": " + pd.type + " (OpenFOAM 13 written form)");
                            if (nc != 1) io::refuse(kTool, path + ": " + pd.type + " on a non-scalar field");
                        }
                    }
                    for (std::size_t p = 0; p < o.patches.size(); ++p) {
                        io::PatchFieldData& pd = o.patches[p];
                        const std::string where = path + ": patch " + out.patches[p].name;
                        const label size = out.patches[p].size;
                        if (isThermalBaffle1D(pd.type)) {
                            // Owner: the lower index of the pair (the other
                            // patch of its coupleGroup).
                            const std::string g = pd.dict.getOrDefault<std::string>("coupleGroup", "");
                            label nbr = -1;
                            for (std::size_t q = 0; q < infos.size(); ++q)
                                if (q != p && !g.empty() &&
                                    std::find(infos[q].groups.begin(), infos[q].groups.end(), g) !=
                                        infos[q].groups.end())
                                    nbr = static_cast<label>(q);
                            if (nbr < 0) io::refuse(kTool, where + ": " + pd.type + " without its paired patch");
                            thermalBaffle1DForm(pd, static_cast<label>(p) < nbr, size, esi2412, wo, where);
                        } else if (isThermalBaffle3D(pd.type)) {
                            const std::string region = pd.dict.getOrDefault<std::string>("region", "none");
                            const bool owner = region != "none" && regions.insert(region).second;
                            if (owner) {
                                if (!overwrite)
                                    io::refuse(kTool,
                                               where + ": " + pd.type + " building its region without -overwrite");
                                if (!regionPath.empty())
                                    io::refuse(kTool, where + ": " + pd.type + " in a mesh region");
                                const std::string model = wordOf(pd.dict, "extrudeModel", where);
                                if (model != "linearNormal")
                                    io::refuse(kTool, where + ": " + pd.type + " extrudeModel " + model);
                                if (pd.dict.get<double>("expansionRatio") != 1.0 ||
                                    pd.dict.getOrDefault<bool>("columnCells", false))
                                    io::refuse(kTool, where + ": " + pd.type +
                                                          " with expansionRatio other than 1 "
                                                          "or columnCells");
                                thermalBaffleLog(pd.dict, esi2412, where);
                                const bool internal = pd.dict.getOrDefault<bool>("internal", true);
                                const std::string g = infos[p].dict.getOrDefault<std::string>("coupleGroup", "");
                                if (g.empty())
                                    io::refuse(kTool, where + ": " + pd.type + " on a patch without coupleGroup");
                                baffleRegions.push_back(
                                    {static_cast<label>(p), out.patches[p].name, g, region,
                                     pd.dict.get<label>("nLayers"),
                                     static_cast<scalar>(
                                         pd.dict.subDict("linearNormalCoeffs").get<double>("thickness")),
                                     internal});
                            }
                            thermalBaffle3DForm(pd, owner, size, esi2412, wo, where);
                        }
                    }
                    // The other library types; the baffles stay as made above.
                    for (io::PatchFieldData& pd : o.patches)
                        if (isThermalBaffle1D(pd.type) || isThermalBaffle3D(pd.type))
                            pd.type =
                                "\x01"
                                "baffle";
                    decomposeLibraryForms(o, path, out, wo, libNames, kTool);
                    for (std::size_t p = 0; p < o.patches.size(); ++p)
                        if (o.patches[p].type ==
                            "\x01"
                            "baffle")
                            o.patches[p].type = types[p];
                }
                fields.emplace_back(name, std::move(o));
            }
        }

        // After converting boundary faces, patches left without faces go.
        // OpenFOAM 13 always filters, and keeps the baffle patches and the
        // constraint types even when empty.
        std::vector<char> keep;
        if (foundation) {
            static const std::set<std::string> constraint{"cyclic",
                                                          "cyclicSlip",
                                                          "cyclicAMI",
                                                          "cyclicACMI",
                                                          "cyclicRepeatAMI",
                                                          "empty",
                                                          "internal",
                                                          "nonConformalCyclic",
                                                          "nonConformalError",
                                                          "nonConformalProcessorCyclic",
                                                          "processor",
                                                          "processorCyclic",
                                                          "symmetry",
                                                          "symmetryPlane",
                                                          "wedge"};
            std::set<std::string> bafflePatches;
            for (const auto& [f, b] : baffled)
                for (const auto& [m, n] : b.pairs)
                    for (label q : {m, n}) bafflePatches.insert(patchNames[static_cast<std::size_t>(q)]);
            for (const auto& [m, n] : bafflePairs)
                for (label q : {m, n})
                    if (q >= 0) bafflePatches.insert(patchNames[static_cast<std::size_t>(q)]);
            for (const Patch& p : out.patches)
                keep.push_back(p.size > 0 || constraint.count(p.type) || bafflePatches.count(p.name));
            movedBoundary = std::find(keep.begin(), keep.end(), char(0)) != keep.end();
        }
        static const bool oldFilter = std::getenv("VELA_CREATE_BAFFLES_OLD_PATCH_FILTER") != nullptr;
        if (!foundation && !oldFilter) {
            // ESI filterPatches: keep coupled patches, patches with faces
            // and the patches the dictionary names; the heading only when
            // one goes.
            std::set<std::string> named;
            for (const auto& [f, b] : baffled)
                for (const auto& [m, n] : b.pairs)
                    for (label q : {m, n}) named.insert(patchNames[static_cast<std::size_t>(q)]);
            for (const auto& [m, n] : bafflePairs)
                for (label q : {m, n})
                    if (q >= 0) named.insert(patchNames[static_cast<std::size_t>(q)]);
            for (const Patch& p : out.patches)
                keep.push_back(p.size > 0 || isCoupledPatchType(p.type) || named.count(p.name));
            movedBoundary = std::find(keep.begin(), keep.end(), char(0)) != keep.end();
        }
        if (movedBoundary) {
            std::cout << "\nRemoving zero-sized patches:\n";
            if (!foundation && oldFilter)
                for (const Patch& p : out.patches) keep.push_back(p.size > 0);
            auto filter = [&](auto& v) {
                std::size_t j = 0;
                for (std::size_t i = 0; i < v.size(); ++i)
                    if (keep[i]) {
                        if (i != j) v[j] = std::move(v[i]);
                        ++j;
                    }
                v.resize(j);
            };
            for (std::size_t i = 0; i < out.patches.size(); ++i)
                if (!keep[i])
                    std::cout << "    " << out.patches[i].name << " type " << out.patches[i].type << " at position "
                              << i << "\n";
            filter(out.patches);
            filter(ox.patches);
            for (auto& [name, f] : fields) filter(f.patches);
            if (foundation || !oldFilter) std::cout << "\n";
        }

        // The region meshes the thermal baffles build (v2412 internal
        // baffles also give the fluid's slave patch the top offsets).
        std::vector<std::pair<std::size_t, std::vector<Vec3>>> slaveOffsets;
        for (const BaffleRegion& br : baffleRegions) {
            label pm = -1;
            for (std::size_t q = 0; q < out.patches.size(); ++q)
                if (out.patches[q].name == br.patchName) pm = static_cast<label>(q);
            std::vector<Vec3> offsets;
            solvers::writeBaffleRegionMesh(out, pm, br.patchName, br.coupleGroup, root.string(), br.region, br.nLayers,
                                           br.thickness, br.internal, wo.precision, &offsets);
            if (offsets.empty()) continue;
            const std::string sg = br.coupleGroup.substr(0, br.coupleGroup.find('_')) + "_slave";
            std::vector<std::size_t> in;
            for (std::size_t q = 0; q < ox.patches.size(); ++q)
                if (std::find(ox.patches[q].groups.begin(), ox.patches[q].groups.end(), sg) !=
                    ox.patches[q].groups.end())
                    in.push_back(q);
            if (in.size() != 1)
                throw std::runtime_error("thermalBaffle: group " + sg + " on region " +
                                         (regionPath.empty() ? std::string("region0") : regionPath.string()) +
                                         " contains other than one patch");
            for (Vec3& v : offsets) v = Vec3{-v.x, -v.y, -v.z};
            ox.patches[in[0]].dict.setText("offsetMode", "nonuniform");
            ox.patches[in[0]].dict.setText("offsets",
                                           "@@VELA_SLAVE_OFFSETS_" + std::to_string(slaveOffsets.size()) + "@@");
            slaveOffsets.emplace_back(in[0], std::move(offsets));
        }

        // Write.
        fs::path outDir;
        std::string location, timeName;
        if (overwrite) {
            outDir = pmDir;
            timeName = start.name;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = root / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing mesh to " << timeName << "\n";
        ox.topoChangeNote = foundation;  // (OpenFOAM 13's compact note)
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        if (!slaveOffsets.empty()) {
            const std::string b = (outDir / "boundary").string();
            std::string text = io::readFileContents(b);
            for (std::size_t k = 0; k < slaveOffsets.size(); ++k) {
                const std::string key = "@@VELA_SLAVE_OFFSETS_" + std::to_string(k) + "@@";
                const auto at = text.find(key);
                if (at != std::string::npos)
                    text.replace(at, key.size(),
                                 solvers::offsetsText(slaveOffsets[k].second, wo.precision > 0 ? wo.precision : 6));
            }
            io::writeFileContents(b, text, false);
        }
        if (foundation) {
            // OpenFOAM 13's zone files; none for an empty list.
            const std::pair<std::vector<io::Zone>*, std::array<const char*, 3>> zl[] = {
                {&ox.cellZones, {"cellZones", "cellZoneList", "cellLabels"}},
                {&ox.faceZones, {"faceZones", "faceZoneList", "faceLabels"}},
                {&ox.pointZones, {"pointZones", "pointZoneList", "pointLabels"}}};
            for (const auto& [zs, n] : zl)
                if (!zs->empty()) io::writeZones(*zs, (outDir / n[0]).string(), n[1], n[2], wo, location, true);
        } else if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (!foundation && ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (!foundation && ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        // (OpenFOAM 13/14 leave polyMesh/sets as they are.)
        if (overwrite && !io::foundationDialect()) fs::remove_all(fs::path(pmDir) / "sets", ec);
        const fs::path fdir = root / timeName / regionPath;
        fs::create_directories(fdir, ec);
        for (auto& [name, f] : fields) {
            f.name = name;  // (read from <name>.orig)
            io::writeField((fdir / name).string(), f,
                           regionPath.empty() ? timeName : (fs::path(timeName) / regionPath).string(), wo);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createBaffles):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
