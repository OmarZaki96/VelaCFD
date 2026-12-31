// Built-in OpenFOAM 13 configuration files, for runs without an OpenFOAM
// install: what #includeFunc, #includeModel, #includeConstraint and
// #includeEtc find in an OpenFOAM 13 etc/caseDicts directory.
//
// The texts are VelaCFD's own. Each is assembled from a short description
// (function object type, library, the arguments a call fills in, and the
// execute/write controls OpenFOAM 13 sets by default), with every nested
// configuration already expanded, so no built-in needs another file.
// Placeholders are written "<name>", as the expansion in parser.cpp expects.

#include "vela/io/foundation_configs.hpp"

#include <map>
#include <string>

namespace vela::io {

namespace {

std::string libs(const char* lib) { return std::string("libs (\"") + lib + ".so\");\n"; }

// Controls shared by most field function objects: computed and written at
// write times.
const std::string atWriteTime = "executeControl writeTime;\nwriteControl writeTime;\n";
// Written every time step.
const std::string everyStep = "writeControl timeStep;\nwriteInterval 1;\n";

std::string object(const char* type, const char* lib, const std::string& body = {},
                   const std::string& controls = atWriteTime) {
    return std::string("type ") + type + ";\n" + libs(lib) + body + controls;
}

// Field function objects that act on one named field.
std::string onField(const char* type) { return object(type, "libfieldFunctionObjects", "field <fieldName>;\n"); }

// Function objects of the velocity (or flux) with that field as default.
std::string ofDefault(const char* type, const char* key, const char* value) {
    return object(type, "libfieldFunctionObjects", std::string(key) + " " + value + ";\nfield $" + key + ";\n");
}

// sets along a line between two points.
std::string graph(const char* setType, bool withPoints) {
    std::string s = "start <point>;\nend <point>;\n";
    if (withPoints) s += "nPoints <number>;\n";
    s += "fields (<fieldNames>);\naxis distance;\n";
    s += "type sets;\n" + libs("libsampling") + "writeControl writeTime;\ninterpolationScheme cellPoint;\n" +
         "setFormat raw;\n";
    s += std::string("sets\n{\n    line\n    {\n        type ") + setType +
         ";\n        axis $axis;\n        start $start;\n        end $end;\n";
    if (withPoints) s += "        nPoints $nPoints;\n";
    return s + "    }\n}\n";
}

// The surfaces function object around one surface definition.
std::string surfaces(const std::string& args, const std::string& surface) {
    return args + "type surfaces;\n" + libs("libsampling") +
           "writeControl writeTime;\nsurfaceFormat vtk;\ninterpolationScheme cellPoint;\nsurfaces\n{\n" + surface +
           "}\n";
}

// streamlines seeded by one sample set.
std::string streamlines(const std::string& args, const std::string& seeds) {
    return args + "direction both;\ntype streamlines;\n" + libs("libfieldFunctionObjects") + atWriteTime +
           "setFormat vtk;\nlifeTime 10000;\nnSubCycle 5;\ncloudName particleTracks;\nseedSampleSet\n{\n" + seeds +
           "}\n";
}

const std::string surfaceValue =
    "type surfaceFieldValue;\n" + libs("libfieldFunctionObjects") + everyStep + "writeFields false;\n";
const std::string volValue =
    "type volFieldValue;\n" + libs("libfieldFunctionObjects") + everyStep + "writeFields false;\ncellZone all;\n";

std::string volOperation(const char* op) { return volValue + "operation " + op + ";\nfields (<fieldNames>);\n"; }

const std::string forces = "type forces;\n" + libs("libforces") + everyStep;
const std::string forceCoeffs = "type forceCoeffs;\n" + libs("libforces") + everyStep;
const std::string coeffArgs =
    "magUInf <magUInf>;\nlRef <lRef>;\nAref <Aref>;\nCofR <CofR>;\nliftDir <liftDir>;\n"
    "dragDir <dragDir>;\npitchAxis <pitchAxis>;\n";

const std::string scalarTransportArgs =
    "field <fieldName>;\nschemesField $field;\ndiffusivity viscosity;\nalphal 1;\nalphat 1;\nwriteControl writeTime;\n";

// TDAC chemistry settings (reduction by DAC, tabulation by ISAT); the flame
// variant keeps a larger, longer-lived table.
std::string tdac(int maxLeafs, int lifeTime, int maxGrowth, int checkInterval) {
    return "reduction\n{\n    log on;\n    tolerance 1e-4;\n    method DAC;\n    initialSet (CO CH4 HO2);\n"
           "    automaticSIS off;\n    fuelSpecies ((CH4 1));\n}\n"
           "tabulation\n{\n    log on;\n    printProportion off;\n    tolerance 3e-3;\n    method ISAT;\n"
           "    scaleFactor\n    {\n        otherSpecies 1;\n        Temperature 10000;\n        Pressure 1e15;\n"
           "        deltaT 1;\n    }\n    maxNLeafs " +
           std::to_string(maxLeafs) + ";\n    chPMaxLifeTime " + std::to_string(lifeTime) + ";\n    maxGrowth " +
           std::to_string(maxGrowth) + ";\n    checkEntireTreeInterval " + std::to_string(checkInterval) +
           ";\n    maxDepthFactor 2;\n    minBalanceThreshold 30;\n    MRURetrieve false;\n    maxMRUSize 0;\n"
           "    growPoints true;\n    maxNumNewDim 10;\n}\n";
}

const std::map<std::string, std::string>& functionTable() {
    static const std::map<std::string, std::string> t = [] {
        std::map<std::string, std::string> m;
        // fields
        for (const char* f : {"mag", "components", "reconstruct", "tr"}) m[f] = onField(f);
        m["specieFlux"] = object("specieFlux", "libfieldFunctionObjects", "field <specieName>;\n");
        for (const char* f : {"MachNo", "Q", "enstrophy"}) m[f] = ofDefault(f, "U", "U");
        m["streamFunction"] = ofDefault("streamFunction", "phi", "phi");
        // Field operations that OpenFOAM 13 and 14 run at write time on one field, a default
        // field, or a list of fields.
        for (const char* f : {"grad", "ddt", "div", "magSqr", "log", "surfaceInterpolate"}) m[f] = onField(f);
        for (const char* f : {"CourantNo", "PecletNo"}) m[f] = ofDefault(f, "phi", "phi");
        for (const char* f : {"Lambda2", "vorticity", "flowType"}) m[f] = ofDefault(f, "U", "U");
        for (const char* f : {"writeCellCentres", "writeCellVolumes"}) m[f] = object(f, "libfieldFunctionObjects");
        for (const char* f : {"add", "subtract", "divide", "turbulenceFields"})
            m[f] = object(f, "libfieldFunctionObjects", "fields (<fieldNames>);\n");
        m["scale"] = object("scale", "libfieldFunctionObjects", "field <fieldName>;\nscale <value>;\n");
        // pressure: static or total, kinematic ones scaled by rhoInf.
        m["staticPressureIncompressible"] = object("pressure", "libfieldFunctionObjects",
                                                   "rhoInf <rhoInf>;\nrho rhoInf;\ncalcTotal no;\ncalcCoeff no;\n");
        m["totalPressureIncompressible"] =
            object("pressure", "libfieldFunctionObjects",
                   "rhoInf <rhoInf>;\nrho rhoInf;\npRef 0;\ncalcTotal yes;\ncalcCoeff no;\n");
        m["totalPressureCompressible"] =
            object("pressure", "libfieldFunctionObjects", "pRef 0;\ncalcTotal yes;\ncalcCoeff no;\n");
        for (const char* f : {"wallHeatFlux", "wallShearStress", "yPlus"}) m[f] = object(f, "libfieldFunctionObjects");
        m["age"] = object("age", "libfieldFunctionObjects",
                          "phi phi;\nrho rho;\nnCorr 5;\nschemesField age;\ndiffusion false;\ntolerance 1e-5;\n");
        m["power"] = object("power", "libfieldFunctionObjects", {}, atWriteTime + "log true;\nfactor 1e9;\n");
        m["massFractions"] = object("massFractions", "libmulticomponentThermophysicalModels");
        m["fieldAverage"] = "type fieldAverage;\n" + libs("libfieldFunctionObjects") +
                            "writeControl writeTime;\nmean yes;\nprime2Mean no;\nfields (<fieldNames>);\n";
        m["multiply"] = object("multiply", "libfieldFunctionObjects", "fields (<fieldNames>);\n");
        m["uniform"] = object("uniform", "libfieldFunctionObjects",
                              "fieldType <fieldType>;\nfield <fieldName>;\ndimensions <dimensions>;\nvalue <value>;\n");
        // combustion and control
        m["Qdot"] = object("Qdot", "libcombustionModels");
        m["bXiProgress"] = object("bXiProgress", "libfieldFunctionObjects", {}, {});
        m["bXiQdot"] = "type bXiQdot;\n" + atWriteTime;  // OpenFOAM 14 (XiFluid module)
        m["adjustTimeStepToChemistry"] = object("adjustTimeStepToChemistry", "libchemistryModel", {}, {});
        m["removeObjects"] = object("removeObjects", "libutilityFunctionObjects", "objects (<objectNames>);\n", {});
        m["writeObjects"] = object("writeObjects", "libutilityFunctionObjects", "objects (<objectNames>);\n",
                                   "writeControl writeTime;\n");
        m["stopAtTimeStep"] =
            object("stopAtTimeStep", "libutilityFunctionObjects", "minDeltaT <minDeltaT>;\naction writeNow;\n", {});
        m["time"] = object("time", "libutilityFunctionObjects", {}, everyStep + "perTimeStep no;\n");
        m["timeStep"] = object("timeStep", "libutilityFunctionObjects", {}, everyStep);
        m["checkMesh"] =
            object("checkMesh", "libutilityFunctionObjects", {}, "executeControl timeStep;\nexecuteInterval 1;\n");
        m["multiValveEngineState"] =
            object("multiValveEngineState", "libfvMeshMoversMultiValveEngine", {}, everyStep + "log true;\n");
        m["residuals"] =
            "type residuals;\n" + libs("libutilityFunctionObjects") + everyStep + "fields (<fieldNames>);\n";
        m["internalProbes"] = "points (<points>);\nfields (<fieldNames>);\nordered no;\ntype sets;\n" +
                              libs("libsampling") + atWriteTime + "interpolationScheme cellPoint;\nsetFormat raw;\n" +
                              "sets\n{\n    points\n    {\n        type points;\n        ordered $ordered;\n" +
                              "        points $points;\n    }\n}\n";
        m["probes"] = "points (<points>);\nfields (<fieldNames>);\ntype probes;\n" + libs("libsampling") + everyStep +
                      "probeLocations $points;\n";
        // forces
        m["forcesIncompressible"] =
            forces + "rho rhoInf;\npatches (<patchNames>);\nrhoInf <rhoInf>;\nCofR <CofR>;\npitchAxis <pitchAxis>;\n";
        m["forceCoeffsIncompressible"] = forceCoeffs + "rho rhoInf;\nrhoInf 1;\npatches (<patchNames>);\n" + coeffArgs;
        m["forceCoeffsCompressible"] = forceCoeffs + "patches (<patchNames>);\nmagUInf <magUInf>;\nrhoInf <rhoInf>;\n" +
                                       coeffArgs.substr(coeffArgs.find("lRef"));
        // graphs
        m["graphCell"] = graph("lineCell", false);
        m["graphCellFace"] = graph("lineCellFace", false);
        m["graphUniform"] = graph("lineUniform", true);
        m["graphLayerAverage"] =
            "patches (<patchNames>);\nzones ();\naxis distance;\nsymmetric false;\nfields (<fieldsNames>);\n"
            "type layerAverage;\n" +
            libs("libfieldFunctionObjects") + "writeControl writeTime;\nwriteInterval 1;\nsetFormat raw;\n";
        m["graphPatchCutLayerAverage"] =
            "patch <patchName>;\ndirection <direction>;\nnPoints <nPoints>;\ninterpolate no;\naxis default;\n"
            "fields (<fieldNames>);\ntype patchCutLayerAverage;\n" +
            libs("libfieldFunctionObjects") + "writeControl writeTime;\nwriteInterval 1;\nsetFormat raw;\n";
        m["graphCutLayerAverage"] =
            "cellZone all;\ndirection <direction>;\nnPoints <nPoints>;\ninterpolate no;\naxis default;\n"
            "fields (<fieldNames>);\ntype cutLayerAverage;\n" +
            libs("libfieldFunctionObjects") + "writeControl writeTime;\nwriteInterval 1;\nsetFormat raw;\n";
        // surfaces and streamlines
        m["cutPlaneSurface"] =
            surfaces("point <point>;\nnormal <normal>;\nfields (<fieldNames>);\ninterpolate true;\n",
                     "    cutPlane\n    {\n        type cutPlane;\n        interpolate $interpolate;\n"
                     "        planeType pointAndNormal;\n        point $point;\n        normal $normal;\n    }\n");
        m["isoSurface"] =
            surfaces("isoField <isoFieldName>;\nisoValue <isoValue>;\nfields (<fieldNames>);\ninterpolate true;\n",
                     "    isoSurface\n    {\n        type isoSurface;\n        interpolate $interpolate;\n"
                     "        isoField $isoField;\n        isoValue $isoValue;\n    }\n");
        m["patchSurface"] = surfaces("patch <patchName>;\nfields (<fieldNames>);\ninterpolate true;\n",
                                     "    patch\n    {\n        type patch;\n        interpolate $interpolate;\n"
                                     "        patches ($patch);\n    }\n");
        m["streamlinesLine"] =
            streamlines("start <point>;\nend <point>;\nnPoints <nPoints>;\nfields (<fieldNames>);\n",
                        "    type lineUniform;\n    start $start;\n    end $end;\n    nPoints $nPoints;\n");
        m["streamlinesPatch"] = streamlines("patch <patch>;\nnPoints <nPoints>;\nfields (<fieldNames>);\n",
                                            "    type boundaryRandom;\n    patches ($patch);\n    nPoints $nPoints;\n");
        m["streamlinesSphere"] =
            streamlines("centre <centre>;\nradius <radius>;\nnPoints <nPoints>;\nfields (<fieldNames>);\n",
                        "    type sphereRandom;\n    centre $centre;\n    radius $radius;\n    nPoints $nPoints;\n");
        // surface and volume values
        m["patchAverage"] = "patch <patchName>;\nfields (<fieldNames>);\noperation areaAverage;\n" + surfaceValue;
        m["patchIntegrate"] = "patch <patchName>;\nfields (<fieldNames>);\noperation areaIntegrate;\n" + surfaceValue;
        m["patchFlowRate"] = "patch <patchName>;\nfields (phi);\noperation sum;\n" + surfaceValue;
        m["faceZoneAverage"] = "faceZone <faceZoneName>;\nfields (<fieldNames>);\noperation areaAverage;\n" + surfaceValue;
        m["faceZoneFlowRate"] = "faceZone <faceZoneName>;\nfields (phi);\noperation orientedSum;\n" + surfaceValue;
        m["cellMax"] = volOperation("max");
        m["cellMaxMag"] = volOperation("maxMag");
        m["cellMin"] = volOperation("min");
        m["cellMinMag"] = volOperation("minMag");
        m["volAverage"] = volOperation("volAverage");
        m["volIntegrate"] = volOperation("volIntegrate");
        // solvers
        m["scalarTransport"] = "type scalarTransport;\n" + libs("libsolverFunctionObjects") + scalarTransportArgs;
        m["phaseScalarTransport"] = "type phaseScalarTransport;\n" + libs("libsolverFunctionObjects") +
                                    "field <fieldName>;\nschemesField $field;\np p;\ndiffusivity viscosity;\n"
                                    "alphal 1;\nalphat 1;\nwriteControl writeTime;\n";
        // multiphase
        m["phaseForces"] = object("phaseForces", "libmultiphaseEulerFunctionObjects", "phase <phaseName>;\n");
        m["phaseMap"] = object("phaseMap", "libmultiphaseEulerFunctionObjects", {}, "writeControl writeTime;\n");
        m["wallBoilingProperty"] = object("wallBoilingProperty", "libmultiphaseEulerFunctionObjects",
                                          "field <fieldName>;\n", "writeControl writeTime;\n");
        m["populationBalanceSizeDistribution"] =
            object("populationBalanceSizeDistribution", "libmultiphaseEulerFunctionObjects",
                   "populationBalance <populationBalance>;\nfunctionType <function>;\ncoordinateType <coordinate>;\n"
                   "allCoordinates false;\nnormalise false;\nlogTransform false;\nweightType numberConcentration;\n"
                   "cellZone all;\nsetFormat raw;\n",
                   "writeControl writeTime;\n");
        return m;
    }();
    return t;
}

const std::map<std::string, std::string>& etcTable() {
    static const std::map<std::string, std::string> t = [] {
        std::map<std::string, std::string> m;
        const std::string f = "caseDicts/functions/";
        // The pieces a case's own function file can #includeEtc. They use
        // the case file's entries ($start, $patch, ...).
        m[f + "forces/forces.cfg"] = forces;
        m[f + "forces/forcesIncompressible.cfg"] = forces + "rho rhoInf;\n";
        m[f + "forces/forceCoeffs.cfg"] = forceCoeffs;
        m[f + "forces/forceCoeffsIncompressible.cfg"] = forceCoeffs + "rho rhoInf;\nrhoInf 1;\n";
        m[f + "numerical/residuals.cfg"] = "type residuals;\n" + libs("libutilityFunctionObjects") + everyStep;
        m[f + "probes/probes.cfg"] = "type probes;\n" + libs("libsampling") + everyStep + "probeLocations $points;\n";
        for (const auto& [name, set] : {std::pair<const char*, const char*>{"graphCell", "lineCell"},
                                        {"graphCellFace", "lineCellFace"},
                                        {"graphUniform", "lineUniform"}}) {
            // graph() minus the arguments a case supplies itself.
            std::string g = graph(set, std::string(set) == "lineUniform");
            g = g.substr(g.find("type sets;"));
            m[f + "graphs/" + name + ".cfg"] = g;
            if (std::string(name) == "graphCell") m["caseDicts/postProcessing/graphs/graphCell.cfg"] = g;
        }
        m[f + "graphs/graph.cfg"] = "type sets;\n" + libs("libsampling") +
                                    "writeControl writeTime;\ninterpolationScheme cellPoint;\nsetFormat raw;\n";
        const auto cfgOf = [&](const std::string& fn, const char* from) {
            // A function's text from the given entry on: what its .cfg adds
            // to the entries the call (or the case's file) sets.
            const std::string& t = functionTable().at(fn);
            return t.substr(t.find(from));
        };
        m[f + "graphs/graphCutLayerAverage.cfg"] = cfgOf("graphCutLayerAverage", "type ");
        m[f + "graphs/graphLayerAverage.cfg"] = cfgOf("graphLayerAverage", "type ");
        m[f + "graphs/graphPatchCutLayerAverage.cfg"] = cfgOf("graphPatchCutLayerAverage", "type ");
        m[f + "solvers/phaseScalarTransport.cfg"] = "type phaseScalarTransport;\n" + libs("libsolverFunctionObjects");
        m[f + "streamlines/streamlines.cfg"] = streamlines({}, {}).substr(std::string("direction both;\n").size());
        m[f + "streamlines/streamlines.cfg"].erase(m[f + "streamlines/streamlines.cfg"].find("seedSampleSet"));
        for (const char* sl : {"streamlinesLine", "streamlinesPatch", "streamlinesSphere"})
            m[f + "streamlines/" + sl + ".cfg"] = cfgOf(sl, "type ");
        m[f + "surface/surface.cfg"] = surfaces({}, {}).substr(0, surfaces({}, {}).find("surfaces\n{"));
        for (const char* sf : {"cutPlaneSurface", "isoSurface", "patchSurface"})
            m[f + "surface/" + sf + ".cfg"] = cfgOf(sf, "type ");
        for (const auto& [fn, op] : {std::pair<const char*, const char*>{"cellMax", "max"},
                                     {"cellMaxMag", "maxMag"},
                                     {"cellMin", "min"},
                                     {"cellMinMag", "minMag"},
                                     {"volAverage", "volAverage"},
                                     {"volIntegrate", "volIntegrate"}})
            m[f + "volFieldValue/" + fn + ".cfg"] = volValue + "operation " + op + ";\n";
        m[f + "surfaceFieldValue/surfaceValue.cfg"] = surfaceValue;
        m[f + "surfaceFieldValue/patchValue.cfg"] = surfaceValue;
        m[f + "surfaceFieldValue/faceZoneValue.cfg"] = surfaceValue;
        m[f + "volFieldValue/volValue.cfg"] = volValue;
        m[f + "solvers/scalarTransport.cfg"] = "type scalarTransport;\n" + libs("libsolverFunctionObjects");
        m["caseDicts/postProcessing/solvers/scalarTransport.cfg"] = m[f + "solvers/scalarTransport.cfg"];
        m["caseDicts/solvers/chemistry/TDAC/chemistryProperties.cfg"] = tdac(2000, 100, 10, 5);
        m["caseDicts/solvers/chemistry/TDAC/chemistryPropertiesFlame.cfg"] = tdac(5000, 1000, 100, 500);
        m["caseDicts/surface/surfaceFeaturesDict.cfg"] =
            "includedAngle 150;\nsubsetFeatures { nonManifoldEdges yes; openEdges yes; }\n"
            "trimFeatures { minElem 0; minLen 0; }\nwriteObj yes;\n";
        return m;
    }();
    return t;
}

const std::map<std::string, std::string>& modelTable() {
    static const std::map<std::string, std::string> t = [] {
        std::map<std::string, std::string> m;
        m["clouds"] = "type clouds;\n" + libs("liblagrangianParcel");
        for (const char* c : {"parcelCloud", "particleCloud", "kinematicParcelCloud", "kinematicParticleCloud"})
            m[c] = std::string("type ") + c + ";\n" + libs("libLagrangianCloud") +
                   "executeControl timeStep;\nwriteControl writeTime;\n";
        return m;
    }();
    return t;
}

const std::map<std::string, std::string>& constraintTable() {
    // Bracketed values are the defaults a call usually replaces.
    static const std::map<std::string, std::string> t = {
        {"limitTemperature", "type limitTemperature;\ncellZone all;\nmin <200>;\nmax <6000>;\n"},
        {"limitPressure", "type limitPressure;\ncellZone all;\nminFactor <0.1>;\nmaxFactor <1.5>;\n"},
        {"limitLowPressure", "type limitPressure;\ncellZone all;\nmin <1e4>;\n"},
    };
    return t;
}

const char* lookup(const std::map<std::string, std::string>& t, const std::string& name) {
    const auto it = t.find(name);
    return it == t.end() ? nullptr : it->second.c_str();
}

}  // namespace

const char* foundationFunctionConfig(const std::string& name) { return lookup(functionTable(), name); }
const char* foundationModelConfig(const std::string& name) { return lookup(modelTable(), name); }
const char* foundationConstraintConfig(const std::string& name) { return lookup(constraintTable(), name); }
const char* foundationEtcConfig(const std::string& path) { return lookup(etcTable(), path); }

}  // namespace vela::io
