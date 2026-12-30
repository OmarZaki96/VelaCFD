// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// VelaCFD's own case set-up templates for `vela createZeroDirectory`, used
// when no OpenFOAM installation provides etc/caseDicts/
// createZeroDirectoryTemplates. They are built here from tables of the
// settings OpenFOAM's createZeroDirectory expects (the solvers it knows,
// the fields of each turbulence model, the condition types of each patch
// category and their options), so that the fields written are the ones an
// OpenFOAM installation gives. Key: the path below the template directory,
// such as "solvers/simpleFoam" or "boundaryConditions/fluid/wallOptions".
#include <initializer_list>
#include <map>
#include <string>
#include <utility>

#include "vela/utilities/create_zero_directory.hpp"

namespace vela::utilities {

namespace {

using Entries = std::initializer_list<std::pair<const char*, const char*>>;

// "name { type <t>; dimensions [<d>]; }" for each field.
std::string fieldList(std::initializer_list<std::pair<const char*, const char*>> fields) {
    std::string s;
    for (const auto& [name, typeAndDims] : fields) {
        const std::string td = typeAndDims;
        const std::size_t sp = td.find(' ');
        s += std::string(name) + " { type " + td.substr(0, sp) + "; dimensions [" + td.substr(sp + 1) + "]; }\n";
    }
    return s;
}

std::string block(const std::string& name, const std::string& body) { return name + "\n{\n" + body + "}\n"; }

// A patch-field entry: "<field> { type <type>; <extra entries> }". In the
// extra text, @ stands for the condition's value of the field.
std::string bc(const std::string& field, const std::string& type, const std::string& extra = "") {
    std::string e = extra;
    for (std::size_t p; (p = e.find('@')) != std::string::npos;) e.replace(p, 1, "${:VALUE." + field + "}");
    return field + " { type " + type + ";" + (e.empty() ? "" : " " + e) + " }\n";
}

std::string withValue(const std::string& field, const std::string& type) { return bc(field, type, "value @;"); }

std::string inletOutlet(const std::string& field) { return bc(field, "inletOutlet", "inletValue @; value @;"); }

std::string totalPressure(const std::string& field, const char* rho) {
    return bc(field, "totalPressure", std::string("U U; phi phi; rho ") + rho + "; psi none; gamma 1; p0 @; value @;");
}

std::string coupledT(bool v2412, const char* kappaMethod) {
    return bc("T",
              v2412 ? "compressible::turbulentTemperatureRadCoupledMixed"
                    : "compressible::turbulentTemperatureCoupledBaffleMixed",
              std::string("value @; Tnbr T; kappaMethod ") + kappaMethod + "; kappa none;");
}

std::string heatTransfer(bool v2412, const char* kappaMethod) {
    return block("heatTransfer", block("adiabatic", bc("T", "zeroGradient")) +
                                     block("fixedTemperature", withValue("T", "fixedValue")) +
                                     block("thermalCoupled", coupledT(v2412, kappaMethod)));
}

std::map<std::string, std::string> build(bool v2412) {
    std::map<std::string, std::string> t;

    // Solvers: type, regions, models and the fields each needs.
    const char* kin = "0 2 -2 0 0";
    const char* abs = "1 -1 -2 0 0";
    auto solver = [&](const char* name, const char* type, bool multi, bool turbulence, const char* pDims,
                      bool temperature, bool prgh) {
        std::string f = fieldList({{"U", "vector 0 1 -1 0 0"}});
        f += std::string("p { type scalar; dimensions [") + pDims + "]; }\n";
        if (prgh) f += std::string("p_rgh { type scalar; dimensions [") + abs + "]; }\n";
        if (temperature) f += fieldList({{"T", "scalar 0 0 0 1 0"}});
        std::string s = std::string("solverType ") + type + ";\nmultiRegion " + (multi ? "yes" : "no") + ";\n";
        s += block("fluidModels", turbulence ? "turbulenceModel turbulenceModel;\n" : "");
        s += block("fluidFields", f);
        if (multi)
            s += block("solidFields", std::string("p { type scalar; dimensions [") + abs + "]; }\n" +
                                          fieldList({{"T", "scalar 0 0 0 1 0"}}));
        t[std::string("solvers/") + name] = s;
    };
    solver("icoFoam", "incompressible", false, false, kin, false, false);
    solver("simpleFoam", "incompressible", false, true, kin, false, false);
    solver("pimpleFoam", "incompressible", false, true, kin, false, false);
    solver("pisoFoam", "incompressible", false, true, kin, false, false);
    solver("rhoPimpleFoam", "compressible", false, true, abs, true, false);
    solver("chtMultiRegionFoam", "buoyant", true, true, abs, true, true);

    // Turbulence models: their fields, and alphat for compressible cases.
    auto model = [&](const char* name, const char* second, const char* secondDims) {
        std::string fluid;
        if (second) {
            fluid = fieldList({{"k", "scalar 0 2 -2 0 0"}});
            fluid += std::string(second) + " { type scalar; dimensions [" + secondDims + "]; }\n";
            fluid += fieldList({{"nut", "scalar 0 2 -1 0 0"}});
        }
        t[std::string("models/turbulence/") + name] =
            block("fluidFields", fluid) + block("incompressibleFields", "") +
            block("compressibleFields", second ? fieldList({{"alphat", "scalar 1 -1 -1 0 0"}}) : "");
    };
    model("laminar", nullptr, nullptr);
    model("kEpsilon", "epsilon", "0 2 -3 0 0");
    model("kOmega", "omega", "0 0 -1 0 0");
    model("kOmegaSST", "omega", "0 0 -1 0 0");

    const std::string bcDir = "boundaryConditions/";
    t[bcDir + "boundaries"] = "fluid (inlet outlet wall);\nsolid (wall);\n";

    // Fluid patches, every solver type.
    t[bcDir + "fluid/inlet"] = block(
        "subSonic", withValue("nut", "calculated") + withValue("k", "fixedValue") + withValue("epsilon", "fixedValue") +
                        withValue("omega", "fixedValue") + "OPTIONS (flowSpecification);\n");
    t[bcDir + "fluid/inletOptions"] =
        block("flowSpecification",
              block("fixedPressure", withValue("U", "pressureInletVelocity") + withValue("p", "fixedValue")) +
                  block("fixedVelocity", withValue("U", "fixedValue") + bc("p", "zeroGradient")));
    t[bcDir + "fluid/outlet"] = block("subSonic", withValue("nut", "calculated") + "OPTIONS (returnFlow);\n");
    {
        const std::string turbulentInletOutlet = inletOutlet("k") + inletOutlet("epsilon") + inletOutlet("omega");
        t[bcDir + "fluid/outletOptions"] = block(
            "returnFlow",
            block("default",
                  withValue("p", "fixedValue") + withValue("U", "pressureInletOutletVelocity") + turbulentInletOutlet) +
                block("wall",
                      withValue("p", "fixedValue") + bc("U", "inletOutlet", "inletValue uniform (0 0 0); value @;") +
                          bc("k", "zeroGradient") + bc("epsilon", "zeroGradient") + bc("omega", "zeroGradient")) +
                block("atmosphere", totalPressure("p", "none") + withValue("U", "pressureInletOutletVelocity") +
                                        turbulentInletOutlet));
    }
    t[bcDir + "fluid/wall"] =
        block("noSlip", bc("p", "zeroGradient") + withValue("nut", "calculated") + "OPTIONS (wallFunction motion);\n") +
        block("slip", bc("U", "slip") + bc("p", "zeroGradient") + withValue("nut", "calculated") +
                          bc("k", "zeroGradient") + bc("epsilon", "zeroGradient") + bc("omega", "zeroGradient"));
    t[bcDir + "fluid/wallOptions"] =
        block("wallFunction",
              block("highReynolds", withValue("nut", "nutkWallFunction") + withValue("k", "kqRWallFunction") +
                                        withValue("epsilon", "epsilonWallFunction") +
                                        withValue("omega", "omegaWallFunction")) +
                  block("lowReynolds", bc("nut", "fixedValue", "value uniform 0;") +
                                           bc("k", "fixedValue", "value uniform 0;") +
                                           bc("epsilon", "fixedValue", "value uniform 1e-8;") +
                                           bc("omega", "fixedValue", "value uniform 1e-8;"))) +
        block("motion", block("stationary", bc("U", "fixedValue", "value uniform (0 0 0);")) +
                            block("moving", withValue("U", "fixedValue")) +
                            block("movingMesh", withValue("U", "movingWallVelocity")));

    // Incompressible additions.
    t[bcDir + "fluid/incompressible/inlet"] = block("subSonic", "");
    t[bcDir + "fluid/incompressible/inletOptions"] =
        block("flowSpecification",
              block("fixedTotalPressure", withValue("U", "pressureInletVelocity") + totalPressure("p", "none")) +
                  block("flowRate",
                        bc("U", "flowRateInletVelocity", "volumetricFlowRate ${:VALUE.volumetricFlowRate}; value @;") +
                            bc("p", "zeroGradient")));
    t[bcDir + "fluid/incompressible/outlet"] = block("subSonic", "");
    t[bcDir + "fluid/incompressible/wall"] = block("noSlip", "") + block("slip", "");
    t[bcDir + "fluid/incompressible/wallOptions"] =
        block("wallFunction", block("highReynolds", "") + block("lowReynolds", ""));

    // Compressible additions.
    const std::string thermalInlet =
        block("subSonic", withValue("T", "fixedValue") + withValue("alphat", "calculated"));
    t[bcDir + "fluid/compressible/inlet"] = thermalInlet;
    t[bcDir + "fluid/compressible/inletOptions"] =
        block("flowSpecification",
              block("fixedTotalPressure", withValue("U", "pressureInletVelocity") + totalPressure("p", "rho")) +
                  block("flowRate", bc("U", "flowRateInletVelocity", "massFlowRate ${:VALUE.massFlowRate}; value @;") +
                                        bc("p", "zeroGradient")));
    t[bcDir + "fluid/compressible/outlet"] = block("subSonic", inletOutlet("T") + bc("alphat", "zeroGradient"));
    t[bcDir + "fluid/compressible/outletOptions"] = block("returnFlow", block("atmosphere", totalPressure("p", "rho")));
    t[bcDir + "fluid/compressible/wall"] = block("noSlip", "OPTIONS (wallFunction motion heatTransfer);\n") +
                                           block("slip", bc("alphat", "zeroGradient") + "OPTIONS (heatTransfer);\n");
    t[bcDir + "fluid/compressible/wallOptions"] =
        block("wallFunction", block("highReynolds", withValue("alphat", "compressible::alphatWallFunction")) +
                                  block("lowReynolds", bc("alphat", "fixedValue", "value uniform 0;"))) +
        heatTransfer(v2412, "fluidThermo");

    // Buoyant additions (p is calculated from p_rgh).
    const std::string pCalc = withValue("p", "calculated");
    t[bcDir + "fluid/buoyant/inlet"] = thermalInlet;
    t[bcDir + "fluid/buoyant/inletOptions"] = block(
        "flowSpecification",
        block("fixedPressure", withValue("U", "pressureInletVelocity") + pCalc + withValue("p_rgh", "fixedValue")) +
            block("fixedVelocity", withValue("U", "fixedValue") + pCalc + withValue("p_rgh", "fixedFluxPressure")) +
            block("flowRate", bc("U", "flowRateInletVelocity", "massFlowRate ${:VALUE.massFlowRate}; value @;") +
                                  pCalc + withValue("p_rgh", "fixedFluxPressure")));
    t[bcDir + "fluid/buoyant/outlet"] = block("subSonic", inletOutlet("T") + pCalc + withValue("alphat", "calculated"));
    t[bcDir + "fluid/buoyant/outletOptions"] =
        block("returnFlow", block("default", pCalc + withValue("p_rgh", "fixedValue")) +
                                block("wall", pCalc + withValue("p_rgh", "fixedValue")) +
                                block("atmosphere", pCalc + totalPressure("p_rgh", "rho")));
    t[bcDir + "fluid/buoyant/wall"] = block("noSlip", pCalc + withValue("p_rgh", "fixedFluxPressure") +
                                                          "OPTIONS (wallFunction motion heatTransfer);\n") +
                                      block("slip", pCalc + withValue("p_rgh", "fixedFluxPressure") +
                                                        bc("alphat", "zeroGradient") + "OPTIONS (heatTransfer);\n");
    t[bcDir + "fluid/buoyant/wallOptions"] = block("wallFunction", "") + heatTransfer(v2412, "fluidThermo");

    // Solid regions.
    t[bcDir + "solid/wall"] = block("thermal", pCalc + "OPTIONS (heatTransfer);\n");
    t[bcDir + "solid/wallOptions"] = heatTransfer(v2412, "solidThermo");
    return t;
}

}  // namespace

const std::map<std::string, std::string>& builtinZeroDirectoryTemplates(bool v2412) {
    static const std::map<std::string, std::string> a = build(false), b = build(true);
    return v2412 ? b : a;
}

}  // namespace vela::utilities
