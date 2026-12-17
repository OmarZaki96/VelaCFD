// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela setAtmBoundaryLayer`: OpenFOAM 13's setAtmBoundaryLayer. The
// atmospheric boundary layer of system/setAtmBoundaryLayerDict (flowDir,
// zDir, Uref, Zref, z0, zGround, kappa 0.41, Cmu 0.09, optional Ulower /
// kLower / epsilonLower):
//   Ustar   = kappa Uref / ln((Zref + z0)/z0)
//   U       = flowDir Ustar/kappa ln(max(z - zGround + z0, z0)/z0)
//   k       = Ustar^2/sqrt(Cmu)
//   epsilon = Ustar^3/(kappa (z - zGround + z0))
// (z = zDir . x; with Ulower, U gains flowDir Ulower and k, epsilon take
// kLower, epsilonLower below the ground) is set in the cells of U and, when
// their files exist, k and epsilon (<field>.orig read when <field> is
// missing), and assigned to every patch: OpenFOAM 13 skips wall patches
// only by an isA<wallPolyPatch> test on the fvPatch, which never holds.
// The fields are written in OpenFOAM 13's form, patch type by patch type.
#include "vela/utilities/set_atm_boundary_layer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "setAtmBoundaryLayer";

[[noreturn]] void refuse(const std::string& msg) { io::refuse(kTool, msg); }

std::string kw(const std::string& k, int indent) {
    std::string s(static_cast<std::size_t>(indent), ' ');
    s += k;
    s += std::string(static_cast<std::size_t>(std::max<int>(1, 16 - static_cast<int>(k.size()))), ' ');
    return s;
}

// A Field entry as OpenFOAM 13 writes it (as setWaves): "uniform X;", short
// ASCII lists on one line, longer ones in the run-time list layout.
std::string valueText(const std::vector<double>& v, int nc, const char* vt, const io::WriteOptions& wo) {
    const std::size_t n = v.size() / static_cast<std::size_t>(nc);
    if (wo.binary || n == 0 || n > 10 || allSame(v, nc)) return geometricValueText(v, nc, vt, wo);
    std::string s = std::string("nonuniform List<") + vt + "> " + std::to_string(n) + "(";
    for (std::size_t i = 0; i < n; ++i) {
        const std::vector<double> one(v.begin() + static_cast<std::ptrdiff_t>(i * static_cast<std::size_t>(nc)),
                                      v.begin() + static_cast<std::ptrdiff_t>((i + 1) * static_cast<std::size_t>(nc)));
        const std::string u = entryText(one, nc, vt, wo);
        s += (i ? " " : "") + u.substr(u.find(' ') + 1);
    }
    return s + ");\n";
}

// A number or vector as a stream writes it ("uniform X" without "uniform").
std::string plain(const std::vector<double>& v, const io::WriteOptions& wo) {
    const std::string u = entryText(v, static_cast<int>(v.size()), v.size() == 1 ? "scalar" : "vector", wo);
    return u.substr(u.find(' ') + 1);
}

// The boundary layer of a dictionary at points z (zDir . x); fields z0 and
// zGround per point.
struct Atm {
    std::vector<double> flowDir, zDir;
    double kappa = 0.41, Cmu = 0.09, Uref = 0, Zref = 0;
    bool offset = false;
    double Ulower = 0, kLower = 0, epsilonLower = 0;
    std::vector<double> z0, zGround, Ustar;

    Atm(const io::Dictionary& d, std::size_t n, const std::string& where) {
        flowDir = d.get<std::vector<double>>("flowDir");
        zDir = d.get<std::vector<double>>("zDir");
        if (flowDir.size() != 3 || zDir.size() != 3) refuse(where + ": flowDir and zDir must be vectors");
        kappa = d.getOrDefault<double>("kappa", 0.41);
        Cmu = d.getOrDefault<double>("Cmu", 0.09);
        Uref = d.get<double>("Uref");
        Zref = d.get<double>("Zref");
        offset = d.found("Ulower");
        Ulower = d.getOrDefault<double>("Ulower", 0.0);
        kLower = d.getOrDefault<double>("kLower", 0.0);
        epsilonLower = d.getOrDefault<double>("epsilonLower", 0.0);
        z0 = io::readPatchEntry(d, "z0", 1, n);
        zGround = io::readPatchEntry(d, "zGround", 1, n);
        const double mf = std::sqrt(flowDir[0] * flowDir[0] + flowDir[1] * flowDir[1] + flowDir[2] * flowDir[2]);
        const double mz = std::sqrt(zDir[0] * zDir[0] + zDir[1] * zDir[1] + zDir[2] * zDir[2]);
        if (mf == 0 || mz == 0) refuse(where + ": magnitude of flowDir or zDir must be greater than zero");
        for (double& c : flowDir) c /= mf;
        for (double& c : zDir) c /= mz;
        Ustar.resize(n);
        for (std::size_t i = 0; i < n; ++i) Ustar[i] = kappa * Uref / std::log((Zref + z0[i]) / z0[i]);
    }
    double zOf(const Vec3& p) const {
        return zDir[0] * static_cast<double>(p.x) + zDir[1] * static_cast<double>(p.y) +
               zDir[2] * static_cast<double>(p.z);
    }
    std::vector<double> U(const std::vector<Vec3>& p) const {
        std::vector<double> out;
        out.reserve(3 * p.size());
        for (std::size_t i = 0; i < p.size(); ++i) {
            const double Un = (Ustar[i] / kappa) * std::log(std::max(zOf(p[i]) - zGround[i] + z0[i], z0[i]) / z0[i]);
            for (int c = 0; c < 3; ++c) {
                double u = flowDir[static_cast<std::size_t>(c)] * Un;
                if (offset) u += flowDir[static_cast<std::size_t>(c)] * Ulower;
                out.push_back(u);
            }
        }
        return out;
    }
    std::vector<double> k(const std::vector<Vec3>& p) const {
        std::vector<double> out(p.size());
        for (std::size_t i = 0; i < p.size(); ++i) {
            out[i] = (Ustar[i] * Ustar[i]) / std::sqrt(Cmu);
            if (offset) {
                const double z = zOf(p[i]) - zGround[i];
                out[i] = (z >= 0 ? 1.0 : 0.0) * out[i] + (z < 0 ? 1.0 : 0.0) * kLower;
            }
        }
        return out;
    }
    std::vector<double> epsilon(const std::vector<Vec3>& p) const {
        std::vector<double> out(p.size());
        for (std::size_t i = 0; i < p.size(); ++i) {
            out[i] = (Ustar[i] * Ustar[i] * Ustar[i]) / (kappa * (zOf(p[i]) - zGround[i] + z0[i]));
            if (offset) {
                const double z = zOf(p[i]) - zGround[i];
                out[i] = (z >= 0 ? 1.0 : 0.0) * out[i] + (z < 0 ? 1.0 : 0.0) * epsilonLower;
            }
        }
        return out;
    }
    // atmBoundaryLayer::write
    std::string text(const io::WriteOptions& wo) const {
        std::string s = kw("z0", 8) + valueText(z0, 1, "scalar", wo);
        s += kw("flowDir", 8) + plain(flowDir, wo) + ";\n";
        s += kw("zDir", 8) + plain(zDir, wo) + ";\n";
        s += kw("kappa", 8) + plain({kappa}, wo) + ";\n";
        s += kw("Cmu", 8) + plain({Cmu}, wo) + ";\n";
        s += kw("Uref", 8) + plain({Uref}, wo) + ";\n";
        s += kw("Zref", 8) + plain({Zref}, wo) + ";\n";
        if (offset) {
            s += kw("Ulower", 8) + plain({Ulower}, wo) + ";\n";
            s += kw("kLower", 8) + plain({kLower}, wo) + ";\n";
            s += kw("epsilonLower", 8) + plain({epsilonLower}, wo) + ";\n";
        }
        return s + kw("zGround", 8) + valueText(zGround, 1, "scalar", wo);
    }
};

bool atmType(const std::string& t) {
    return t == "atmBoundaryLayerInletVelocity" || t == "atmBoundaryLayerInletK" || t == "atmBoundaryLayerInletEpsilon";
}

// Patch types written without a value.
bool noValue(const std::string& t) {
    static const std::set<std::string> s = {"zeroGradient", "noSlip", "slip", "symmetryPlane",
                                            "symmetry",     "empty",  "wedge"};
    return s.count(t) > 0;
}

bool supported(const std::string& t, int nc) {
    static const std::set<std::string> common = {"calculated",    "zeroGradient", "fixedValue",
                                                 "symmetryPlane", "symmetry",     "empty",
                                                 "wedge",         "inletOutlet",  "slip"};
    if (common.count(t)) return true;
    if (nc == 3)
        return t == "atmBoundaryLayerInletVelocity" || t == "noSlip" || t == "freestreamVelocity" ||
               t == "flowRateInletVelocity";
    return t == "atmBoundaryLayerInletK" || t == "atmBoundaryLayerInletEpsilon" || t == "kqRWallFunction" ||
           t == "epsilonWallFunction" || t == "turbulentIntensityKineticEnergyInlet" ||
           t == "turbulentMixingLengthDissipationRateInlet";
}

// A constant Function1 entry in OpenFOAM 13's form.
std::string function1Text(const io::Dictionary& d, const std::string& key, const io::WriteOptions& wo,
                          const std::string& where) {
    const io::Entry* e = d.findEntry(key);
    if (!e || e->isDict()) refuse(where + "/" + key + ": only constant Function1 entries are supported");
    const io::TokenList& tk = e->stream();
    io::TokenList rest = tk;
    if (!tk.empty() && tk[0].isWord()) {
        if (tk[0].text != "constant") refuse(where + "/" + key + ": Function1 type " + tk[0].text + " (constant is)");
        rest.erase(rest.begin());
    }
    const std::vector<double> v = constantOf(rest, 1);
    if (v.empty()) refuse(where + "/" + key + ": cannot read its value");
    return kw(key, 8) + "\n        {\n" + kw("type", 12) + "constant;\n" + kw("value", 12) + plain(v, wo) +
           ";\n        }\n";
}

std::string word(const io::Dictionary& d, const std::string& key, const std::string& def) {
    return d.getOrDefault<std::string>(key, def);
}

// The patch entry as OpenFOAM 13 writes it, `value` the patch values.
std::string patchText(const io::PatchFieldData& pd, const std::vector<double>& value, int nc, std::size_t size,
                      const io::WriteOptions& wo, const std::string& where) {
    const std::string& t = pd.type;
    const io::Dictionary& d = pd.dict;
    const char* vt = nc == 1 ? "scalar" : "vector";
    std::string s = kw("type", 8) + t + ";\n";
    if (atmType(t)) s += Atm(d, size, where).text(wo);
    if (t == "inletOutlet") {
        const std::string phi = word(d, "phi", "phi");
        if (phi != "phi") s += kw("phi", 8) + phi + ";\n";
        s += kw("inletValue", 8) + valueText(io::readPatchEntry(d, "inletValue", nc, size), nc, vt, wo);
    } else if (t == "freestreamVelocity") {
        s += kw("freestreamValue", 8) + valueText(io::readPatchEntry(d, "freestreamValue", nc, size), nc, vt, wo);
    } else if (t == "flowRateInletVelocity") {
        if (!d.found("meanVelocity") && !d.found("volumetricFlowRate"))
            refuse(where + ": flowRateInletVelocity without meanVelocity or volumetricFlowRate");
        if (d.found("profile") || d.found("alpha")) refuse(where + ": flowRateInletVelocity profile/alpha");
        s += function1Text(d, d.found("meanVelocity") ? "meanVelocity" : "volumetricFlowRate", wo, where);
    } else if (t == "turbulentIntensityKineticEnergyInlet") {
        s += kw("intensity", 8) + plain({d.get<double>("intensity")}, wo) + ";\n";
        if (word(d, "U", "U") != "U") s += kw("U", 8) + word(d, "U", "U") + ";\n";
        if (word(d, "phi", "phi") != "phi") s += kw("phi", 8) + word(d, "phi", "phi") + ";\n";
    } else if (t == "turbulentMixingLengthDissipationRateInlet") {
        s += kw("mixingLength", 8) + plain({d.get<double>("mixingLength")}, wo) + ";\n";
        s += kw("phi", 8) + word(d, "phi", "phi") + ";\n";
        s += kw("k", 8) + word(d, "k", "k") + ";\n";
    }
    if (!noValue(t)) s += kw("value", 8) + valueText(value, nc, vt, wo);
    return s;
}

}  // namespace

int runSetAtmBoundaryLayer(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictArg, region;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictArg = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-noFunctionObjects") {
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela setAtmBoundaryLayer [-case <dir>] [-dict <file>] [-region <name>]\n"
                             "Set U, k and epsilon to an atmospheric boundary layer, as OpenFOAM 13's\n"
                             "setAtmBoundaryLayer does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                refuse(s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela setAtmBoundaryLayer -help)");
            }
        }
        io::setFoundationDialect(true);
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const StartTime start = startTimeOf(control, caseDir);
        std::cout << "Create time\n\n";
        std::cout << "Create mesh" << (region.empty() ? std::string() : " " + region) << " for time = " << start.name
                  << "\n\n";
        const std::string pmDir = io::meshInstanceDir(caseDir, region, start.name);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const io::PatchInfo& pi : extras.patches)
            if (pi.type == "processor" || pi.type == "processorCyclic" || pi.type.find("yclic") != std::string::npos ||
                pi.type.rfind("nonConformal", 0) == 0 || pi.type.rfind("mapped", 0) == 0)
                refuse("patch " + pi.name + " of type " + pi.type + " (coupled patches are not supported yet)");

        io::ParseOptions popts;
        popts.caseDir = caseDir;
        fs::path dictPath = root / "system" / region / "setAtmBoundaryLayerDict";
        std::string shown = "setAtmBoundaryLayerDict";
        if (!dictArg.empty()) {
            dictPath = fs::path(dictArg).is_absolute() ? fs::path(dictArg) : root / dictArg;
            shown = dictArg;
        }
        const io::Dictionary dict = io::readDictionary(dictPath.string(), popts);
        std::cout << "Reading \"" << shown << "\"\n\n";
        const std::string UName = dict.getOrDefault<std::string>("U", "U");
        const std::string kName = dict.getOrDefault<std::string>("k", "k");
        const std::string epsName = dict.getOrDefault<std::string>("epsilon", "epsilon");

        std::cout << "Time = " << start.name << "s\n\n";
        const fs::path tdir = root / start.name / region;
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        auto fileOf = [&](const std::string& name) {
            fs::path p = tdir / name;
            if (!io::fileExists(p.string())) p = tdir / (name + ".orig");
            return io::fileExists(p.string()) ? p : fs::path();
        };
        bool warned = false;
        auto readOne = [&](const std::string& name, const fs::path& p, const char* cls) {
            if (!warned) {
                patchGroupWarnings(extras.patches);
                warned = true;
            }
            io::FieldData f = io::readField(p.string(), &extras.patches, &sizes, mesh.nCells, popts);
            f.name = name;
            if (f.className != cls) refuse(name + " is not a " + cls);
            for (const io::PatchFieldData& pd : f.patches) {
                if (!supported(pd.type, f.nComponents))
                    refuse(name + " patch " + pd.name + ": type " + pd.type + " is not supported yet");
                if (pd.dict.found("patchType") || pd.dict.found("libs"))
                    refuse(name + " patch " + pd.name + ": patchType/libs entries are not supported yet");
            }
            return f;
        };
        const fs::path Up = fileOf(UName);
        if (Up.empty()) refuse("cannot find field " + UName + " in " + start.name);
        const io::FieldData U = readOne(UName, Up, "volVectorField");
        std::vector<io::FieldData> scalars;
        std::vector<int> which;  // 1 k, 2 epsilon
        const std::array<std::pair<std::string, int>, 2> kEps = {{{kName, 1}, {epsName, 2}}};
        for (const auto& [name, w] : kEps) {
            const fs::path p = fileOf(name);
            if (p.empty()) continue;
            scalars.push_back(readOne(name, p, "volScalarField"));
            which.push_back(w);
        }

        const MeshGeometry geo = computeGeometry(mesh);
        const std::vector<Vec3> cc(geo.cellCentres.begin(), geo.cellCentres.begin() + mesh.nCells);
        const Atm atm(dict, cc.size(), "setAtmBoundaryLayerDict");
        auto evaluate = [](const Atm& a, int w, const std::vector<Vec3>& p) {
            return w == 0 ? a.U(p) : w == 1 ? a.k(p) : a.epsilon(p);
        };

        auto writeOne = [&](const io::FieldData& f, int w) {
            const int nc = f.nComponents;
            const char* vt = nc == 1 ? "scalar" : "vector";
            const std::string dims = f.dimensions.dimensionless() ? "[]" : f.dimensions.toString();
            const std::string location = region.empty() ? start.name : (fs::path(start.name) / region).string();
            std::string s = geometricFieldHeader(f.className.c_str(), location, f.name, dims.c_str(), wo);
            s.pop_back();
            s += "internalField   " + valueText(evaluate(atm, w, cc), nc, vt, wo) + "\n";
            s += "boundaryField\n{\n";
            for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                const io::PatchFieldData& pd = f.patches[q];
                const Patch& pp = mesh.patches[q];
                const std::string where = f.name + "/boundaryField/" + pd.name;
                std::vector<Vec3> fc;
                for (label i = 0; i < pp.size; ++i)
                    fc.push_back(geo.faceCentres[static_cast<std::size_t>(pp.start + i)]);
                const Atm ap(dict, fc.size(), "setAtmBoundaryLayerDict");
                s += "    " + pd.name + "\n    {\n" +
                     patchText(pd, evaluate(ap, w, fc), nc, static_cast<std::size_t>(pp.size), wo, where) + "    }\n";
            }
            s += "}\n" + io::fileFooter();
            io::writeFileContents((tdir / f.name).string(), s, wo.compress);
            std::cout << "Writing " << f.name << "\n\n";
        };
        writeOne(U, 0);
        for (std::size_t i = 0; i < scalars.size(); ++i) writeOne(scalars[i], which[i]);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela setAtmBoundaryLayer):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
