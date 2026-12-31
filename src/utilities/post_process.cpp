// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela postProcess`: runs the function objects named with -func / -funcs on
// the fields of existing time directories, as OpenFOAM v1912's postProcess
// does (written from its documented options and observed output):
//
//   - a -func name is looked up as system/<name> first (the dictionary
//     <name> inside it, else the whole file), else as one of VelaCFD's
//     built-in function configurations;
//   - only the fields the functions ask for are read at each time: their
//     arguments, else the dictionary's `field`, else its `fields` entry;
//   - every selected time executes and writes every function object.
//
// The function objects run on a host that holds the fields read from the
// time directory and nothing else: objects that need a solver's models
// (turbulence, transport, linear solvers) are refused.

#include "vela/utilities/post_process.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "cell_decomposer.hpp"
#include "field_files.hpp"
#include "time_selector.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/io/case.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "postProcess";

// One -func argument split as OpenFOAM's readFunctionObject does: the name
// before the first '(', then the comma-separated arguments of the outer
// parentheses ("name=value" ones are named).
struct FuncCall {
    std::string spec;  // as given
    std::string name;
    std::vector<std::string> args;
    std::vector<std::pair<std::string, std::string>> named;
};

std::string stripSpace(const std::string& s) {
    std::string out;
    for (char c : s)
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'') out += c;
    return out;
}

std::string trimSpace(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\n");
    if (b == std::string::npos) return "";
    const auto e = s.find_last_not_of(" \t\n");
    return s.substr(b, e - b + 1);
}

FuncCall parseFunc(const std::string& spec) {
    FuncCall f;
    f.spec = stripSpace(spec);
    // Arguments keep their inner spaces ("start=(0 0 0)").
    std::string s;
    for (char c : spec)
        if (c != '"' && c != '\'') s += c;
    s = trimSpace(s);
    f.name = s;
    int level = 0;
    std::size_t start = 0;
    bool named = false;
    std::string argName;
    for (std::size_t i = 0; i < s.size(); ++i) {
        const char c = s[i];
        if (c == '(') {
            if (level == 0) {
                f.name = stripSpace(s.substr(start, i - start));
                start = i + 1;
            }
            ++level;
        } else if (c == ',' || c == ')') {
            if (level == 1) {
                const std::string item = trimSpace(s.substr(start, i - start));
                if (named) {
                    f.named.emplace_back(argName, item);
                    named = false;
                } else {
                    f.args.push_back(item);
                }
                start = i + 1;
            }
            if (c == ')') {
                if (level == 1) break;
                --level;
            }
        } else if (c == '=' && level == 1) {
            argName = stripSpace(s.substr(start, i - start));
            start = i + 1;
            named = true;
        }
    }
    if (f.name == f.spec) f.name = stripSpace(s);
    if (f.name.empty()) throw std::runtime_error("-func: no function name in '" + spec + "'");
    return f;
}

// OpenFOAM 13's function configurations (etc/caseDicts/functions) that
// foamPostProcess finds by name, as dictionaries with their arguments set
// (`name`/`funcName` and the field arguments are handled by the caller).
// Empty when the name is not one of them.
std::string foundationFuncDictionary(const FuncCall& call) {
    auto arg = [&](const std::string& key) -> std::string {
        for (const auto& [k, v] : call.named)
            if (k == key) return v;
        return "";
    };
    auto need = [&](const std::string& key) {
        const std::string v = arg(key);
        if (v.empty()) io::refuse("foamPostProcess", "-func " + call.name + ": essential value for keyword '" + key +
                                                       "' not set (OpenFOAM 13 stops there)");
        return v;
    };
    static const std::map<std::string, std::string> graphs = {{"graphUniform", "lineUniform"},
                                                              {"graphCell", "lineCell"},
                                                              {"graphFace", "lineFace"},
                                                              {"graphCellFace", "lineCellFace"}};
    if (auto g = graphs.find(call.name); g != graphs.end()) {
        const std::string axis = arg("axis").empty() ? "distance" : arg("axis");
        std::string line = "type " + g->second + "; axis " + axis + "; start " + need("start") +
                           "; end " + need("end") + ";";
        if (g->second == "lineUniform") line += " nPoints " + need("nPoints") + ";";
        return "type sets; libs (\"libsampling.so\"); writeControl writeTime; interpolationScheme cellPoint; "
               "setFormat raw; sets { line { " +
               line + " } }";
    }
    if (call.name == "graphCutLayerAverage") {
        // direction, nPoints, axis, ... are set from the named arguments.
        return "type cutLayerAverage; libs (\"libfieldFunctionObjects.so\"); writeControl writeTime; "
               "writeInterval 1; setFormat raw;";
    }
    if (call.name == "patchFlowRate") {
        return "type surfaceFieldValue; libs (\"libfieldFunctionObjects.so\"); writeControl timeStep; "
               "writeInterval 1; writeFields false; patch " +
               need("patch") + "; fields (phi); operation sum;";
    }
    return "";
}

// OpenFOAM 13's entry name of a -func call: its `name`/`funcName`
// argument, else "type(args,key=value,...)" without the characters a word
// may not hold.
std::string foundationEntryName(const FuncCall& call) {
    for (const auto& [k, v] : call.named)
        if (k == "name" || k == "funcName") return trimSpace(v);
    if (call.args.empty() && call.named.empty() && call.spec.find('(') == std::string::npos) return call.name;
    std::string e = call.name + "(";
    bool first = true;
    for (const std::string& a : call.args) {
        e += (first ? "" : ",") + a;
        first = false;
    }
    for (const auto& [k, v] : call.named) {
        e += (first ? "" : ",") + k + "=" + v;
        first = false;
    }
    e += ")";
    std::string out;
    for (char c : e)
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != ';' && c != '/' &&
            c != '{' && c != '}')
            out += c;
    return out;
}

// "(a b "c(d)")" -> {a, b, c(d)}: words at parenthesis depth 1.
std::vector<std::string> parseFuncList(const std::string& text) {
    std::vector<std::string> out;
    std::string item;
    int depth = 0;
    bool quoted = false;
    auto flush = [&] {
        if (!item.empty()) out.push_back(item);
        item.clear();
    };
    for (char c : text) {
        if (c == '"') {
            quoted = !quoted;
            if (!quoted) flush();
            continue;
        }
        if (quoted) {
            item += c;
            continue;
        }
        if (c == '(') {
            if (++depth == 1) continue;
        } else if (c == ')') {
            if (--depth == 0) {
                flush();
                continue;
            }
        } else if (std::isspace(static_cast<unsigned char>(c)) && depth == 1) {
            flush();
            continue;
        }
        item += c;
    }
    if (depth != 0 || quoted) throw std::runtime_error("-funcs: unbalanced list '" + text + "'");
    flush();
    return out;
}

// The fields OpenFOAM's own configuration files (etc/caseDicts/
// postProcessing) name in their `field` / `fields` entries, for the
// built-in functions without arguments.
std::vector<std::string> builtinFields(const std::string& name) {
    static const std::map<std::string, std::vector<std::string>> table = {{"CourantNo", {"phi"}},
                                                                          {"Lambda2", {"U"}},
                                                                          {"MachNo", {"U"}},
                                                                          {"PecletNo", {"phi"}},
                                                                          {"Q", {"U"}},
                                                                          {"R", {"R"}},
                                                                          {"enstrophy", {"U"}},
                                                                          {"flowType", {"U"}},
                                                                          {"lambVector", {"U"}},
                                                                          {"streamFunction", {"phi"}},
                                                                          {"vorticity", {"U"}},
                                                                          {"cellMax", {"U", "p"}},
                                                                          {"cellMin", {"U", "p"}},
                                                                          {"faceMax", {"U", "p"}},
                                                                          {"faceMin", {"U", "p"}},
                                                                          {"minMaxComponents", {"U", "p"}},
                                                                          {"minMaxMagnitude", {"U", "p"}},
                                                                          {"fieldMinMax", {".*"}},
                                                                          {"residuals", {"p", "U"}},
                                                                          {"probes", {"p", "U"}},
                                                                          {"internalCloud", {"p", "U"}},
                                                                          {"boundaryCloud", {"p", "U"}},
                                                                          {"streamlines", {"U", "p"}},
                                                                          {"surfaces", {"p", "U"}},
                                                                          {"scalarTransport", {"s"}},
                                                                          {"singleGraph", {"U", "p"}},
                                                                          {"XiReactionRate", {"b", "Xi", "Su"}}};
    const auto it = table.find(name);
    return it == table.end() ? std::vector<std::string>{} : it->second;
}

// A field filter: a regular expression when it has expression characters
// other than '.' and parentheses (which field names such as mag(U) and
// alpha.water use), else a literal name.
struct Filter {
    std::string text;
    bool regex = false;
    bool matches(const std::string& name) const {
        if (!regex) return name == text;
        return std::regex_match(name, std::regex(text, std::regex::extended));
    }
};

Filter makeFilter(const std::string& s) {
    Filter f{s, s.find_first_of("*+?[]|^$\\{}") != std::string::npos};
    return f;
}

class PostProcessHost final : public functionObjects::Host {
public:
    explicit PostProcessHost(const std::string& caseDir, const std::string& region = "")
        : case_(caseDir, region), schemesDict_(case_.fvSchemes()), schemes_(schemesDict_) {
        polyMesh_ = &case_.readMesh();
        mesh_ = std::make_unique<FvMesh>(*polyMesh_);
        ctx_ = std::make_unique<fv::FvContext>(*mesh_);
        ctx_->registry().setPolyMesh(polyMesh_);
        ctx_->registry().setSchemes(&schemes_);
        ctx_->registry().setPolyMesh(polyMesh_);  // point interpolation (pointLinear grads, cellPoint)
        const io::Dictionary* ddt = schemesDict_.findDict("ddtSchemes");
        if (ddt && ddt->found("default")) {
            const io::TokenList& t = ddt->lookupStream("default");
            transient_ = t.empty() || !t.front().isWord() || t.front().text != "steadyState";
        }
    }

    // Moves to time `t` (index: <t>/uniform/time, else the position in the
    // selected times, as OpenFOAM's Time::setTime(instant, index)).
    void setTime(const io::TimeDir& t, long long position) {
        time_ = t.value;
        timeName_ = t.name;
        timeIndex_ = position;
        deltaT_ = case_.control().deltaT;
        const std::string tf = case_.dataDir() + "/" + t.name + "/uniform/time";
        if (io::fileExists(tf)) {
            io::ParseOptions po;
            po.caseDir = case_.dir();
            const io::Dictionary d = io::readDictionary(tf, po);
            std::int64_t idx = 0;
            if (d.readIfPresent("index", idx)) timeIndex_ = static_cast<long long>(idx);
            d.readIfPresent("deltaT", deltaT_);
        }
        ctx_->registry().setTime(time_);
        ctx_->registry().setTimeStep(deltaT_, deltaT_, timeIndex_, timeName_);
    }

    void setStart(const std::string& startName, double startValue, const std::string& fileStartName) {
        startName_ = startName;
        startValue_ = startValue;
        fileStartName_ = fileStartName;
    }

    // OpenFOAM 13's foamPostProcess (no -solver) loads no solver module:
    // the boundary conditions those define are read as generic ones, which
    // keep the values written in the file.
    void setModuleTypesGeneric(bool on) { moduleTypesGeneric_ = on; }

    // The field as OpenFOAM 13 reads it without the solver modules: the
    // module-only conditions become `calculated` with the file's value.
    io::FieldData genericModuleTypes(io::FieldData data) const {
        static const std::set<std::string> moduleTypes = {"JohnsonJacksonParticleSlip",
                                                          "JohnsonJacksonParticleTheta",
                                                          "activeBaffleVelocity",
                                                          "activePressureForceBaffleVelocity",
                                                          "adjointOutletPressure",
                                                          "adjointOutletVelocity",
                                                          "alphatBoilingWallFunction",
                                                          "alphatPhaseChangeWallFunction",
                                                          "distributionSizeGroup",
                                                          "filmContactAngle",
                                                          "filmSurfaceVelocity",
                                                          "fixedRho",
                                                          "hydrostaticDisplacement",
                                                          "mappedFilmPressure",
                                                          "maxwellSlipU",
                                                          "mixedFixedValueSlip",
                                                          "multiphaseCoupledTemperature",
                                                          "multiphaseExternalTemperature",
                                                          "singleSizeGroup",
                                                          "smoluchowskiJumpT",
                                                          "tractionDisplacement"};
        if (!moduleTypesGeneric_) return data;
        const auto& patches = ctx_->patches();
        for (std::size_t i = 0; i < data.patches.size(); ++i) {
            io::PatchFieldData& pd = data.patches[i];
            if (!moduleTypes.count(pd.type)) continue;
            if (!pd.hasValue)
                io::refuse("foamPostProcess", "patch " + patches[i].name + " of " + data.name + ": " + pd.type +
                                                  " without a value (OpenFOAM 13 reads it as a generic condition)");
            pd.type = "calculated";
            pd.dict.setText("type", "calculated");
        }
        return data;
    }

    // Reads (or re-reads in place) a field of the current time.
    void load(const std::string& name, const std::string& cls) {
        const io::FieldData data = genericModuleTypes(case_.readField(name, timeName_));
        functionObjectDimensions[name] = data.dimensions;
        if (cls == "volScalarField") {
            auto f = solvers::makeVolField<scalar>(*ctx_, data);
            auto it = scalars_.find(name);
            if (it == scalars_.end()) {
                auto p = std::make_unique<fv::volScalarField>(std::move(f));
                ctx_->registry().add(*p);
                scalars_.emplace(name, std::move(p));
            } else {
                it->second->setInternal(f.internalToHost());
                it->second->boundary().assign(f.boundaryToHost());
            }
        } else if (cls == "volVectorField") {
            auto f = solvers::makeVolField<Vec3>(*ctx_, data);
            auto it = vectors_.find(name);
            if (it == vectors_.end()) {
                auto p = std::make_unique<fv::volVectorField>(std::move(f));
                ctx_->registry().add(*p);
                vectors_.emplace(name, std::move(p));
            } else {
                it->second->setInternal(f.internalToHost());
                it->second->boundary().assign(f.boundaryToHost());
            }
        } else if (cls == "surfaceScalarField") {
            fv::surfaceScalarField f = solvers::makeSurfaceField(*ctx_, data);
            auto it = surfaces_.find(name);
            if (it == surfaces_.end()) {
                auto p = std::make_unique<fv::surfaceScalarField>(std::move(f));
                p->setName(name);
                ctx_->registry().add(*p);
                surfaces_.emplace(name, std::move(p));
            } else {
                it->second->values().assign(f.toHost());
            }
        } else if (cls == "volSymmTensorField") {
            auto f = solvers::makeVolField<SymmTensor>(*ctx_, data);
            auto it = symmTensors_.find(name);
            if (it == symmTensors_.end()) {
                auto p = std::make_unique<fv::volSymmTensorField>(std::move(f));
                ctx_->registry().add(*p);
                symmTensors_.emplace(name, std::move(p));
            } else {
                it->second->setInternal(f.internalToHost());
                it->second->boundary().assign(f.boundaryToHost());
            }
        } else {
            io::refuse(kTool, "field " + name + " of class " + cls +
                                  " (volScalarField, volVectorField, volSymmTensorField and surfaceScalarField "
                                  "fields only)");
        }
    }
    bool loaded(const std::string& name) const {
        return scalars_.count(name) || vectors_.count(name) || surfaces_.count(name) || symmTensors_.count(name);
    }

    const io::Case& caseRef() const override { return case_; }
    const fv::FvContext& context() const override { return *ctx_; }
    const PolyMesh& polyMesh() const override { return *polyMesh_; }
    const fv::FvSchemes& schemes() const override { return schemes_; }
    std::ostream& log() override { return std::cout; }
    std::string num(double x) const override {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.*g", std::max(1, case_.control().writePrecision), x);
        return buf;
    }
    double time() const override { return time_; }
    const std::string& timeName() const override { return timeName_; }
    long long timeIndex() const override { return timeIndex_; }
    const std::string& startTimeName() const override { return startName_; }
    const std::string& fileStartTimeName() const override { return fileStartName_; }
    double startTime() const override { return startValue_; }
    bool writeTime() const override { return true; }
    bool writesState() const override { return false; }
    double deltaT() const override { return deltaT_; }
    double deltaT0() const override { return deltaT_; }
    bool transient() const override { return transient_; }
    bool hasU() const override { return vectors_.count("U") != 0; }
    bool hasPhi() const override { return surfaces_.count("phi") != 0; }
    const fv::volVectorField& U() const override {
        const auto it = vectors_.find("U");
        if (it == vectors_.end()) missing("U");
        return *it->second;
    }
    const fv::volScalarField& p() const override {
        const auto it = scalars_.find("p");
        if (it == scalars_.end()) missing("p");
        return *it->second;
    }
    const fv::surfaceScalarField& phi() const override {
        const auto it = surfaces_.find("phi");
        if (it == surfaces_.end()) missing("phi");
        return *it->second;
    }
    const models::IncompressibleMomentumTransport& turbulence() const override {
        io::refuse(kTool,
                   "a function object that needs the momentum transport model (run it with the "
                   "solver's -postProcess option)");
    }
    scalar nu() const override {
        io::refuse(kTool,
                   "a function object that needs the transport model (run it with the solver's "
                   "-postProcess option)");
    }
    const fv::volScalarField* findScalarField(const std::string& name) const override {
        const auto it = scalars_.find(name);
        return it == scalars_.end() ? nullptr : it->second.get();
    }
    bool postProcessing() const override { return true; }
    // A mass flux phi (kg/s): the functions that read it take rho too.
    bool compressible() const override {
        const auto it = functionObjectDimensions.find("phi");
        return it != functionObjectDimensions.end() && it->second.exponents[0] == 1;
    }
    linalg::LinearSolver& linearSolver(const std::string& name) override {
        io::refuse(kTool,
                   "a function object that solves for " + name + " (run it with the solver's -postProcess option)");
    }
    void logSolve(const std::vector<linalg::SolverPerformance>& /*perf*/) override {}
    const std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>& solverPerformance()
        const override {
        return noPerformance_;
    }

private:
    bool moduleTypesGeneric_ = false;
    [[noreturn]] static void missing(const std::string& name) {
        throw std::runtime_error("postProcess: field " + name +
                                 " was not read (name it in the function's "
                                 "arguments or its field/fields entry)");
    }
    io::Case case_;
    const io::Dictionary& schemesDict_;
    fv::FvSchemes schemes_;
    const PolyMesh* polyMesh_ = nullptr;
    std::unique_ptr<FvMesh> mesh_;
    std::unique_ptr<fv::FvContext> ctx_;
    std::map<std::string, std::unique_ptr<fv::volScalarField>> scalars_;
    std::map<std::string, std::unique_ptr<fv::volVectorField>> vectors_;
    std::map<std::string, std::unique_ptr<fv::volSymmTensorField>> symmTensors_;
    std::map<std::string, std::unique_ptr<fv::surfaceScalarField>> surfaces_;
    std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>> noPerformance_;
    double time_ = 0, deltaT_ = 1, startValue_ = 0;
    std::string timeName_, startName_, fileStartName_;
    long long timeIndex_ = 0;
    bool transient_ = true;
};

// The geometric field classes in the order OpenFOAM's postProcess reads
// (and lists) them.

// OpenFOAM 13's polyBoundaryMesh::groupPatchIndices warning for each patch
// whose name is also a patch group (constraint patches are in the group of
// their type: a patch "empty" of type empty).
void patchGroupClashWarnings(const io::Case& c) {
    const std::vector<io::PatchInfo> patches = io::readBoundary(io::polyMeshDir(c.dir(), c.region()));
    std::set<std::string> groups;
    for (const io::PatchInfo& p : patches) groups.insert(p.groups.begin(), p.groups.end());
    for (std::size_t i = 0; i < patches.size(); ++i) {
        if (!groups.count(patches[i].name)) continue;
        std::cout << io::foamWarningHead() << "\n"
                     "    From function const Foam::HashTable<Foam::List<int>, Foam::word>& "
                     "Foam::polyBoundaryMesh::groupPatchIndices() const\n"
                     "    in file meshes/polyMesh/polyBoundaryMesh/polyBoundaryMesh.C at line 506\n"
                     "    Removing patchGroup '"
                  << patches[i].name << "' which clashes with patch " << i << " of the same name.\n";
    }
}

const std::vector<std::string>& classOrder() {
    static const std::vector<std::string> order = {"volScalarField",
                                                   "volVectorField",
                                                   "volSphericalTensorField",
                                                   "volSymmTensorField",
                                                   "volTensorField",
                                                   "volScalarField::Internal",
                                                   "volVectorField::Internal",
                                                   "volSphericalTensorField::Internal",
                                                   "volSymmTensorField::Internal",
                                                   "volTensorField::Internal",
                                                   "surfaceScalarField",
                                                   "surfaceVectorField",
                                                   "surfaceSphericalTensorField",
                                                   "surfaceSymmTensorField",
                                                   "surfaceTensorField",
                                                   "pointScalarField",
                                                   "pointVectorField",
                                                   "pointSphericalTensorField",
                                                   "pointSymmTensorField",
                                                   "pointTensorField"};
    return order;
}

}  // namespace

namespace {

// ===================================== populationBalanceSetSizeDistribution

// OpenFOAM 13's multiphaseEuler function populationBalanceSetSizeDistribution
// (foamPostProcess -solver multiphaseEuler): sets a velocity group's size
// fractions f<i>.<phase> to the allocation coefficients of a distribution
// of diameters (etaV(i, distribution)) and writes them.
struct SizeDistribution {
    // multiFixedValue: diameters x and normalised probabilities P (sampleQ
    // 3); fixedValue: one diameter with probability 1.
    std::vector<double> x, P;
    double min() const { return x.front(); }
    double max() const { return x.back(); }
    // Integral of PDF x^e from the lowest diameter to each of `at` (sorted):
    // a sum of deltas, each counted once at <= the point (x < x_j+1 moves on).
    std::vector<double> integralPDFxPow(const std::vector<double>& at, int e) const {
        std::vector<double> r(at.size());
        const auto pw = [e](double v) {
            double q = 1;
            for (int k = 0; k < std::abs(e); ++k) q *= v;
            return e < 0 ? 1 / q : q;
        };
        std::size_t i = 0;
        while (i < at.size() && at[i] < x[0]) r[i++] = 0;
        double sum = P[0] * pw(x[0]);
        for (std::size_t j = 0; j + 1 < x.size(); ++j) {
            while (i < at.size() && at[i] < x[j + 1]) r[i++] = sum;
            sum += P[j + 1] * pw(x[j + 1]);
        }
        while (i < at.size()) r[i++] = sum;
        return r;
    }
};

SizeDistribution readSizeDistribution(const io::Dictionary& d, const std::string& caseDir, const std::string& where) {
    const char* kTool = "populationBalanceSetSizeDistribution";
    const std::string type = d.get<std::string>("type");
    SizeDistribution out;
    const int Q = static_cast<int>(d.get<double>("Q"));
    if (Q < 0 && !d.getOrDefault<bool>("allowNegativeQ", false))
        throw std::runtime_error(where + ": the distribution exponent Q is negative");
    const int q = 3 - Q;  // sampleQ 3
    for (const char* k : {"units", "xUnits", "format"})
        if (d.found(k)) io::refuse(kTool, where + ": distribution entry '" + std::string(k) + "'");
    std::vector<std::pair<double, double>> values;
    if (type == "fixedValue") {
        out.x = {d.get<double>("value")};
        out.P = {1};
        return out;
    }
    if (type != "multiFixedValue")
        io::refuse(kTool, where + ": distribution " + type + " (fixedValue, multiFixedValue)");
    io::TokenList t;
    if (d.found("file")) {
        std::string f = d.get<std::string>("file");
        if (!f.empty() && f[0] == '$') io::refuse(kTool, where + ": a file name with a variable (" + f + ")");
        if (fs::path(f).is_relative()) f = (fs::path(caseDir) / f).string();
        t = io::tokenize(io::readFileContents(f), f);
    } else {
        t = d.lookupStream("values");
    }
    // A list of (x P) pairs, with an optional size in front.
    std::size_t i = 0;
    const auto bad = [&] { throw std::runtime_error(where + ": cannot read the distribution's (x P) list"); };
    if (i < t.size() && t[i].isNumber()) ++i;
    if (i >= t.size() || !t[i].isPunct('(')) bad();
    for (++i; i < t.size() && !t[i].isPunct(')');) {
        if (i + 3 >= t.size() || !t[i].isPunct('(') || !t[i + 1].isNumber() || !t[i + 2].isNumber() ||
            !t[i + 3].isPunct(')'))
            bad();
        values.emplace_back(t[i + 1].number(), t[i + 2].number());
        i += 4;
    }
    if (i >= t.size() || values.empty()) bad();
    std::stable_sort(values.begin(), values.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    for (std::size_t k = 1; k < values.size(); ++k)
        if (values[k].second < 0) throw std::runtime_error(where + ": The probabilities are not all positive");
    double sum = 0;
    for (const auto& [xv, pv] : values) {
        double xq = 1;
        for (int k = 0; k < std::abs(q); ++k) xq *= xv;
        out.x.push_back(xv);
        out.P.push_back((q < 0 ? 1 / xq : xq) * pv);
        sum += out.P.back();
    }
    for (double& p : out.P) p /= sum;
    return out;
}

// Each velocity-group phase of the population balance, in phase order:
// (phase, its size groups' dSph).
struct VelocityGroupSizes {
    std::string phase, balance;
    std::vector<double> dSph;
};

std::vector<VelocityGroupSizes> readVelocityGroups(const std::string& caseDir) {
    io::ParseOptions po;
    po.caseDir = caseDir;
    po.foundation = true;
    const std::string file = caseDir + "/constant/phaseProperties";
    const io::Dictionary pp = io::readDictionary(file, po);
    std::vector<VelocityGroupSizes> out;
    for (const io::Token& tk : pp.lookupStream("phases")) {
        if (!tk.isWord()) continue;
        const io::Dictionary* d = pp.findDict(tk.text);
        if (!d || d->getOrDefault<std::string>("diameterModel", "") != "velocityGroup") continue;
        const io::Dictionary& c = d->subDict("velocityGroupCoeffs");
        VelocityGroupSizes vg;
        vg.phase = tk.text;
        vg.balance = c.get<std::string>("populationBalance");
        if (c.getOrDefault<std::string>("shapeModel", "spherical") != "spherical")
            io::refuse("populationBalanceSetSizeDistribution",
                       file + ": " + tk.text + ": shapeModel " + c.get<std::string>("shapeModel") + " (spherical)");
        // sizeGroups ({ dSph d; } ...): the dSph of each.
        const io::TokenList& t = c.lookupStream("sizeGroups");
        for (std::size_t i = 0; i + 1 < t.size(); ++i)
            if (t[i].isWord() && t[i].text == "dSph" && t[i + 1].isNumber()) vg.dSph.push_back(t[i + 1].number());
        if (vg.dSph.empty()) throw std::runtime_error(file + ": " + tk.text + ": no sizeGroups");
        out.push_back(std::move(vg));
    }
    return out;
}

// Writes the size fractions of the velocity group(s) for each selected
// time of `dataDir` (the case, or this process's processor directory).
void setSizeDistribution(const io::Dictionary& fd, const std::string& funcName, const std::string& caseDir,
                         const std::string& dataDir, const std::vector<io::TimeDir>& times,
                         const io::WriteOptions& wopts) {
    const char* kTool = "populationBalanceSetSizeDistribution";
    const std::string where = "system/" + funcName;
    const bool haveBal = fd.found("populationBalance"), havePhase = fd.found("phase");
    if (haveBal == havePhase)
        throw std::runtime_error(where + ": " + (haveBal ? "both" : "neither") + " of keywords populationBalance " +
                                 (haveBal ? "and" : "or") + " phase defined");
    const std::vector<VelocityGroupSizes> vgs = readVelocityGroups(caseDir);
    std::string balance;
    if (haveBal) {
        balance = fd.get<std::string>("populationBalance");
    } else {
        const std::string ph = fd.get<std::string>("phase");
        for (const auto& v : vgs)
            if (v.phase == ph) balance = v.balance;
        if (balance.empty()) throw std::runtime_error(where + ": phase " + ph + " has no velocityGroup diameter");
    }
    std::vector<const VelocityGroupSizes*> mine;
    for (const auto& v : vgs)
        if (v.balance == balance) mine.push_back(&v);
    if (mine.empty()) throw std::runtime_error(where + ": no velocity group of population balance " + balance);
    if (mine.size() > 1)
        io::refuse(kTool, where + ": a population balance of more than one velocity group (" + balance + ")");
    const VelocityGroupSizes& vg = *mine.front();
    const SizeDistribution dist = readSizeDistribution(fd.subDict("distribution"), caseDir, where);
    const std::vector<double>& dSph = vg.dSph;
    const std::size_t n = dSph.size();
    std::vector<double> xv(n);
    for (std::size_t i = 0; i < n; ++i) xv[i] = 3.14159265358979323846 / 6 * (dSph[i] * dSph[i] * dSph[i]);
    const double small = 1e-15, rootVSmall = std::sqrt(std::numeric_limits<double>::min());
    // The integral of the basis function of groups [a, b] against the
    // distribution (OpenFOAM's etaV(labelPair, distribution)).
    const auto etaV = [&](std::size_t a, std::size_t b) {
        const std::vector<double> ds = {a == 0 ? dist.min() * (1 - small) : dSph[a - 1], dSph[a], dSph[b],
                                        b == n - 1 ? dist.max() * (1 + small) : dSph[b + 1]};
        const std::vector<double> I0 = dist.integralPDFxPow(ds, 0);
        std::vector<double> Iv = dist.integralPDFxPow(ds, -3);
        for (double& v : Iv) v *= 6 / 3.14159265358979323846;
        double c0a = 1, c0b = 0, c1a = 1, c1b = 0;
        if (a != 0) {
            const double x0 = 1 / xv[a - 1], xi = 1 / xv[a];
            c0a = -x0 / (xi - x0);
            c0b = 1 / (xi - x0);
        }
        if (b != n - 1) {
            const double xi = 1 / xv[b], x1 = 1 / xv[b + 1];
            c1a = x1 / (x1 - xi);
            c1b = -1 / (x1 - xi);
        }
        return c0a * (I0[1] - I0[0]) + c0b * (Iv[1] - Iv[0]) + I0[2] - I0[1] + c1a * (I0[3] - I0[2]) +
               c1b * (Iv[3] - Iv[2]);
    };
    const double vgI = etaV(0, n - 1);
    const std::vector<io::PatchInfo> patches = io::readBoundary(io::polyMeshDir(dataDir));
    for (const io::TimeDir& td : times) {
        std::cout << "Time = " << td.name << "s\n\n" << funcName << ":\n";
        const fs::path dir = fs::path(dataDir) / td.name;
        for (std::size_t i = 0; i < n; ++i) {
            const double eta = std::max(etaV(i, i), rootVSmall / static_cast<double>(n)) / std::max(vgI, rootVSmall);
            const std::string name = "f" + std::to_string(i) + "." + vg.phase;
            std::string src = (dir / name).string();
            if (!io::fileExists(src)) src = (dir / ("fDefault." + vg.phase)).string();
            if (!io::fileExists(src))
                throw std::runtime_error("cannot find " + name + " or fDefault." + vg.phase + " in " + dir.string());
            io::ParseOptions po;
            po.caseDir = caseDir;
            po.foundation = true;
            io::FieldData f = io::readField(src, &patches, nullptr, -1, po);
            f.name = name;
            f.internalUniform = true;
            f.internal = {eta};
            for (std::size_t q = 0; q < f.patches.size(); ++q) {
                io::PatchFieldData& pd = f.patches[q];
                const bool proc = pd.type == "processor" || pd.type == "processorCyclic";
                if (noValuePatchTypes().count(pd.type) && !proc) {
                    pd.hasValue = false;
                } else if (pd.type == "fixedValue" || pd.type == "calculated" || pd.type == "inletOutlet" ||
                           pd.type == "outletInlet" || proc) {
                    // (== sets the value; inletOutlet keeps its inletValue.)
                    // (A patch with no faces here writes its empty list.)
                    const bool none = patches[q].dict.getOrDefault<double>("nFaces", 1) == 0;
                    pd.hasValue = true;
                    pd.valueUniform = !none;
                    pd.value = none ? std::vector<double>{} : std::vector<double>{eta};
                } else {
                    io::refuse(kTool,
                               src + ": patch " + pd.name + ": type " + pd.type +
                                   " (fixedValue, calculated, inletOutlet, outletInlet, and types without a value)");
                }
            }
            io::Dictionary keep;
            f.extra = keep;
            std::cout << "    Writing " << name << "\n";
            io::writeField((dir / name).string(), f, td.name, wopts);
        }
        std::cout << "\n";
    }
}

}  // namespace

namespace {

int runPostProcessDialect(const std::vector<std::string>& argv, bool foundation) {
    const char* const kTool = foundation ? "foamPostProcess" : "postProcess";
    std::string caseDir = ".";
    std::string region, solver;
    bool parallelRun = false;
    TimeOptions timeOpts;
    std::vector<std::string> funcSpecs;
    bool haveFunc = false;
    bool withConstant = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> const std::string& {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-region") {
                region = value();
            } else if (foundation && s == "-solver") {
                solver = value();
            } else if (foundation && s == "-parallel") {
                parallelRun = true;
            } else if (s == "-func") {
                funcSpecs.push_back(value());
                haveFunc = true;
            } else if (s == "-funcs") {
                for (const std::string& f : parseFuncList(value())) funcSpecs.push_back(f);
                haveFunc = true;
            } else if (s == "-time") {
                timeOpts.ranges = value();
                timeOpts.time = true;
            } else if (s == "-latestTime") {
                timeOpts.latest = true;
            } else if (s == "-noZero") {
                timeOpts.noZero = true;
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela postProcess [-case <dir>] [-region <name>] -func <name(args)> | -funcs '(...)'\n"
                       "                         [-time <ranges>] [-latestTime] [-noZero] [-constant]\n"
                       "Execute function objects on the fields of existing time directories, as\n"
                       "OpenFOAM's postProcess does. A name is looked up as system/<name>, else as a\n"
                       "built-in function configuration (vorticity, mag(U), streamFunction, ...).\n"
                       "Without -func/-funcs it runs the controlDict functions, reading no fields.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela postProcess -help)");
            }
        }
        // -solver multiphaseEuler with populationBalanceSetSizeDistribution
        // functions only (OpenFOAM 13 pipeBend), also -parallel.
        if (!solver.empty() || parallelRun) {
            std::vector<std::pair<std::string, io::Dictionary>> psd;
            for (const std::string& spec : funcSpecs) {
                const FuncCall call = parseFunc(spec);
                const std::string file = caseDir + "/system/" + call.name;
                std::string type;
                if (call.args.empty() && call.named.empty() && fs::is_regular_file(file)) {
                    io::ParseOptions po;
                    po.caseDir = caseDir;
                    po.foundation = true;
                    io::Dictionary d = io::readDictionary(file, po);
                    if (const io::Dictionary* sub = d.findDict(call.name)) d = *sub;
                    type = d.getOrDefault<std::string>("type", "");
                    if (type == "populationBalanceSetSizeDistribution") psd.emplace_back(call.name, d);
                }
            }
            if (psd.empty() || psd.size() != funcSpecs.size() || !region.empty())
                io::refuse(kTool, std::string("option ") + (parallelRun ? "-parallel" : "-solver") +
                                      " (only with populationBalanceSetSizeDistribution functions)");
            if (!solver.empty() && solver != "multiphaseEuler")
                throw std::runtime_error("-solver " + solver +
                                         ": populationBalanceSetSizeDistribution needs the "
                                         "multiphaseEuler solver module");
            if (solver.empty())
                throw std::runtime_error(
                    "populationBalanceSetSizeDistribution: the population balance is not "
                    "loaded (run with -solver multiphaseEuler)");
            std::string dataDir = caseDir;
            if (parallelRun) {
                int argc0 = 0;
                char** argv0 = nullptr;
                if (!parallel::init(argc0, argv0, true))
                    throw std::runtime_error("-parallel: this VelaCFD was built without MPI (VELA_ENABLE_MPI)");
                if (io::fileHandler::hasCollated(caseDir)) io::refuse(kTool, "-parallel with collated processor data");
                dataDir = io::fileHandler::processorDir(caseDir, parallel::myRank());
                if (!fs::is_directory(dataDir)) throw std::runtime_error("no " + dataDir);
                if (parallel::myRank() != 0) {
                    static std::ostream* null = new std::ostream(nullptr);
                    std::cout.rdbuf(null->rdbuf());
                }
            }
            std::cout << "Create time\n\n";
            const std::vector<io::TimeDir> times = selectTimeDirs(dataDir, timeOpts, &std::cout);
            if (times.empty()) io::refuse(kTool, "no time directory selected (OpenFOAM falls back to 'constant')");
            std::cout << "Create mesh for time = " << times.front().name << "\n\n";
            const io::ControlDict control = io::readControlDict(caseDir);
            for (const auto& [name, d] : psd)
                setSizeDistribution(d, name, caseDir, dataDir, times, control.writeOptions());
            std::cout << "End\n\n";
            return 0;
        }
        std::cout << "Create time\n\n";
        std::vector<io::TimeDir> times = selectTimeDirs(caseDir, timeOpts, &std::cout);
        if (withConstant) {
            // timeSelector -constant: constant/ first, as time 0.
            io::TimeDir c;
            c.name = "constant";
            c.value = 0;
            times.insert(times.begin(), c);
        }
        if (times.empty()) {
            // v2412's cellDecomposer works on the mesh alone ('constant').
            std::vector<std::string> names;
            bool plain = !foundation;
            for (const std::string& spec : funcSpecs) {
                const FuncCall call = parseFunc(spec);
                plain = plain && call.args.empty() && call.named.empty();
                names.push_back(call.name);
            }
            if (plain && isCellDecomposerOnly(caseDir, names)) return runCellDecomposer(caseDir, names);
            io::refuse(kTool, "no time directory selected (OpenFOAM falls back to 'constant')");
        }
        for (const io::TimeDir& td : io::listTimes(caseDir)) {
            std::error_code ec;
            if (fs::exists(fs::path(caseDir) / td.name / region / "polyMesh", ec))
                io::refuse(kTool, "a mesh in a time directory (" + td.name + "/polyMesh)");
        }
        std::cout << "Create mesh " << (region.empty() ? "" : region + " ") << "for time = " << times.front().name
                  << "\n\n";
        PostProcessHost host(caseDir, region);
        host.setModuleTypesGeneric(foundation);
        const io::ControlDict& control = host.caseRef().control();
        {
            // postProcessing/<name>/<start>: the controlDict start time.
            const std::vector<io::TimeDir> all = io::listTimes(caseDir);
            std::string fileStart = io::timeName(control.startTime, control);
            if (control.startFrom == "latestTime" && !all.empty()) fileStart = all.back().name;
            if (control.startFrom == "firstTime" && !all.empty()) fileStart = all.front().name;
            // (OpenFOAM 13 makes the functions at the first selected time.)
            if (foundation) fileStart = times.front().name;
            host.setStart(times.front().name, times.front().value, fileStart);
        }

        // The functions dictionary and the fields it needs. Without -func,
        // controlDict's own functions run and no field is read (they read
        // their own, as readFields does).
        io::Dictionary controlDict("controlDict");
        if (!haveFunc) controlDict = host.caseRef().control().dict;
        io::Dictionary& functions = controlDict.subDictOrAdd("functions");
        std::vector<Filter> required;
        std::string singleType, singleName;  // the (last) function's type and name
        const std::string systemDir = host.caseRef().dir() + "/system/";
        std::vector<std::string> known = functionObjects::availableTypes();
        // Types listed as "<type> (OpenFOAM 13)" are known by their type.
        for (std::string& k : known)
            if (const auto at = k.find(" (OpenFOAM 13)"); at != std::string::npos) k.erase(at);
        std::vector<std::unique_ptr<io::Dictionary>> expanded;
        const auto expandFoundationFunc = [&](const std::string& spec) -> const io::Dictionary* {
            io::ParseOptions po = host.caseRef().parseOptions();
            po.foundation = true;
            try {
                // #includeFunc takes the rest of its line: a -func argument
                // written over several lines is one line to OpenFOAM 13.
                std::string line = spec;
                for (char& ch : line)
                    if (ch == '\n' || ch == '\r') ch = ' ';
                auto d = std::make_unique<io::Dictionary>(
                    io::parseDictionary("#includeFunc " + line + "\n", systemDir + "functions", po));
                if (d->entries().size() != 1 || !d->entries().front()->isDict()) return nullptr;
                const io::Dictionary& f = d->entries().front()->dict();
                if (!f.found("type")) return nullptr;
                expanded.push_back(std::make_unique<io::Dictionary>(f));
                return expanded.back().get();
            } catch (const std::exception&) {
                return nullptr;
            }
        };
        for (const std::string& spec : funcSpecs) {
            const FuncCall call = parseFunc(spec);
            io::Dictionary fd(call.spec);
            if (io::fileExists(systemDir + call.name) && fs::is_regular_file(systemDir + call.name)) {
                io::ParseOptions po = host.caseRef().parseOptions();
                io::Dictionary file = io::readDictionary(systemDir + call.name, po);
                const io::Dictionary* sub = file.findDict(call.name);
                fd.merge(sub ? *sub : file);
                fd.remove("FoamFile");
            } else if (const std::string text13 = foundation ? foundationFuncDictionary(call) : std::string();
                       !text13.empty()) {
                fd.merge(io::parseDictionary(text13, "-func " + call.name));
            } else if (const io::Dictionary* inc = foundation ? expandFoundationFunc(spec) : nullptr) {
                // Any other OpenFOAM 13 configuration file, expanded as
                // #includeFunc expands it.
                fd.merge(*inc);
            } else {
                const std::string text = functionObjects::funcSpecDictionary(spec);
                io::Dictionary parsed = io::parseDictionary(text, "-func");
                const io::Dictionary* sub = parsed.entries().empty() ? nullptr : &parsed.entries().front()->dict();
                if (!sub) throw std::runtime_error("-func " + spec + ": no function");
                fd.merge(*sub);
                if (call.args.empty()) {
                    for (const std::string& f : builtinFields(call.name)) required.push_back(makeFilter(f));
                }
            }
            if (foundation) {
                // OpenFOAM 13 sets the named arguments first (`fields=(...)`
                // is a field argument too); `name` names the function.
                for (const auto& [k, v] : call.named)
                    if (k != "name" && k != "funcName") fd.setText(k, v);
            }
            if (call.args.size() == 1) {
                fd.setText("field", call.args[0]);
                fd.setText("fields", "(" + call.args[0] + ")");
                required.push_back(makeFilter(call.args[0]));
            } else if (call.args.size() > 1) {
                std::string list = "(";
                for (const std::string& a : call.args) {
                    list += (list.size() > 1 ? " " : "") + a;
                    required.push_back(makeFilter(a));
                }
                fd.setText("fields", list + ")");
            } else if (fd.found("field")) {
                required.push_back(makeFilter(fd.get<std::string>("field")));
            } else if (fd.found("fields")) {
                for (const std::string& f : fd.get<std::vector<std::string>>("fields"))
                    required.push_back(makeFilter(f));
            }
            if (!foundation)
                for (const auto& [k, v] : call.named) fd.setText(k, v);
            if (!fd.found("type")) throw std::runtime_error("function " + call.spec + ": missing type");
            const std::string type = fd.get<std::string>("type");
            if (type == "ddt" || type == "ddt2")
                io::refuse(kTool, "function object " + type + " (OpenFOAM's postProcess does not support it)");
            // (OpenFOAM 13-only types are listed with a " (OpenFOAM 13)" note.)
            if (std::find(known.begin(), known.end(), type) == known.end() &&
                !(foundation && std::find(known.begin(), known.end(), type + " (OpenFOAM 13)") != known.end()))
                io::refuse(kTool, "function object type " + type + " (" + call.spec + ") is not implemented");
            // OpenFOAM 13's streamlines reads its velocity field too.
            if (foundation && type == "streamlines")
                required.push_back(makeFilter(fd.getOrDefault<std::string>("U", "U")));
            singleType = type;
            singleName = foundation ? foundationEntryName(call) : call.spec;
            functions.set(singleName, std::move(fd), io::Dictionary::MergeMode::Merge);
        }

        // The selected fields of a time directory, by class in OpenFOAM's
        // order and by name within a class; refused when one is missing.
        // OpenFOAM 13: a single field-expression function whose field is
        // missing at a time warns and fails there (the run goes on).
        static const std::set<std::string> fieldExpressions = {"components", "mag", "magSqr", "grad", "div",
                                                               "vorticity", "enstrophy", "Q", "Lambda2"};
        const bool warnMissing = foundation && funcSpecs.size() == 1 && fieldExpressions.count(singleType) > 0;
        // (OpenFOAM 13's sets warn about a missing field themselves and
        // write the others.)
        const bool setsMissing = foundation && funcSpecs.size() == 1 && singleType == "sets";
        std::vector<std::string> missingNow;
        auto selected = [&](const io::TimeDir& t) {
            const std::map<std::string, std::string> files =
                fieldsIn(fs::path(host.caseRef().dataDir()) / t.name / region, true);
            std::vector<std::pair<std::string, std::string>> out;
            missingNow.clear();
            for (const Filter& f : required) {
                bool any = false;
                for (const auto& [name, cls] : files) any = any || f.matches(name);
                if (!any && !f.regex) {
                    if (setsMissing) continue;
                    if (warnMissing) {
                        missingNow.push_back(f.text);
                        continue;
                    }
                    io::refuse(kTool, "field " + f.text + " is missing at time " + t.name +
                                          " (OpenFOAM warns and its functions fail there; select other times)");
                }
            }
            // OpenFOAM 13 lists a class's fields in the order of a hash
            // table (IOobjectList::lookupClass, sized by all the objects
            // of the time) filled from the table of all the objects with a
            // header (capacity 128, filled in directory order: taken as
            // sorted, which decides only names sharing a bucket).
            std::vector<std::string> order;
            if (foundation) {
                const std::vector<std::string> all =
                    foamHeadedFiles(fs::path(host.caseRef().dataDir()) / t.name / region);
                FoamHashOrder first(128);
                for (const std::string& n : all) first.insert(n);
                order = first.keys();
            }
            for (const std::string& cls : classOrder()) {
                std::vector<std::string> names;
                if (foundation) {
                    std::size_t nCls = 0;
                    for (const std::string& n : order) nCls += files.count(n) && files.at(n) == cls;
                    if (nCls == 0) continue;
                    FoamHashOrder second(order.size());
                    for (const std::string& n : order)
                        if (files.count(n) && files.at(n) == cls) second.insert(n);
                    names = second.keys();
                } else {
                    for (const auto& [name, c] : files)
                        if (c == cls) names.push_back(name);
                }
                for (const std::string& name : names) {
                    bool want = false;
                    for (const Filter& f : required) want = want || f.matches(name);
                    if (want) out.emplace_back(name, cls);
                }
            }
            return out;
        };

        // Fields of the first time exist before the function objects are
        // made (some take their defaults from them).
        host.setTime(times.front(), 0);
        for (const auto& [name, cls] : selected(times.front())) host.load(name, cls);
        // OpenFOAM 13 foamPostProcess executes the functions at each time only
        // (no functionObjectList::start).
        // OpenFOAM 14 names the functions it constructs.
        if (foundation && io::foundationVersion() >= 14 && !functions.entries().empty()) {
            const bool own = haveFunc || io::fileExists(systemDir + "functions");
            std::cout << "\nConstructing functionObjects from " << (own ? "system/functions" : "system/controlDict")
                      << "\n";
            for (const io::Entry* e : functions.entries())
                if (e->isDict() && e->dict().found("type"))
                    std::cout << "    Selecting " << e->dict().get<std::string>("type") << " with name " << e->keyword()
                              << "\n";
        }
        functionObjects::FunctionObjectList list(host, controlDict, false);
        // A function object that skips or approximates part of its job would
        // not give OpenFOAM's output: refused here (solvers only note it).
        auto checkNotices = [kTool] {
            for (const io::Notice& n : io::notices().list()) {
                if (n.kind != io::NoticeKind::ignored && n.kind != io::NoticeKind::approximated) continue;
                io::refuse(kTool, n.key + ": " + n.message);
            }
        };
        checkNotices();

        bool groupsChecked = false;
        static const std::vector<std::string> uniformClasses = {
            "uniformDimensionedScalarField", "uniformDimensionedVectorField",
            "uniformDimensionedSphericalTensorField", "uniformDimensionedSymmTensorField",
            "uniformDimensionedTensorField"};
        std::vector<std::pair<std::string, std::string>> constantFiles;  // name, class
        if (foundation) {
            std::error_code ec;
            const fs::path cdir = fs::path(host.caseRef().dir()) / "constant" / host.caseRef().region();
            for (const auto& e : fs::directory_iterator(cdir, ec))
                if (e.is_regular_file(ec)) {
                    const std::string c = fieldClass(e.path().string());
                    if (c.rfind("uniformDimensioned", 0) == 0) constantFiles.emplace_back(e.path().filename().string(), c);
                }
        }
        for (std::size_t i = 0; i < times.size(); ++i) {
            const io::TimeDir& t = times[i];
            host.setTime(t, static_cast<long long>(i));
            // (OpenFOAM 13 prints the user time with its unit.)
            std::cout << "Time = " << t.name << (foundation ? "s" : "") << "\n\nReading fields:\n";
            const auto fields = selected(t);
            std::string cls;
            for (const auto& [name, c] : fields) {
                if (c != cls) {
                    if (!cls.empty()) std::cout << "\n";
                    std::cout << "    " << c << (foundation ? "s" : "") << ':';
                    cls = c;
                }
                std::cout << ' ' << name;
                if (foundation && !groupsChecked) {
                    // Reading the first field builds OpenFOAM 13's patch
                    // group table, which drops (and warns about) a group
                    // named as a patch.
                    groupsChecked = true;
                    patchGroupClashWarnings(host.caseRef());
                }
                host.load(name, c);
            }
            if (!cls.empty()) std::cout << "\n";
            // OpenFOAM 13 then reads the uniform dimensioned fields of
            // constant/ (g, pRef, ...): a line for each class it has.
            if (foundation) {
                for (const std::string& ucls : uniformClasses) {
                    bool have = false;
                    for (const auto& [name, c] : constantFiles) {
                        if (c != ucls) continue;
                        have = true;
                        for (const Filter& f : required)
                            if (f.matches(name))
                                io::refuse("foamPostProcess", "reading the uniform field " + name +
                                                                  " (OpenFOAM 13 reads it; VelaCFD does not)");
                    }
                    if (have) std::cout << "\n";
                }
            }
            std::cout << "\nExecuting functionObjects\n";
            if (!missingNow.empty()) {
                const std::string who = "    functionObjects::" + singleType + " " + singleName;
                std::cout << io::foamWarningHead() << who << " cannot find required object " << missingNow.front()
                          << "\n" << io::foamWarningHead() << who << " failed to execute.\n";
                if (i + 1 == times.size()) list.end();
                std::cout << "\n";
                continue;
            }
            list.execute();
            if (i + 1 == times.size()) list.end();
            checkNotices();
            std::cout << "\n";
        }
        io::notices().printSummary(std::cout);
        std::cout << "End\n\n" << std::flush;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace

int runPostProcess(const std::vector<std::string>& argv) { return runPostProcessDialect(argv, false); }

int runFoamPostProcess(const std::vector<std::string>& argv) {
    io::setFoundationDialect(true);
    return runPostProcessDialect(argv, true);
}

}  // namespace vela::utilities
