// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Function object framework: the controlDict `functions` list, execute and
// write controls, and the postProcessing/ table files.
#include "vela/io/case.hpp"
#include "vela/functionObjects/function_object.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <functional>
#include <ostream>
#include <regex>
#include <set>
#include <stdexcept>

#include "types.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

// ============================================================== TimeControl

TimeControl::TimeControl(const io::Dictionary& dict, const std::string& prefix) {
    std::string control = "timeStep";
    if (!dict.readIfPresent(prefix + "Control", control) && prefix == "write") {
        dict.readIfPresent("outputControl", control);
    }
    if (!dict.readIfPresent(prefix + "Interval", interval_) && prefix == "write") {
        dict.readIfPresent("outputInterval", interval_);
    }
    if (control == "timeStep") {
        kind_ = Kind::timeStep;
    } else if (control == "writeTime" || control == "outputTime") {
        kind_ = Kind::writeTime;
    } else if (control == "runTime" || control == "adjustableRunTime" || control == "adjustable") {
        kind_ = Kind::runTime;
        adjustable_ = control != "runTime";
    } else if (control == "clockTime") {
        kind_ = Kind::clockTime;
    } else if (control == "cpuTime") {
        kind_ = Kind::cpuTime;
    } else if (control == "onEnd") {
        kind_ = Kind::onEnd;
    } else if (control == "none") {
        kind_ = Kind::none;
    } else {
        throw std::runtime_error(
            dict.path() + ": unknown " + prefix + "Control " + control +
            " (timeStep, writeTime, runTime, adjustableRunTime, adjustable, clockTime, cpuTime, onEnd, none)");
    }
}

bool TimeControl::atStartTimeStep(const Host& host) const {
    // (OpenFOAM 13's timeControl still acts at the start index whatever the
    // interval: `executeAtStart() && timeIndex == startTimeIndex`.)
    if (kind_ != Kind::timeStep || io::foundationVersion() < 14) return true;
    const long long n = std::max<long long>(1, std::llround(interval_));
    return n <= 1 || host.timeIndex() % n == 0;
}

bool TimeControl::check(const Host& host) {
    switch (kind_) {
        case Kind::timeStep: {
            const long long n = std::max<long long>(1, std::llround(interval_));
            return n <= 1 || host.timeIndex() % n == 0;
        }
        case Kind::writeTime: {
            if (!host.writeTime()) return false;
            const long long n = std::max<long long>(1, std::llround(interval_));
            return ++counter_ % n == 0;
        }
        case Kind::runTime: {
            if (interval_ <= 0) return true;
            const long long idx =
                static_cast<long long>((host.time() - host.startTime() + 0.5 * host.deltaT()) / interval_);
            if (idx > lastIndex_) {
                lastIndex_ = idx;
                return true;
            }
            return false;
        }
        case Kind::clockTime:
        case Kind::cpuTime: {
            static const auto t0 = std::chrono::steady_clock::now();
            const double s = kind_ == Kind::clockTime
                                 ? std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
                                 : static_cast<double>(std::clock()) / CLOCKS_PER_SEC;
            const long long idx = interval_ > 0 ? static_cast<long long>(s / interval_) : lastIndex_ + 1;
            if (idx > lastIndex_) {
                lastIndex_ = idx;
                return true;
            }
            return false;
        }
        case Kind::onEnd:
        case Kind::none:
            return false;
    }
    return false;
}

// ============================================================== DatFile

std::string Host::postProcessingDir() const { return (fs::path(caseRef().dir()) / "postProcessing").string(); }

std::string Host::regionName() const { return caseRef().region(); }

bool RegionHost::supports(const std::string& type) {
    return type == "fieldExtents" || type == "fieldMinMax" || type == "probes" || type == "sets" || type == "volFieldValue" ||
           type == "surfaceFieldValue" || type == "filmFlux" || type == "wallHeatFlux" ||
           // The region's own solves (solid energy).
           type == "residuals" || type == "solverInfo";
}

DatFile::DatFile(const Host& host, const std::string& foName, const std::string& fileName, const std::string& extension,
                 const std::string& timeDir, int precision, bool write)
    : precision_(precision >= 0 ? precision : std::max(1, host.caseRef().control().writePrecision)) {
    // Decomposed runs: processor 0 writes the (globally reduced) tables.
    if (!parallel::master() || !write) return;
    // Probes (files without extension) start at the time they are made,
    // other tables at the controlDict start time (the same in a normal run).
    // Another region: postProcessing/<region>/<name> (OpenFOAM's writeFile),
    // v1912 probes postProcessing/<name>/<region> (the Foundation's probes
    // also <region>/<name>).
    const std::string region = host.regionName();
    fs::path base = fs::path(host.postProcessingDir());
    if (region.empty())
        base /= foName;
    else if (extension.empty() && !io::foundationDialect())
        base = base / foName / region;
    else
        base = base / region / foName;
    // (OpenFOAM 13/14 writeFile: the time at which the file is first
    // written, which is the start time unless a time window or a missing
    // field holds the first write back.)
    const bool firstWriteTime = io::foundationDialect() && !extension.empty() && !host.postProcessing();
    const fs::path dir = base / (!timeDir.empty()    ? timeDir
                                 : extension.empty() ? host.startTimeName()
                                 : firstWriteTime    ? host.timeName()
                                                     : host.fileStartTimeName());
    std::error_code ec;
    fs::create_directories(dir, ec);
    if (ec) throw std::runtime_error("cannot create " + dir.string() + ": " + ec.message());
    // Like OpenFOAM, keep an existing file and write <file>_<time>.dat
    // (writeFile). Probes (no extension) open their file anew, as OpenFOAM's
    // probes do: a run again from the same start time overwrites it.
    fs::path path = dir / (fileName + extension);
    if (!extension.empty() && fs::exists(path)) path = dir / (fileName + "_" + host.timeName() + extension);
    os_.open(path);
    if (!os_) throw std::runtime_error("cannot open " + path.string() + " for writing");
}

namespace {
std::string padded(const std::string& s, std::size_t w) {
    return s.size() >= w ? s : s + std::string(w - s.size(), ' ');
}
}  // namespace

void DatFile::header(const std::string& text) {
    os_ << "# " << padded(text, static_cast<std::size_t>(width() - 2)) << "\n";
}

void DatFile::headerValue(const std::string& key, const std::string& v) {
    os_ << "# " << padded(key, static_cast<std::size_t>(width() - 2)) << ": " << v << "\n";
}

void DatFile::columns(const std::vector<std::string>& names) {
    os_ << "# " << padded("Time", static_cast<std::size_t>(width() - 2));
    for (const auto& n : names) os_ << "\t" << padded(n, static_cast<std::size_t>(width()));
    os_ << "\n";
}

void DatFile::columnsUnpadded(const std::vector<std::string>& names) {
    os_ << "# " << padded("Time", static_cast<std::size_t>(width() - 2));
    for (const auto& n : names) os_ << "\t" << n;
    os_ << "\n";
}

void DatFile::time(const std::string& timeName) {
    // postProcess -constant: OpenFOAM's time column holds the time value,
    // 0 for constant/.
    os_ << padded(timeName == "constant" ? std::string("0") : timeName, static_cast<std::size_t>(width()));
}

std::string DatFile::fmt(double v) const {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*e", precision_, v);
    return buf;
}

std::string DatFile::fmt(const Vec3& v) const { return "(" + fmt(v.x) + " " + fmt(v.y) + " " + fmt(v.z) + ")"; }

DatFile& DatFile::operator<<(double v) {
    os_ << "\t" << fmt(v);
    return *this;
}

DatFile& DatFile::operator<<(const Vec3& v) {
    os_ << "\t" << fmt(v);
    return *this;
}

DatFile& DatFile::word(const std::string& w) {
    os_ << "\t" << w;
    return *this;
}

DatFile& DatFile::tabbed(const std::string& w) {
    os_ << "\t" << padded(w, static_cast<std::size_t>(width()));
    return *this;
}

void DatFile::endRow() { os_ << std::endl; }

// ============================================================== FunctionObject

FunctionObject::FunctionObject(Host& host, std::string name, const io::Dictionary& dict)
    : host_(host), name_(std::move(name)), dict_(dict) {
    log_ = dict.getOrDefault<bool>("log", true);
    if (const io::Entry* e = dict.findEntry("writeToFile")) {
        (void)e;
        toFile_ = dict.get<bool>("writeToFile");
    }
    // writeFile's other inherited entries: writePrecision applies to the
    // object's own files (file() below); useUserTime picks user time over
    // time for their time column, and the two are the same outside engine
    // cases. Read here so that objects that write no such file accept them.
    if (const io::Entry* e = dict.findEntry("writePrecision")) e->markUsed();
    if (dict.findEntry("useUserTime")) (void)dict.get<bool>("useUserTime");
    // Entries named _<name> are templates for ${_<name>} substitutions (as
    // in the v1912 tutorials): OpenFOAM never reads them, so neither do we.
    const std::function<void(const io::Dictionary&)> markAll = [&](const io::Dictionary& d) {
        for (const io::Entry* e : d.entries()) {
            e->markUsed();
            if (e->isDict()) markAll(e->dict());
        }
    };
    for (const io::Entry* e : dict.entries()) {
        if (e->keyword().empty() || e->keyword()[0] != '_') continue;
        e->markUsed();
        if (e->isDict()) markAll(e->dict());
    }
}

bool FunctionObject::anyPatchGroups() const {
    for (const auto& pi : host_.caseRef().meshExtras().patches)
        if (!pi.groups.empty()) return true;
    return false;
}

std::vector<label> FunctionObject::selectPatches(const std::vector<std::string>& names, bool warnMissing,
                                                 std::vector<std::string>* missing) const {
    const auto& patches = host_.context().patches();
    const auto& info = host_.caseRef().meshExtras().patches;
    bool anyGroups = false;
    for (const auto& pi : info) anyGroups = anyGroups || !pi.groups.empty();
    std::vector<bool> sel(patches.size(), false);
    for (const auto& n : names) {
        const bool isRegex = n.find_first_of(".*+?[](){}|^$\\") != std::string::npos;
        std::regex re;
        if (isRegex) re = io::foamRegex(n);
        bool any = false;
        for (std::size_t i = 0; i < patches.size(); ++i) {
            bool m = patches[i].name == n || (isRegex && std::regex_match(patches[i].name, re));
            if (!m && i < info.size()) {
                for (const auto& g : info[i].groups) m = m || g == n || (isRegex && std::regex_match(g, re));
            }
            if (m) {
                sel[i] = true;
                any = true;
            }
        }
        if (!any && missing) {
            missing->push_back(isRegex ? "\"" + n + "\"" : n);
            continue;
        }
        if (!any && warnMissing) {
            host_.log() << io::foamWarningHead() << "\n    From Foam::labelHashSet "
                           "Foam::polyBoundaryMesh::patchSet(const Foam::UList<Foam::wordRe>&, bool, bool) const\n"
                           "    in file meshes/polyMesh/polyBoundaryMesh/polyBoundaryMesh.C at line "
                        << (anyGroups ? "1112\n    Cannot find any patch or group names"
                                      : "1118\n    Cannot find any patch names")
                        << " matching " << (isRegex ? "\"" + n + "\"" : n) << "\n";
            continue;
        }
        if (!any) throw std::runtime_error("function object " + name_ + ": no patch matches \"" + n + "\"");
    }
    std::vector<label> out;
    // Empty patches have no faces in OpenFOAM (and no values here).
    for (std::size_t i = 0; i < sel.size(); ++i) {
        if (sel[i] && patches[i].type != "empty") out.push_back(static_cast<label>(i));
    }
    return out;
}

std::vector<label> FunctionObject::wallPatches() const {
    std::vector<label> out;
    const auto& patches = host_.context().patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        if (isWallPatchType(patches[i].type)) out.push_back(static_cast<label>(i));
    }
    return out;
}

void FunctionObject::writeField(const io::FieldData& data, const std::string& instance) const {
    const io::Case& c = host_.caseRef();
    // <time>/<region>/ for a region of a multi-region case.
    const std::string where = instance.empty() ? host_.timeName() : instance;
    fs::path dir = fs::path(c.dataDir()) / where;
    const std::string region = host_.regionName();
    if (!region.empty()) dir /= region;
    std::error_code ec;
    fs::create_directories(dir, ec);
    io::writeField((dir / data.name).string(), data, region.empty() ? where : where + "/" + region,
                   c.control().writeOptions());
}

// OpenFOAM's writeFile::read: writePrecision (default the controlDict's),
// writeToFile (default true) and useUserTime (default true) of the objects
// that write tables. Probes (files without extension) do not read them.
void FunctionObject::readWriteFileOptions() {
    if (writeFileRead_) return;
    writeFileRead_ = true;
    if (dict_.findEntry("writePrecision")) {
        writePrecision_ = dict_.get<int>("writePrecision");
        if (writePrecision_ < 0)
            throw std::runtime_error("functions/" + name_ + "/writePrecision: must not be negative");
    }
    writeToFile_ = dict_.getOrDefault<bool>("writeToFile", true);
    if (!dict_.getOrDefault<bool>("useUserTime", true) && host_.timeToUserTime(1.0) != 1.0)
        io::refuse("functionObjects", "functions/" + name_ + ": useUserTime false with a user time (engine) case");
}

DatFile& FunctionObject::file(const std::string& fileName, const std::string& extension, const std::string& timeDir) {
    auto it = files_.find(fileName + extension);
    if (it != files_.end()) return *it->second;
    if (!extension.empty()) readWriteFileOptions();
    // (Probes: the dictionary's writePrecision only, as main's DatFile rule.)
    const int probePrecision = dict_.found("writePrecision") ? dict_.get<int>("writePrecision") : -1;
    auto f = extension.empty()
                 ? std::make_unique<DatFile>(host_, name_, fileName, extension, timeDir, probePrecision, toFile_)
                 : std::make_unique<DatFile>(host_, name_, fileName, extension, timeDir, writePrecision_,
                                             writeToFile_ && toFile_);
    auto& ref = *f;
    files_.emplace(fileName + extension, std::move(f));
    return ref;
}

DatFile& FunctionObject::fileAtTime(const std::string& fileName, const std::string& timeDir) {
    const std::string key = fileName + ".dat@" + timeDir;
    auto it = files_.find(key);
    if (it != files_.end()) return *it->second;
    readWriteFileOptions();
    auto f =
        std::make_unique<DatFile>(host_, name_, fileName, ".dat", timeDir, writePrecision_, writeToFile_ && toFile_);
    auto& ref = *f;
    files_.emplace(key, std::move(f));
    return ref;
}

std::vector<const fv::FvOption*> Host::porosityModels() const {
    std::vector<const fv::FvOption*> out;
    if (const fv::FvOptions* o = caseOptions()) {
        for (const auto& opt : o->options()) out.push_back(opt.get());
    }
    return out;
}

bool FunctionObject::isPattern(const std::string& name) {
    return name.find_first_of(".*+?|()[]{}^$\\") != std::string::npos;
}

std::vector<std::string> FunctionObject::registeredNames() const {
    std::set<std::string> names;
    const fv::FieldRegistry& reg = host_.context().registry();
    for (const auto& kv : reg.scalarFields()) names.insert(kv.first);
    for (const auto& kv : reg.vectorFields()) names.insert(kv.first);
    for (const auto& kv : host_.functionObjectScalars) names.insert(kv.first);
    for (const auto& kv : host_.functionObjectVectors) names.insert(kv.first);
    if (host_.hasU()) names.insert(host_.U().name());
    // Solver and transport-model fields that need not be in the registry.
    for (const char* n : {"p", "p_rgh", "k",        "epsilon",  "omega",  "nut", "nuTilda", "kl",    "kt", "v2",
                          "f", "phit",  "ReThetat", "gammaInt", "alphat", "T",   "rho",     "nuSgs", "s",  "delta"}) {
        if (host_.findScalarField(n)) names.insert(n);
    }
    return {names.begin(), names.end()};
}

void FunctionObject::selectVolFields(const std::vector<std::string>& selection, std::vector<std::string>& scalars,
                                     std::vector<std::string>& vectors, const std::string& who) const {
    scalars.clear();
    vectors.clear();
    for (const std::string& f : selection) {
        if (isPattern(f)) {
            const std::regex re = io::foamRegex(f);
            // OpenFOAM's singlePhaseTransportModel registers a constant
            // laminar viscosity as the field nu; VelaCFD keeps it a number.
            // (A solid region's host has no flow and no viscosity.)
            if (host_.hasU() && !host_.compressible() && !host_.nuIsField() &&
                std::regex_match(std::string("nu"), re)) {
                io::notices().approximated(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                           who +
                                               ": the constant viscosity nu, which OpenFOAM's "
                                               "incompressible transport models write as a field, is not written");
            }
            for (const std::string& n : registeredNames()) {
                if (!std::regex_match(n, re)) continue;
                if (scalarField(n))
                    scalars.push_back(n);
                else if (vectorField(n))
                    vectors.push_back(n);
            }
        } else if (scalarField(f)) {
            scalars.push_back(f);
        } else if (vectorField(f)) {
            vectors.push_back(f);
        } else {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  who + ": field " + f + " not found");
        }
    }
    for (auto* v : {&scalars, &vectors}) {
        std::sort(v->begin(), v->end());
        v->erase(std::unique(v->begin(), v->end()), v->end());
    }
}

std::string FunctionObject::scopedName(const std::string& n) const {
    // (functionObject::scopedName: useNamePrefix, default false, since v2112)
    if (io::esiSince(2112) && !dict_.getOrDefault<bool>("useNamePrefix", false)) return n;
    return name_ + ":" + n;
}

template <class T>
const fv::VolField<T>* FunctionObject::oldTimeOf(const fv::VolField<T>* base, const std::string& name,
                                                 std::map<std::string, OldTimeCopy<T>>& cache) const {
    if (!base || base->nOldTimes() < 1) return nullptr;
    OldTimeCopy<T>& c = cache[name];
    if (!c.field) c.field = std::make_unique<fv::VolField<T>>(base->context(), name, T{}, "calculated");
    if (c.timeIndex != base->timeIndex()) {
        c.field->internal() = base->oldTime().clone();
        c.field->boundary() = base->oldTimeBoundary().clone();
        c.timeIndex = base->timeIndex();
    }
    return c.field.get();
}

const fv::volScalarField* FunctionObject::scalarField(const std::string& name) const {
    const auto it = host_.functionObjectScalars.find(name);
    if (it != host_.functionObjectScalars.end() && !host_.registersScalarField(name)) return it->second;
    if (const fv::volScalarField* f = host_.findScalarField(name)) return f;
    if (it != host_.functionObjectScalars.end()) return it->second;
    if (const fv::volScalarField* f = host_.context().registry().scalarField(name)) return f;  // readFields
    if (name.size() > 2 && name.compare(name.size() - 2, 2, "_0") == 0)
        return oldTimeOf(scalarField(name.substr(0, name.size() - 2)), name, oldScalars_);
    return nullptr;
}

const fv::volVectorField* FunctionObject::vectorField(const std::string& name) const {
    if (host_.hasU() && name == host_.U().name()) return &host_.U();
    if (const auto* rh = dynamic_cast<const RegionHost*>(&host_))
        if (const fv::volVectorField* f = rh->findRegionVectorField(name)) return f;
    const auto it = host_.functionObjectVectors.find(name);
    if (it != host_.functionObjectVectors.end()) return it->second;
    if (const fv::volVectorField* f = host_.context().registry().vectorField(name)) return f;  // readFields
    if (name.size() > 2 && name.compare(name.size() - 2, 2, "_0") == 0)
        return oldTimeOf(vectorField(name.substr(0, name.size() - 2)), name, oldVectors_);
    return nullptr;
}

void FunctionObject::publish(const fv::volScalarField& f, const io::DimensionSet* dims) const {
    host_.functionObjectScalars[f.name()] = &f;
    if (dims) host_.functionObjectDimensions[f.name()] = *dims;
}

void FunctionObject::publish(const fv::volVectorField& f, const io::DimensionSet* dims) const {
    host_.functionObjectVectors[f.name()] = &f;
    if (dims) host_.functionObjectDimensions[f.name()] = *dims;
}

void FunctionObject::publish(const fv::VolField<Tensor>& f, const io::DimensionSet* dims) const {
    host_.functionObjectTensors[f.name()] = &f;
    if (dims) host_.functionObjectDimensions[f.name()] = *dims;
}

namespace {
// Marks every keyword of `d` as read (entries VelaCFD deliberately skips,
// reported once as a whole instead of keyword by keyword).
void markAllUsed(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markAllUsed(e->dict());
    }
}
}  // namespace

io::FieldData FunctionObject::readStartField(const std::string& name) const {
    io::FieldData fd = host_.caseRef().readField(name, host_.startTimeName());
    markAllUsed(fd.boundaryField);
    markAllUsed(fd.extra);
    for (const io::PatchFieldData& pd : fd.patches) markAllUsed(pd.dict);
    return fd;
}

io::DimensionSet FunctionObject::dimensionsOf(const std::string& name) const {
    const auto it = host_.functionObjectDimensions.find(name);
    if (it != host_.functionObjectDimensions.end()) return it->second;
    // An old-time level "<field>_0" has the field's dimensions.
    if (name.size() > 2 && name.compare(name.size() - 2, 2, "_0") == 0)
        return dimensionsOf(name.substr(0, name.size() - 2));
    const io::Case& c = host_.caseRef();
    if (c.hasField(name, host_.startTimeName())) {
        // (Dimensions only: after adaptive refinement the start time's
        // file no longer fits the mesh.)
        const io::DimensionSet d = c.readFieldDimensions(name, host_.startTimeName());
        host_.functionObjectDimensions[name] = d;
        return d;
    }
    static const std::map<std::string, std::array<double, 3>> known = {
        {"U", {0, 1, -1}},         {"p", {0, 2, -2}},   {"k", {0, 2, -2}},         {"epsilon", {0, 2, -3}},
        {"omega", {0, 0, -1}},     {"nut", {0, 2, -1}}, {"nuEff", {0, 2, -1}},     {"nuTilda", {0, 2, -1}},
        {"nu", {0, 2, -1}},        {"phi", {0, 3, -1}}, {"vorticity", {0, 0, -1}}, {"Q", {0, 0, -2}},
        {"enstrophy", {0, 0, -2}}, {"rho", {1, -3, 0}}};
    io::DimensionSet d;
    // Compressible solvers: the mass flux.
    if (name == "phi" && host_.compressible()) {
        d.exponents = {1, 0, -1, 0, 0, 0, 0};
        return d;
    }
    const auto k = known.find(name);
    if (k != known.end()) d.exponents = {k->second[0], k->second[1], k->second[2], 0, 0, 0, 0};
    return d;
}

// ============================================================== FunctionObjectList

struct FunctionObjectList::Item {
    std::unique_ptr<FunctionObject> fo;
    TimeControl executeControl, writeControl;
    double timeStart = -1e300, timeEnd = 1e300;
    bool atStart = false;  // OpenFOAM 13 executeAtStart
    bool wrote = false;  // write() called once (its state entry exists)
    bool beforeTrigger = false;  // its entry came before triggerIndex
    bool exactEnd = false;  // OpenFOAM 13/14: active while time <= endTime
    // v1912 timeControl: controlMode time, trigger, timeOrTrigger or
    // timeAndTrigger (read when triggerStart is given).
    enum class Mode { time, trigger, timeOrTrigger, timeAndTrigger } mode = Mode::time;
    long long triggerStart = std::numeric_limits<int>::max(), triggerEnd = std::numeric_limits<int>::max();
    // OpenFOAM's timeControl::active: half a time step either side.
    bool active(double t, double dt, long long triggeri) const {
        const bool inTime = t >= timeStart - 0.5 * dt && t <= timeEnd + (exactEnd ? 0.0 : 0.5 * dt);
        const bool inTrigger = triggeri >= triggerStart && triggeri <= triggerEnd;
        switch (mode) {
            case Mode::trigger:
                return inTrigger;
            case Mode::timeOrTrigger:
                return inTime || inTrigger;
            case Mode::timeAndTrigger:
                return inTime && inTrigger;
            default:
                return inTime;
        }
    }
};

FunctionObjectList::FunctionObjectList(Host& host, const io::Dictionary& controlDict, bool start) : host_(host) {
    const io::Dictionary* functions = controlDict.findDict("functions");
    if (!functions) return;
    const std::string file = controlDict.sourceName();
    // The trigger index of a restart (v1912 keeps it in the state dictionary).
    {
        const std::string state =
            host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
        if (std::filesystem::exists(state)) {
            const io::Dictionary sd = io::readDictionary(state);
            if (label ti = 0; sd.readIfPresent("triggerIndex", ti)) {
                host_.triggerIndex = ti;
                // (It keeps its place in the file: OpenFOAM reads the
                // dictionary back with its order.)
                restartTrigger_ = true;
                for (const std::string& k : sd.keys()) {
                    if (k == "triggerIndex") break;
                    restartBeforeTrigger_.push_back(k);
                }
            }
        }
    }
    for (const io::Entry* e : functions->entries()) {
        e->markUsed();
        if (!e->isDict()) {
            // OpenFOAM loads a `libs` list given beside the function objects.
            if (e->keyword() == "libs" && e->isStream() && io::knownLibraries(*e)) continue;
            io::notices().ignored(file, "functions/" + e->keyword(), "not a function object dictionary");
            continue;
        }
        const io::Dictionary& d = e->dict();
        const std::string& name = e->keyword();
        // Disabled entries are not run in OpenFOAM either.
        if (!d.getOrDefault<bool>("enabled", true)) {
            markAllUsed(d);
            continue;
        }
        if (!d.found("type")) throw std::runtime_error("controlDict functions/" + name + ": missing type");
        const std::string type = d.get<std::string>("type");
        // OpenFOAM loads the implementations from `libs`; VelaCFD has its own.
        d.findEntry("libs");
        // OpenFOAM 13 functions module: `type fvModel` with a clouds model is
        // the solver's cloud.
        if (type == "fvModel" && host.runsCloudsModel()) {
            const io::Dictionary* m = d.findDict("fvModel");
            if (m && m->getOrDefault<std::string>("type", "") == "clouds") {
                markAllUsed(d);
                continue;
            }
        }
        Host* foHost = &host;
        if (type == "filmFlux") {
            // v2412 finds the film by name (surfaceFilmProperties); it runs
            // on the film's mesh.
            foHost = host.regionHost(host.filmRegionName());
            if (!foHost || host.filmRegionName().empty())
                io::refuse("functionObjects", "functions/" + name + ": filmFlux without a surface film");
        } else if (d.findEntry("region")) {
            const std::string region = d.get<std::string>("region");
            if (region != "region0") {
                // A solid region of a multi-region vtkWrite (`regions`, set
                // up by the multi-region solver) runs on the region's host.
                const bool ok = RegionHost::supports(type) || (type == "vtkWrite" && d.found("vtkWriteRegion"));
                Host* rh = ok ? host.regionHost(region) : nullptr;
                // DMD on a region that a mapFields object before it maps onto.
                if (!rh && type == "DMD")
                    if (const auto it = host.mappedRegions.find(region); it != host.mappedRegions.end())
                        rh = it->second->host.get();
                if (!rh)
                    io::refuse("functionObjectRegion", "functions/" + name + ": region " + region + " (" +
                                                           (ok ? std::string("this case has no such region")
                                                               : "a " + type + " function object in another region") +
                                                           " is not supported)");
                foHost = rh;
            }
        }
        // OpenFOAM v2412's runTimePostProcessing renders images through VTK
        // (in builds without VTK it is a stand-in that does nothing).
        // VelaCFD renders nothing: the case runs, with a notice.
        if (type == "runTimePostProcessing") {
            markAllUsed(d);
            const std::string msg =
                "runTimePostProcessing is not supported: the case runs, but VelaCFD does not render these images "
                "(ParaView can make them from the written results)";
            // Printed as it is met (not an ignored setting: -strict runs on).
            if (parallel::master())
                host.log() << "--> VelaCFD notice: " << file << ": functions/" << name << ": " << msg << "\n";
            continue;
        }
        if (type == "parProfiling") {
            // OpenFOAM v2412: reports the time spent in parallel
            // communication at the end; no effect on the results.
            markAllUsed(d);
            io::notices().add({io::NoticeKind::approximated, file, "functions/" + name,
                               "parProfiling (communication timing) is not reported", false});
            continue;
        }
        std::unique_ptr<FunctionObject> fo;
        try {
            fo = create(type, *foHost, name, d);
        } catch (const NotUsed& e) {
            if (e.keep) leftovers_.push_back(e.keep);
            markAllUsed(d);
            io::notices().ignored(file, "functions/" + name,
                                  std::string(e.what()) + "; the function object is not used");
            continue;
        }
        if (!fo) {
            markAllUsed(d);
            // The implemented types closest to the name, not all ~180.
            const std::string avail = io::closestNames(type, availableTypes());
            io::notices().ignored(file, "functions/" + name,
                                  "function object type " + type + " is not implemented and is not run (" +
                                      (avail.empty() ? std::string() : "closest: " + avail + "; ") +
                                      "docs/function-objects.md lists the implemented types)");
            continue;
        }
        // OpenFOAM Foundation #includeFunc arguments set "field" (one
        // field), "fields" and "objects" together, whichever the function
        // reads (see io/parser.cpp); OpenFOAM ignores the others. Do not
        // report those as unread when the call set them (fields and
        // objects the same list).
        if (io::foundationDialect()) {
            const io::Entry* fs = d.findEntry("fields", false, false, false);
            const io::Entry* os = d.findEntry("objects", false, false, false);
            // (The call sets only the lists the function's text names, so
            // one of fields/objects can be missing.)
            const io::Entry* list = fs ? fs : os;
            if (list && list->isStream() &&
                (!fs || !os || (os->isStream() && io::toString(fs->stream()) == io::toString(os->stream()))))
                for (const char* k : {"field", "fields", "objects"})
                    if (const io::Entry* e = d.findEntry(k, false, false, false)) e->markUsed();
        }
        auto item = std::make_unique<Item>();
        item->fo = std::move(fo);
        item->executeControl = TimeControl(d, "execute");
        item->writeControl = TimeControl(d, "write");
        // In user time (crank-angle degrees on engines), as in OpenFOAM.
        item->executeControl.toTime(host_);
        item->writeControl.toTime(host_);
        // OpenFOAM 13/14 name the window startTime and endTime, and only a
        // function object with an execute or write control has one (the
        // others are not wrapped in a timeControl); v1912 and v2412 name it
        // timeStart and timeEnd.
        const bool foundation = io::foundationDialect();
        const bool windowed = !foundation || d.found("executeControl") || d.found("writeControl") ||
                              d.found("outputControl");
        const char* startKey = foundation ? "startTime" : "timeStart";
        const char* endKey = foundation ? "endTime" : "timeEnd";
        if (windowed && d.readIfPresent(startKey, item->timeStart))
            item->timeStart = host_.userTimeToTime(item->timeStart);
        if (windowed && d.readIfPresent(endKey, item->timeEnd)) item->timeEnd = host_.userTimeToTime(item->timeEnd);
        item->exactEnd = foundation;
        if (label ts = 0; d.readIfPresent("triggerStart", ts)) {
            item->triggerStart = ts;
            if (label te = 0; d.readIfPresent("triggerEnd", te)) item->triggerEnd = te;
            const std::string m = d.get<std::string>("controlMode");
            if (m == "time") {
                item->mode = Item::Mode::time;
            } else if (m == "trigger") {
                item->mode = Item::Mode::trigger;
            } else if (m == "timeOrTrigger") {
                item->mode = Item::Mode::timeOrTrigger;
            } else if (m == "timeAndTrigger") {
                item->mode = Item::Mode::timeAndTrigger;
            } else {
                throw std::runtime_error(d.path() + "/controlMode: " + m +
                                         " (time, trigger, timeOrTrigger or timeAndTrigger)");
            }
        }
        host_.functionObjectsByName[item->fo->name()] = item->fo.get();
        const bool executeAtStart = d.getOrDefault<bool>("executeAtStart", true);
        item->atStart = io::foundationDialect() && item->fo->foundationExecuteAtStart() && executeAtStart;
        items_.push_back(std::move(item));
    }
    // OpenFOAM 13 functionObjectList::start: execute and write once (not
    // in -postProcess, which executes once per selected time).
    for (auto& it : items_)
        if (start && it->atStart && !host_.postProcessing() &&
            it->active(host_.time(), host_.deltaT(), host_.triggerIndex)) {
            if (it->executeControl.atStartTimeStep(host_)) it->fo->execute();
            if (it->writeControl.atStartTimeStep(host_)) {
                it->fo->write();
                it->wrote = true;
            }
        }
}

FunctionObjectList::~FunctionObjectList() {
    host_.functionObjectScalars.clear();
    host_.functionObjectVectors.clear();
    host_.functionObjectTensors.clear();
    host_.functionObjectSymmTensors.clear();
    host_.functionObjectDeviceSymmTensors.clear();
    host_.functionObjectDimensions.clear();
    host_.functionObjectSurfaces.clear();
    host_.functionObjectsByName.clear();
    host_.functionObjectClouds.clear();
}

void FunctionObjectList::execute() {
    const double t = host_.time();
    for (auto& it : items_) {
        // The trigger index can change during the loop (runTimeControl's
        // setTrigger), as in v1912.
        if (!it->active(t, host_.deltaT(), host_.triggerIndex)) continue;
        const bool executed = it->executeControl.check(host_);
        if (executed) it->fo->execute();
        noteTrigger();
        if (it->writeControl.check(host_)) {
            // ESI timeControl::write executes the object first when it has not
            // executed this step ("written results reflect the current
            // state"); OpenFOAM 13 does not.
            if (!executed && !io::foundationDialect()) it->fo->execute();
            it->fo->write();
            it->wrote = true;
        }
    }
    for (auto& it : items_) it->fo->afterStep();
    if (host_.writeTime() && host_.writesState()) writeState();
}

void FunctionObjectList::noteTrigger() const {
    if (triggerNoted_ || host_.triggerIndex == std::numeric_limits<int>::min()) return;
    triggerNoted_ = true;
    for (const auto& it : items_)
        it->beforeTrigger = restartTrigger_ ? std::find(restartBeforeTrigger_.begin(), restartBeforeTrigger_.end(),
                                                        it->fo->name()) != restartBeforeTrigger_.end()
                                            : it->wrote;
}

void FunctionObjectList::writeState() const {
    std::string body;
    // OpenFOAM (every version) adds triggerIndex when it is first set, after
    // the entries there by then: those made at construction, and the
    // write-time ones of the objects that had written. (A trigger read on a
    // restart keeps its place in the file read.)
    noteTrigger();
    const bool triggerSet = host_.triggerIndex != std::numeric_limits<int>::min();
    const std::string trigger = "triggerIndex    " + std::to_string(host_.triggerIndex) + ";\n";
    // v2412 keeps every object's results in one dictionary, under the sha1
    // of "results". It appears at the first execution: after the
    // dictionaries made at construction, before those written at write
    // times. (Entries are separated by blank lines.)
    std::vector<std::string> parts;
    for (const auto& it : items_)
        if (it->fo->stateAtConstruction())
            if (std::string e = it->fo->stateEntry(); !e.empty()) parts.push_back(std::move(e));
    std::string results;
    for (const auto& it : items_) results += it->fo->resultsEntry();
    if (!results.empty()) parts.push_back("cdf7e925f5746741c316f5fbcf39ad0dfca90775\n{\n" + results + "}\n");
    for (int pass = 0; pass < (triggerSet ? 2 : 1); ++pass) {
        if (pass == 1 && triggerSet) parts.push_back(trigger);
        for (const auto& it : items_)
            if (!it->fo->stateAtConstruction() && it->beforeTrigger == (pass == 0 && triggerSet))
                if (std::string e = it->fo->stateEntry(); !e.empty()) parts.push_back(std::move(e));
    }
    for (const std::string& e : parts) {
        if (!body.empty()) body += "\n";
        body += e;
    }
    // OpenFOAM v1912/v2412 write the (possibly empty) properties at every
    // write time; OpenFOAM 13 keeps no such dictionary.
    // (Decomposed runs: every processor writes the same dictionary.)
    // (postProcess and -postProcess run no runTime.write: no empty one.)
    if (body.empty() && (io::foundationDialect() || host_.postProcessing())) return;
    const std::string& tn = host_.timeName();
    io::WriteOptions opts;
    opts.precision = std::max(1, host_.caseRef().control().writePrecision);
    const std::string dir = host_.caseRef().dataDir() + "/" + tn + "/uniform/functionObjects";
    // (An empty one does not replace what an object wrote there itself:
    // thermoCoupleProbes' bead temperatures, the finite-area objects'.)
    std::error_code fec;
    if (body.empty() && std::filesystem::exists(dir + "/functionObjectProperties", fec)) return;
    std::filesystem::create_directories(dir);
    io::writeFileContents(
        dir + "/functionObjectProperties",
        io::fileHeader("dictionary", tn + "/uniform/functionObjects", "functionObjectProperties", opts) + body +
            io::fileFooter(),
        false);
}

double TimeControl::timeToNextAction(const Host& host) const {
    if (kind_ != Kind::runTime || !adjustable_ || interval_ <= 0) return 1e300;
    return double(lastIndex_ + 1) * interval_ - (host.time() - host.startTime());
}

double FunctionObjectList::timeToNextAction() const {
    double r = 1e300;
    const double t = host_.time();
    for (const auto& it : items_) {
        if (t > it->timeEnd) continue;
        r = std::min(r, std::min(it->executeControl.timeToNextAction(host_), it->writeControl.timeToNextAction(host_)));
    }
    return r;
}

double FunctionObjectList::maxDeltaT(double t, double co, double dt) const {
    double r = 1e300;
    for (const auto& it : items_) r = std::min(r, it->fo->maxDeltaT(t, co, dt));
    return r;
}

void FunctionObjectList::end() {
    for (auto& it : items_) {
        if (it->executeControl.onEnd()) it->fo->execute();
        if (it->writeControl.onEnd()) { it->fo->write(); it->wrote = true; }
        it->fo->end();
    }
}

std::vector<io::FieldData> FunctionObjectList::writeData() const {
    std::vector<io::FieldData> out;
    for (const auto& it : items_) {
        for (auto& d : it->fo->writeData()) out.push_back(std::move(d));
    }
    return out;
}

std::vector<std::string> FunctionObjectList::withoutMeshChange() const {
    std::vector<std::string> out;
    for (const auto& it : items_) {
        if (!it->fo->supportsMeshChange()) out.push_back(it->fo->name() + " (" + it->fo->type() + ")");
    }
    return out;
}

std::vector<io::FieldData> FunctionObjectList::mappedFields() const {
    std::vector<io::FieldData> out;
    for (const auto& it : items_) {
        for (auto& d : it->fo->mappedFields()) out.push_back(std::move(d));
    }
    return out;
}

void FunctionObjectList::releaseMesh() {
    for (auto& it : items_) it->fo->releaseMesh();
    // Fields the objects published are gone with the old mesh.
    host_.functionObjectScalars.clear();
    host_.functionObjectVectors.clear();
    host_.functionObjectTensors.clear();
    host_.functionObjectSymmTensors.clear();
    host_.functionObjectDeviceSymmTensors.clear();
}

void FunctionObjectList::attachMesh(const std::vector<io::FieldData>& mapped) {
    for (auto& it : items_) {
        it->fo->attachMesh();
        it->fo->setMappedFields(mapped);
    }
}

// ============================================================== factory

std::vector<std::string> availableTypes() {
    std::vector<std::string> t = {"AMIWeights",
                                  "CourantNo",
                                  "Curle",
                                  "DESModelRegions",
                                  "DMD",
                                  "Lambda2",
                                  "MachNo",
                                  "mapFields",
                                  "multiValveEngineState (OpenFOAM 13)",
                                  "ObukhovLength",
                                  "PecletNo",
                                  "Q",
                                  "Qdot (OpenFOAM 13)",
                                  "XiReactionRate",
                                  "abort",
                                  "add",
                                  "adjustTimeStepToChemistry",
                                  "age (OpenFOAM 13)",
                                  "bXiProgress (OpenFOAM 13)",
                                  "bXiQdot (OpenFOAM 14)",
                                  "blendingFactor",
                                  "cloudInfo",
                                  "checkMesh (OpenFOAM 13)",
                                  "coded",
                                  "columnAverage",
                                  "comfort (OpenFOAM 13)",
                                  "components",
                                  "continuityError",
                                  "dataCloud",
                                  "ddt",
                                  "ddt2",
                                  "derivedFields",
                                  "dsmcFields",
                                  "div",
                                  "energySpectrum",
                                  "energyTransport",
                                  "ensightWrite",
                                  "enstrophy",
                                  "externalCoupled",
                                  "extractEulerianParticles",
                                  "fieldAverage",
                                  "fieldCoordinateSystemTransform",
                                  "fieldExtents",
                                  "fieldMinMax",
                                  "fieldValueDelta",
                                  "flux",
                                  "fluidMaxDeltaT",
                                  "filmFlux",
                                  "fluxSummary",
                                  "flowType",
                                  "forceCoeffs",
                                  "forces",
                                  "propellerInfo",
                                  "grad",
                                  "heatTransferCoeff",
                                  "multiphaseInterHtcModel",
                                  "histogram",
                                  "interfaceHeight",
                                  "hydrostaticPressure",
                                  "icoUncoupledKinematicCloud",
                                  "kinematicParticleCloud",
                                  "cloudAge",
                                  "LagrangianDistribution",
                                  "cloudSurfaceDistribution",
                                  "lambVector",
                                  "LambVector",
                                  "layerAverage (OpenFOAM 13)",
                                  "cutLayerAverage (OpenFOAM 13)",
                                  "patchCutLayerAverage (OpenFOAM 13)",
                                  "power (OpenFOAM 13)",
                                  "limitFields",
                                  "patchProbes",
                                  "log (v2412)",
                                  "mag",
                                  "magSqr",
                                  "cylindrical",
                                  "log (OpenFOAM v2412)",
                                  "pow (OpenFOAM v2412)",
                                  "momentum",
                                  "momentumError",
                                  "exprField",
                                  "multiFieldValue",
                                  "multiply",
                                  "nearWallFields",
                                  "norm",
                                  "particleDistribution",
                                  "pointHistory",
                                  "pow (v2412)",
                                  "relativeVelocity (v2606)",
                                  "pressure",
                                  "probes",
                                  "processorField",
                                  "propellerInfo",
                                  "proudmanAcousticPower",
                                  "psiReactionThermoMoleFractions",
                                  "psiSpecieReactionRates",
                                  "randomise",
                                  "readFields",
                                  "removeRegisteredObject",
                                  "reference",
                                  "removeObjects",
                                  "regionSizeDistribution",
                                  "residuals",
                                  "rigidBodyForces",
                                  "rigidBodyState",
                                  "rhoReactionThermoMoleFractions",
                                  "rhoSpecieReactionRates",
                                  "runTimeControl",
                                  "scalarTransport",
                                  "phaseScalarTransport",
                                  "electricPotential",
                                  "graphFunctionObject",
                                  "foamReport",
                                  "setFlow",
                                  "setTimeStep",
                                  "setTimeStepFaRegion",
                                  "scale (OpenFOAM 13)",
                                  "sets",
                                  "sixDoFRigidBodyState",
                                  "stopAtTimeStep (OpenFOAM 13)",
                                  "solverInfo",
                                  "specieAdvectiveFlux (OpenFOAM 13)",
                                  "specieDiffusiveFlux (OpenFOAM 13)",
                                  "specieFlux (OpenFOAM 13)",
                                  "stabilityBlendingFactor",
                                  "streamLine",
                                  "streamlines (OpenFOAM 13)",
                                  "streamFunction",
                                  "subtract",
                                  "surfaceDistance",
                                  "surfaceFieldValue",
                                  "surfaceInterpolate",
                                  "surfaces",
                                  "syncObjects",
                                  "systemCall",
                                  "thermoCoupleProbes",
                                  "time (OpenFOAM 13)",
                                  "timeActivatedFileUpdate",
                                  "timeInfo",
                                  "timeStep (OpenFOAM 13)",
                                  "tr (OpenFOAM 13)",
                                  "reconstruct (OpenFOAM 13)",
                                  "turbulenceFields",
                                  "uniform (OpenFOAM 13)",
                                  "valueAverage",
                                  "binField",
                                  "volFieldValue",
                                  "vorticity",
                                  "vtkCloud",
                                  "vtkWrite",
                                  "wallBoilingProperty",
                                  "wallBoundedStreamLine",
                                  "wallHeatFlux",
                                  "wallShearStress",
                                  "writeCellCentres",
                                  "writeCellVolumes",
                                  "writeDictionary",
                                  "writeFreeSurface",
                                  "writeObjects",
                                  "yPlus",
                                  "zeroGradient"};
    return t;
}

std::unique_ptr<FunctionObject> create(const std::string& type, Host& host, const std::string& name,
                                       const io::Dictionary& dict) {
    if (type == "patchProbes") return std::make_unique<Probes>(host, name, dict, true);
    if (type == "runTimeControl") return std::make_unique<RunTimeControl>(host, name, dict);
    if (type == "fieldExtents") return std::make_unique<FieldExtents>(host, name, dict);
    if (type == "interfaceHeight" && !io::foundationDialect())
        return std::make_unique<InterfaceHeight>(host, name, dict);
    if (type == "histogram") return std::make_unique<Histogram>(host, name, dict);
    if (type == "regionSizeDistribution") return std::make_unique<RegionSizeDistribution>(host, name, dict);
    if (type == "stabilityBlendingFactor") return std::make_unique<StabilityBlendingFactor>(host, name, dict);
    if (type == "systemCall") return std::make_unique<SystemCall>(host, name, dict);
    if (type == "syncObjects") return std::make_unique<SyncObjects>(host, name, dict);
    if (type == "adjustTimeStepToChemistry") return std::make_unique<AdjustTimeStepToChemistry>(host, name, dict);
    if (type == "mapFields") return std::make_unique<MapFields>(host, name, dict);
    if (type == "AMIWeights") return std::make_unique<AMIWeights>(host, name, dict);
    if (type == "energySpectrum") return std::make_unique<EnergySpectrum>(host, name, dict);
    if (type == "thermoCoupleProbes") return std::make_unique<ThermoCoupleProbes>(host, name, dict);
    if (type == "limitFields") return std::make_unique<LimitFields>(host, name, dict);
    if (type == "reference") return std::make_unique<Reference>(host, name, dict);
    if (type == "hydrostaticPressure") return std::make_unique<HydrostaticPressure>(host, name, dict);
    if (type == "momentum") return std::make_unique<Momentum>(host, name, dict);
    if (type == "abort") return std::make_unique<Abort>(host, name, dict);
    if (type == "setTimeStep") return std::make_unique<SetTimeStep>(host, name, dict);
    if (type == "setTimeStepFaRegion") return std::make_unique<SetTimeStepFaRegion>(host, name, dict);
    if (type == "fluidMaxDeltaT") return std::make_unique<FluidMaxDeltaT>(host, name, dict);
    if (type == "fieldCoordinateSystemTransform")
        return std::make_unique<FieldCoordinateSystemTransform>(host, name, dict);
    if (type == "processorField") return std::make_unique<ProcessorField>(host, name, dict);
    if (type == "surfaceDistance") return std::make_unique<SurfaceDistance>(host, name, dict);
    if (type == "blendingFactor") return std::make_unique<BlendingFactor>(host, name, dict);
    if (type == "nearWallFields") return std::make_unique<NearWallFields>(host, name, dict);
    if (type == "streamFunction") return std::make_unique<StreamFunction>(host, name, dict);
    if (type == "vtkWrite") return std::make_unique<VtkWrite>(host, name, dict);
    if (type == "setFlow") return std::make_unique<SetFlow>(host, name, dict);
    if (type == "valueAverage") return std::make_unique<ValueAverage>(host, name, dict);
    if (type == "binField") return std::make_unique<BinField>(host, name, dict);
    if (type == "writeDictionary") return std::make_unique<WriteDictionary>(host, name, dict);
    if (type == "heatTransferCoeff") return std::make_unique<HeatTransferCoeff>(host, name, dict);
    if (type == "multiphaseInterHtcModel") return std::make_unique<HeatTransferCoeff>(host, name, dict, true);
    if (type == "DESModelRegions") return std::make_unique<DESModelRegions>(host, name, dict);
    if (type == "fluxSummary") return std::make_unique<FluxSummary>(host, name, dict);
    if (type == "proudmanAcousticPower") return std::make_unique<ProudmanAcousticPower>(host, name, dict);
    if (type == "psiReactionThermoMoleFractions") return std::make_unique<MoleFractions>(host, name, dict, false);
    if (type == "rhoReactionThermoMoleFractions") return std::make_unique<MoleFractions>(host, name, dict, true);
    if (type == "XiReactionRate") return std::make_unique<XiReactionRate>(host, name, dict);
    if (type == "Qdot") return std::make_unique<Qdot13>(host, name, dict);
    if (type == "layerAverage") return std::make_unique<LayerAverage13>(host, name, dict);
    if (type == "cutLayerAverage") return std::make_unique<CutLayerAverage13>(host, name, dict);
    if (type == "patchCutLayerAverage") return std::make_unique<PatchCutLayerAverage13>(host, name, dict);
    if (type == "power") return std::make_unique<Power13>(host, name, dict);
    if (type == "uniform")
        return std::make_unique<FieldExpression13>(host, name, dict, FieldExpression13::Kind::uniform);
    if (type == "tr") return std::make_unique<FieldExpression13>(host, name, dict, FieldExpression13::Kind::tr);
    if (type == "reconstruct" && io::foundationDialect())
        return std::make_unique<FieldExpression13>(host, name, dict, FieldExpression13::Kind::reconstruct);
    if (type == "multiply")
        return std::make_unique<FieldExpression13>(host, name, dict, FieldExpression13::Kind::multiply);
    if (type == "bXiProgress") return std::make_unique<BXiProgress13>(host, name, dict);
    if (type == "bXiQdot") return std::make_unique<BXiQdot14>(host, name, dict);
    if (type == "heatFlux" && io::foundationDialect()) return std::make_unique<HeatFlux13>(host, name, dict);
    if (type == "specieFlux" || type == "specieAdvectiveFlux" || type == "specieDiffusiveFlux")
        return std::make_unique<SpecieFlux13>(host, name, dict, type);
    if (type == "extractEulerianParticles") return std::make_unique<ExtractEulerianParticles>(host, name, dict);
    if (type == "cloudInfo") return std::make_unique<CloudInfo>(host, name, dict);
    if (type == "coded") return std::make_unique<CodedFunctionObject>(host, name, dict);
    if (type == "dsmcFields") return std::make_unique<DsmcFields>(host, name, dict);
    if (type == "dataCloud") return std::make_unique<DataCloud>(host, name, dict);
    if (type == "vtkCloud") return std::make_unique<VtkCloud>(host, name, dict);
    if (type == "particleDistribution") return std::make_unique<ParticleDistribution>(host, name, dict);
    if (type == "icoUncoupledKinematicCloud") return std::make_unique<IcoUncoupledKinematicCloud>(host, name, dict);
    if (type == "kinematicParticleCloud") return std::make_unique<KinematicParticleCloud>(host, name, dict);
    if (type == "cloudAge") return std::make_unique<CloudAge>(host, name, dict);
    if (type == "LagrangianDistribution") return std::make_unique<LagrangianDistribution>(host, name, dict);
    if (type == "cloudSurfaceDistribution") return std::make_unique<CloudSurfaceDistribution>(host, name, dict);
    if (type == "psiSpecieReactionRates") return std::make_unique<SpecieReactionRates>(host, name, dict, false);
    if (type == "rhoSpecieReactionRates") return std::make_unique<SpecieReactionRates>(host, name, dict, true);
    if (type == "timeActivatedFileUpdate") return std::make_unique<TimeActivatedFileUpdate>(host, name, dict);
    if (type == "removeRegisteredObject") return std::make_unique<RemoveRegisteredObject>(host, name, dict);
    if (type == "fieldValueDelta") return std::make_unique<FieldValueDelta>(host, name, dict);
    if (type == "Curle") return std::make_unique<Curle>(host, name, dict);
    if (type == "randomise") return std::make_unique<Randomise>(host, name, dict);
    if (type == "columnAverage") return std::make_unique<ColumnAverage>(host, name, dict);
    if (type == "energyTransport") return std::make_unique<EnergyTransport>(host, name, dict);
    if (type == "ensightWrite") return std::make_unique<EnsightWrite>(host, name, dict);
    if (type == "ddt") return std::make_unique<TimeDerivative>(host, name, dict, false);
    if (type == "ddt2") return std::make_unique<TimeDerivative>(host, name, dict, true);
    if (type == "zeroGradient") return std::make_unique<ZeroGradient>(host, name, dict);
    if (type == "relativeVelocity" && !io::foundationDialect() && io::esiVersion() >= 2412)
        return std::make_unique<RelativeVelocity>(host, name, dict);
    if (type == "surfaceInterpolate") return std::make_unique<SurfaceInterpolate>(host, name, dict);
    if (type == "flux") return std::make_unique<Flux>(host, name, dict);
    if (type == "filmFlux") return std::make_unique<FilmFlux>(host, name, dict);
    if (type == "continuityError") return std::make_unique<ContinuityError>(host, name, dict);
    if (type == "timeInfo") return std::make_unique<TimeInfo>(host, name, dict);
    if (type == "time") return std::make_unique<TimeInfo>(host, name, dict, true);
    if (type == "timeStep" && io::foundationDialect()) return std::make_unique<TimeStep13>(host, name, dict);
    if (type == "pointHistory") return std::make_unique<PointHistory>(host, name, dict);
    if (type == "writeFreeSurface") return std::make_unique<WriteFreeSurface>(host, name, dict);
    if (type == "sizeDistribution") return std::make_unique<SizeDistribution>(host, name, dict);
    if (type == "populationBalanceSizeDistribution")
        return std::make_unique<PopulationBalanceSizeDistribution13>(host, name, dict);
    if (type == "phaseForces") return std::make_unique<PhaseForces>(host, name, dict);
    if (type == "wallBoilingProperty") return std::make_unique<WallBoilingProperty13>(host, name, dict);
    if (type == "phaseMap") return std::make_unique<PhaseMap13>(host, name, dict);
    if (type == "removeObjects") return std::make_unique<RemoveObjects13>(host, name, dict);
    if (type == "forces") return std::make_unique<Forces>(host, name, dict, false);
    if (type == "propellerInfo") return std::make_unique<PropellerInfo>(host, name, dict);
    if (type == "rigidBodyForces") return std::make_unique<Forces>(host, name, dict, false, true);
    if (type == "DMD") return newDmd(host, name, dict);
    if (type == "sixDoFRigidBodyState") return std::make_unique<SixDoFRigidBodyState>(host, name, dict);
    if (type == "rigidBodyState") return std::make_unique<RigidBodyState>(host, name, dict);
    if (type == "checkMesh" && io::foundationDialect()) return std::make_unique<CheckMesh13>(host, name, dict);
    if (type == "stopAtTimeStep" && io::foundationDialect())
        return std::make_unique<StopAtTimeStep13>(host, name, dict);
    if (type == "multiValveEngineState" && io::foundationDialect())
        return std::make_unique<MultiValveEngineState13>(host, name, dict);
    if (type == "forceCoeffs") return std::make_unique<Forces>(host, name, dict, true);
    if (type == "scalarTransport") return std::make_unique<ScalarTransport>(host, name, dict);
    if (type == "phaseScalarTransport" && io::foundationDialect())
        return std::make_unique<PhaseScalarTransport>(host, name, dict);
    if (type == "electricPotential") return std::make_unique<ElectricPotential>(host, name, dict);
    if (type == "graphFunctionObject") return std::make_unique<GraphFunctionObject>(host, name, dict);
    if (type == "foamReport") return std::make_unique<FoamReport>(host, name, dict);
    if (type == "age") return std::make_unique<Age>(host, name, dict);
    if (type == "comfort") return std::make_unique<Comfort>(host, name, dict);
    if (type == "solverInfo") return std::make_unique<SolverInfo>(host, name, dict, false);
    if (type == "residuals") return std::make_unique<SolverInfo>(host, name, dict, true);
    if (type == "yPlus") return std::make_unique<WallFunctionObject>(host, name, dict, WallFunctionObject::Kind::yPlus);
    if (type == "externalCoupled") return std::make_unique<ExternalCoupledFunctionObject>(host, name, dict);
    if (type == "wallHeatFlux") {
        return std::make_unique<WallFunctionObject>(host, name, dict, WallFunctionObject::Kind::wallHeatFlux);
    }
    if (type == "wallShearStress") {
        return std::make_unique<WallFunctionObject>(host, name, dict, WallFunctionObject::Kind::wallShearStress);
    }
    if (type == "surfaces") return std::make_unique<Surfaces>(host, name, dict);
    if (type == "streamLine") return std::make_unique<StreamLine>(host, name, dict);
    if (type == "streamlines" && io::foundationDialect()) return std::make_unique<StreamlinesOF13>(host, name, dict);
    if (type == "interfaceHeight" && io::foundationDialect())
        return std::make_unique<InterfaceHeightOF13>(host, name, dict);
    if (type == "wallBoundedStreamLine") return std::make_unique<WallBoundedStreamLine>(host, name, dict);
    if (type == "sets") {
        if (io::foundationDialect()) return std::make_unique<SetsOF13>(host, name, dict);
        return std::make_unique<Sets>(host, name, dict);
    }
    if (type == "fieldMinMax") return std::make_unique<FieldMinMax>(host, name, dict);
    if (type == "probes") return std::make_unique<Probes>(host, name, dict);
    if (type == "surfaceFieldValue") return std::make_unique<SurfaceFieldValue>(host, name, dict);
    if (type == "fieldAverage") return std::make_unique<FieldAverage>(host, name, dict);
    if (type == "vorticity") return std::make_unique<VelocityGradientField>(host, name, dict, false);
    if (type == "momentumError") return std::make_unique<MomentumError>(host, name, dict);
    if (type == "exprField") return std::make_unique<ExprField>(host, name, dict);
    if (type == "readFields") return std::make_unique<ReadFields>(host, name, dict);
    if (type == "Q") return std::make_unique<VelocityGradientField>(host, name, dict, true);
    using FO = FieldOperation::Kind;
    if (type == "mag") return std::make_unique<FieldOperation>(host, name, dict, FO::mag);
    if (type == "cylindrical") return std::make_unique<FieldOperation>(host, name, dict, FO::cylindrical);
    if (type == "log") return std::make_unique<FieldOperation>(host, name, dict, FO::log);
    if (type == "pow") return std::make_unique<FieldOperation>(host, name, dict, FO::pow);
    if (type == "scale" && io::foundationDialect()) return std::make_unique<FieldOperation>(host, name, dict, FO::scale);
    if (type == "magSqr") return std::make_unique<FieldOperation>(host, name, dict, FO::magSqr);
    if (type == "log" && io::esiSince(2006))  // (since v2006)
        return std::make_unique<FieldOperation>(host, name, dict, FO::log);
    if (type == "pow" && io::esiSince(2006))  // (since v2006)
        return std::make_unique<FieldOperation>(host, name, dict, FO::pow);
    if (type == "components") return std::make_unique<FieldOperation>(host, name, dict, FO::components);
    if (type == "add") return std::make_unique<FieldOperation>(host, name, dict, FO::add);
    if (type == "subtract") return std::make_unique<FieldOperation>(host, name, dict, FO::subtract);
    if (type == "grad") return std::make_unique<FieldOperation>(host, name, dict, FO::grad);
    if (type == "div") return std::make_unique<FieldOperation>(host, name, dict, FO::div);
    if (type == "Lambda2") return std::make_unique<FieldOperation>(host, name, dict, FO::Lambda2);
    if (type == "PecletNo") return std::make_unique<PecletNo>(host, name, dict);
    if (type == "ObukhovLength" && io::esiSince(2006)) return std::make_unique<ObukhovLength>(host, name, dict);
    if (type == "MachNo") return std::make_unique<FieldOperation>(host, name, dict, FO::MachNo);
    if (type == "derivedFields") return std::make_unique<FieldOperation>(host, name, dict, FO::derivedFields);
    if (type == "flowType") return std::make_unique<FieldOperation>(host, name, dict, FO::flowType);
    if (type == "norm") return std::make_unique<Norm>(host, name, dict);
    if (type == "lambVector" || type == "LambVector")
        return std::make_unique<FieldOperation>(host, name, dict, FO::lambVector);
    if (type == "writeCellCentres") return std::make_unique<FieldOperation>(host, name, dict, FO::cellCentres);
    if (type == "writeCellVolumes") return std::make_unique<FieldOperation>(host, name, dict, FO::cellVolumes);
    if (type == "turbulenceFields") return std::make_unique<TurbulenceFields>(host, name, dict);
    if (type == "volFieldValue") return std::make_unique<VolFieldValue>(host, name, dict);
    if (type == "multiFieldValue") return std::make_unique<MultiFieldValue>(host, name, dict);
    if (type == "CourantNo") return std::make_unique<DerivedField>(host, name, dict, DerivedField::Kind::CourantNo);
    if (type == "enstrophy") return std::make_unique<DerivedField>(host, name, dict, DerivedField::Kind::enstrophy);
    if (type == "pressure") return std::make_unique<DerivedField>(host, name, dict, DerivedField::Kind::pressure);
    if (type == "writeObjects") return std::make_unique<WriteObjects>(host, name, dict);
    return nullptr;
}

}  // namespace vela::functionObjects
