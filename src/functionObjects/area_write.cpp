// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// areaWrite (OpenFOAM v1912 src/functionObjects/utilities/areaWrite): the
// area fields of the finite-area solvers written as a surface, with the
// ensight (collated) and vtk surface writers laid out as v1912 lays them
// out.
#include "vela/functionObjects/area_write.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "ensight_file.hpp"
#include "vela/fa/fa_fields.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"
#include "vtp_surface.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

constexpr double kRootSmall = 1.0e-7 * 0.316227766016838;  // sqrt(1e-15), as v1912 ROOTSMALL
constexpr double kVGreat = 1.0e300;

std::string num(double v, int precision) {
    std::string s;
    io::appendScalar(s, v, precision);
    return s;
}

// "keyword" padded to OpenFOAM's 16-character keyword column.

std::string pad(const std::string& key) { return key + std::string(key.size() < 16 ? 16 - key.size() : 1, ' '); }

bool isRegex(const std::string& n) { return n.find_first_of(".*+?[](){}|^$\\") != std::string::npos; }

bool matches(const std::vector<std::string>& sel, const std::string& name) {
    for (const std::string& n : sel) {
        if (n == name) return true;
        if (isRegex(n) && std::regex_match(name, std::regex(n))) return true;
    }
    return false;
}

// ensight::VarName: the field name without the characters EnSight variable
// names cannot hold (and not starting with a digit).
std::string ensightVarName(const std::string& name) {
    std::string out;
    for (char c : name) {
        const bool wordChar = !std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' &&
                              c != ';' && c != '{' && c != '}';
        if (!wordChar) continue;
        if (std::string("!#%()*+,-.@[]^").find(c) != std::string::npos) continue;
        out += c;
    }
    if (out.empty()) throw std::runtime_error("areaWrite: field name " + name + " is empty as an EnSight variable");
    if (std::isdigit(static_cast<unsigned char>(out[0]))) out.insert(out.begin(), '_');
    return out;
}

std::string dirName(long long n) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%08lld", n);
    return buf;
}

// The writeControl of one function object (timeControl in v1912).
struct WriteControl {
    enum class Kind { timeStep, writeTime, runTime, onEnd, none } kind = Kind::timeStep;
    double interval = 1;
    long long counter = 0, lastIndex = 0;

    bool check(double time, double startTime, double deltaT, long long timeIndex, bool writeTime) {
        switch (kind) {
            case Kind::timeStep: {
                const long long n = static_cast<long long>(interval);
                return n <= 1 || timeIndex % n == 0;
            }
            case Kind::writeTime: {
                if (!writeTime) return false;
                const long long n = std::max<long long>(1, static_cast<long long>(interval));
                return ++counter % n == 0;
            }
            case Kind::runTime: {
                const long long idx = static_cast<long long>((time - startTime + 0.5 * deltaT) / interval);
                if (idx > lastIndex) {
                    lastIndex = idx;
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
};

void markTree(const io::Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const io::Entry* x : e.dict().entries()) markTree(*x);
}

}  // namespace

namespace {
// The area mesh's name: v1912 "faMesh", v2412 the region "region0".
// (the area mesh is named after its region from v2406)
std::string areaMeshName() { return io::esiSince(2406) ? "region0" : "faMesh"; }

}  // namespace

struct AreaFunctionObjects::Item {
    std::string name;
    std::string sourceFile;
    WriteControl control;
    double timeStart = -kVGreat, timeEnd = kVGreat;
    std::vector<std::string> fields;
    bool active = true;  // false: the selected area is not the faMesh
    bool ensight = true;
    bool binary = false;  // ensight format binary
    bool vtkAscii = false;
    int vtkPrecision = 6;
    bool verbose = false;
    bool missingReported = false;

    // Ensight collated state (ensightSurfaceWriter).
    bool upToDate = false;
    bool readPrevious = false;
    std::vector<double> times;
    std::vector<bool> meshes;
    std::vector<std::pair<std::string, std::string>> fieldTypes;  // name, ensight type

    // functionObjectProperties: per field its output file.
    std::vector<std::pair<std::string, std::string>> props;
};

// v2412 surfaceCourantNumber (regionFaModels).
struct AreaFunctionObjects::Courant {
    std::string name;
    std::string result = "surfaceCo", phis = "phis";
    WriteControl execute, write;
    double timeStart = -kVGreat, timeEnd = kVGreat;
    bool toFile = true, log = true;
    int precision = 6;
    bool warned = false;
    std::unique_ptr<std::ofstream> file;
};

AreaFunctionObjects::AreaFunctionObjects(const io::Case& c, const char* app, bool adjustTimeStep) : case_(c) {
    const io::ControlDict& control = c.control();
    const io::Entry* fe = control.dict.findEntry("functions");
    if (!fe || !fe->isDict()) return;
    for (const io::Entry* e : fe->dict().entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        const std::string type = d.get<std::string>("type");
        if (type == "surfaceCourantNumber") {
            e->markUsed();
            if (!d.getOrDefault<bool>("enabled", true)) continue;
            auto co = std::make_unique<Courant>();
            co->name = e->keyword();
            d.readIfPresent("result", co->result);
            d.readIfPresent("phis", co->phis);
            // rho divides only a mass flux (phis in kg/s); the finite-area
            // solvers' phis are volume fluxes.
            co->log = d.getOrDefault<bool>("log", true);
            for (const char* k : {"libs", "rho", "useUserTime", "area"}) {
                if (const io::Entry* x = d.findEntry(k)) x->markUsed();
            }
            if (const io::Entry* x = d.findEntry("region")) {
                if (d.get<std::string>("region") != "region0")
                    io::refuse(app, d.path() + ": surfaceCourantNumber region");
                x->markUsed();
            }
            co->toFile = d.getOrDefault<bool>("writeToFile", true);
            d.readIfPresent("writePrecision", co->precision);
            d.readIfPresent("timeStart", co->timeStart);
            d.readIfPresent("timeEnd", co->timeEnd);
            using K = WriteControl::Kind;
            const auto controlOf = [&](const char* key, const char* intervalKey, const char* dflt, WriteControl& wc) {
                const std::string kind = d.getOrDefault<std::string>(key, dflt);
                d.readIfPresent(intervalKey, wc.interval);
                if (kind == "timeStep") {
                    wc.kind = K::timeStep;
                } else if (kind == "writeTime" || kind == "outputTime") {
                    wc.kind = K::writeTime;
                } else if (kind == "runTime" || (kind == "adjustableRunTime" && !adjustTimeStep)) {
                    wc.kind = K::runTime;
                    if (wc.interval <= 0) io::refuse(app, d.path() + ": " + intervalKey + " " + num(wc.interval, 6));
                } else if (kind == "onEnd") {
                    wc.kind = K::onEnd;
                } else if (kind == "none") {
                    wc.kind = K::none;
                } else {
                    io::refuse(app, d.path() + ": surfaceCourantNumber " + key + " " + kind);
                }
            };
            controlOf("executeControl", "executeInterval", "timeStep", co->execute);
            controlOf("writeControl", "writeInterval", "timeStep", co->write);
            if (parallel::nRanks() > 1) io::refuse(app, "surfaceCourantNumber in a decomposed run");
            courant_.push_back(std::move(co));
            continue;
        }
        if (type != "areaWrite")
            io::refuse(app, "function object " + e->keyword() + " of type " + type +
                                " (finiteArea solvers run areaWrite and surfaceCourantNumber only)");
        e->markUsed();
        if (!d.getOrDefault<bool>("enabled", true)) continue;
        auto item = std::make_unique<Item>();
        item->name = e->keyword();
        item->sourceFile = d.sourceName();
        const std::string scope = "functions/" + item->name;
        for (const char* k : {"libs", "log"}) {
            if (const io::Entry* x = d.findEntry(k)) x->markUsed();
        }
        if (const io::Entry* x = d.findEntry("region")) {
            if (d.get<std::string>("region") != "region0") io::refuse(app, d.path() + ": areaWrite region");
            x->markUsed();
        }
        // executeControl: execute() does nothing.
        for (const char* k : {"executeControl", "executeInterval"}) {
            if (const io::Entry* x = d.findEntry(k)) x->markUsed();
        }
        std::string wc = "timeStep";
        if (!d.readIfPresent("writeControl", wc)) d.readIfPresent("outputControl", wc);
        if (!d.readIfPresent("writeInterval", item->control.interval))
            d.readIfPresent("outputInterval", item->control.interval);
        using K = WriteControl::Kind;
        if (wc == "timeStep") {
            item->control.kind = K::timeStep;
        } else if (wc == "writeTime" || wc == "outputTime") {
            item->control.kind = K::writeTime;
        } else if (wc == "runTime" || (wc == "adjustableRunTime" && !adjustTimeStep)) {
            item->control.kind = K::runTime;
            if (item->control.interval <= 0)
                io::refuse(app, d.path() + ": writeInterval " + num(item->control.interval, 6));
        } else if (wc == "onEnd") {
            item->control.kind = K::onEnd;
        } else if (wc == "none") {
            item->control.kind = K::none;
        } else {
            io::refuse(app, d.path() + ": areaWrite writeControl " + wc +
                                (wc == "adjustableRunTime" ? " with adjustTimeStep" : "") +
                                " (timeStep, writeTime, runTime, onEnd or none)");
        }
        d.readIfPresent("timeStart", item->timeStart);
        d.readIfPresent("timeEnd", item->timeEnd);
        item->verbose = d.getOrDefault<bool>("verbose", false);
        if (item->verbose)
            io::notices().approximated(item->sourceFile, scope + "/verbose",
                                       "areaWrite: verbose writes no log lines in Vela");

        // areas / area: the area mesh (v1912 has one, "faMesh"; v2412's
        // default area region is "region0").
        std::vector<std::string> areas;
        if (!d.readIfPresent("areas", areas) || areas.empty()) {
            std::string a = areaMeshName();
            d.readIfPresent("area", a);
            areas = {a};
        }
        item->active = matches(areas, areaMeshName());
        if (!item->active)
            io::notices().ignored(
                item->sourceFile, scope + "/area",
                "areaWrite: no area mesh of that name (the area mesh is " + areaMeshName() + "); nothing is written");

        item->fields = d.get<std::vector<std::string>>("fields");
        {
            std::vector<std::string> u;
            for (const std::string& f : item->fields)
                if (std::find(u.begin(), u.end(), f) == u.end()) u.push_back(f);
            item->fields = u;
        }
        const std::string format = d.get<std::string>("surfaceFormat");
        const io::Dictionary* fo = d.findDict("formatOptions");
        const io::Dictionary* opts = fo ? fo->findDict(format) : nullptr;
        if (const io::Entry* x = d.findEntry("formatOptions")) markTree(*x);
        if (format == "ensight") {
            item->ensight = true;
            // v1912's ensight writer defaults to ascii, v2412's to binary.
            // (binary from v2312's ensightSurfaceWriter)
            const std::string def = io::esiSince(2312) ? "binary" : "ascii";
            const std::string f = opts ? opts->getOrDefault<std::string>("format", def) : def;
            if (f != "ascii" && f != "binary")
                io::refuse(app, d.path() + ": ensight format " + f + " (ascii or binary)");
            item->binary = f == "binary";
            if (opts && !opts->getOrDefault<bool>("collateTimes", true))
                io::refuse(app, d.path() + ": ensight collateTimes false");
        } else if (format == "vtk") {
            item->ensight = false;
            item->vtkPrecision = control.writePrecision;
            std::string f = "binary";
            if (opts) {
                opts->readIfPresent("format", f);
                if (opts->getOrDefault<bool>("legacy", false))
                    io::refuse(app, d.path() + ": vtk legacy (XML .vtp only)");
                if (!opts->readIfPresent("precision", item->vtkPrecision))
                    opts->readIfPresent("writePrecision", item->vtkPrecision);
            }
            if (f != "ascii" && f != "binary") io::refuse(app, d.path() + ": vtk format " + f + " (ascii or binary)");
            item->vtkAscii = f == "ascii";
        } else {
            io::refuse(app, d.path() + ": areaWrite surfaceFormat " + format + " (ensight or vtk)");
        }
        if (parallel::nRanks() > 1) io::refuse(app, "areaWrite in a decomposed run");
        items_.push_back(std::move(item));
    }
}

AreaFunctionObjects::~AreaFunctionObjects() = default;

namespace {

// fieldsDict of an earlier run (ensightSurfaceWriter::readPreviousTimes):
// its times, geometry indices and fields, as this writer writes them.
bool readFieldsDict(const fs::path& path, std::vector<double>& times, std::vector<bool>& meshes,
                    std::vector<std::pair<std::string, std::string>>& fields) {
    std::ifstream is(path);
    if (!is) return false;
    std::vector<std::string> lines;
    for (std::string l; std::getline(is, l);) {
        const std::size_t c = l.find("//");
        if (c != std::string::npos) l.erase(c);
        const std::size_t a = l.find_first_not_of(" \t\r");
        if (a == std::string::npos) continue;
        l = l.substr(a, l.find_last_not_of(" \t\r") + 1 - a);
        lines.push_back(l);
    }
    // "key N ( a b ... );"
    const auto list = [](const std::string& l, const std::string& key, std::vector<std::string>& out) {
        if (l.compare(0, key.size(), key) != 0 || l.size() == key.size() || !std::isspace((unsigned char)l[key.size()]))
            return false;
        std::istringstream ss(l.substr(key.size()));
        std::string n, t;
        ss >> n >> t;
        if (t != "(") throw std::runtime_error("cannot read " + key);
        while (ss >> t && t != ");" && t != ")") out.push_back(t);
        if (static_cast<long long>(out.size()) != std::stoll(n)) throw std::runtime_error("cannot read " + key);
        return true;
    };
    std::vector<label> geom;
    bool inFields = false;
    int depth = 0;
    std::string current;
    for (const std::string& l : lines) {
        if (!inFields) {
            std::vector<std::string> v;
            if (list(l, "times", v)) {
                for (const std::string& x : v) times.push_back(std::stod(x));
            } else if (list(l, "geometry", v)) {
                for (const std::string& x : v) geom.push_back(static_cast<label>(std::stol(x)));
            } else if (l.compare(0, 6, "meshes") == 0) {
                throw std::runtime_error("fieldsDict of OpenFOAM 1906 or older (meshes)");
            } else if (l == "fields") {
                inFields = true;
            } else {
                throw std::runtime_error("unexpected line: " + l);
            }
            continue;
        }
        if (l == "{") {
            ++depth;
        } else if (l == "}") {
            if (--depth == 0) inFields = false;
        } else if (depth == 1) {
            current = l;
            fields.emplace_back(current, "");
        } else if (depth == 2 && l.compare(0, 4, "type") == 0) {
            std::string t = l.substr(4);
            t = t.substr(t.find_first_not_of(' '));
            if (!t.empty() && t.back() == ';') t.pop_back();
            if (t.size() >= 2 && t.front() == '"' && t.back() == '"') t = t.substr(1, t.size() - 2);  // v2412
            fields.back().second = t;
        }
    }
    meshes.assign(times.size(), false);
    for (label g : geom)
        if (g >= 0 && static_cast<std::size_t>(g) < meshes.size()) meshes[static_cast<std::size_t>(g)] = true;
    return true;
}

// findTimeIndex: the number of stored times below `t` (beyond ROOTSMALL).
std::size_t timeIndexOf(const std::vector<double>& times, double t) {
    std::size_t i = 0;
    while (i < times.size() && times[i] < t && std::fabs(t - times[i]) > kRootSmall) ++i;
    return i;
}

void printTimes(std::ostream& os, int set, const std::vector<double>& times, const std::vector<bool>* indices) {
    char buf[64];
    std::vector<std::size_t> idx;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (!indices || (*indices)[i]) idx.push_back(i);
    const bool all = idx.size() == times.size();
    os << "time set:               " << set << "\nnumber of steps:        " << idx.size() << "\n";
    if (all) {
        os << "filename start number:  0\nfilename increment:     1\n";
    } else {
        os << "filename numbers:\n";
        int pos = 0;
        for (std::size_t i : idx) {
            if (pos == 6) {
                os << "\n";
                pos = 0;
            }
            ++pos;
            std::snprintf(buf, sizeof(buf), " %8zu", i);
            os << buf;
        }
        os << "\n";
    }
    os << "time values:\n";
    int pos = 0;
    for (std::size_t i : idx) {
        if (pos == 6) {
            os << "\n";
            pos = 0;
        }
        ++pos;
        std::snprintf(buf, sizeof(buf), " %12.5e", times[i]);
        os << buf;
    }
    os << "\n\n";
}

}  // namespace

void AreaFunctionObjects::afterStep(const fa::FaMesh& mesh, const Step& step, const FieldSource& fields,
                                    const std::vector<std::string>& otherNames) {
    const io::ControlDict& control = case_.control();
    const double time = step.time;
    const std::string& timeName = step.timeName;
    // surfaceCourantNumber::execute and write (in the controlDict order of
    // OpenFOAM's list does not matter: neither reads the other's output).
    for (auto& cop : courant_) {
        Courant& co = *cop;
        if (time < co.timeStart || time > co.timeEnd) continue;
        const bool exec = co.execute.check(time, step.startTime, step.deltaT, step.timeIndex, step.writeTime);
        const bool wr = co.write.check(time, step.startTime, step.deltaT, step.timeIndex, step.writeTime);
        if (!exec && !wr) continue;
        const std::vector<double>* phis = nullptr;
        for (const auto& [n, v] : step.edgeFields)
            if (n == co.phis) phis = v;
        if (!phis) {
            if (!co.warned)
                io::notices().ignored(case_.control().file, "functions/" + co.name + "/phis",
                                      "surfaceCourantNumber: no edge flux field " + co.phis);
            co.warned = true;
            continue;
        }
        // 0.5 deltaT fac::edgeSum(mag(phis))/S: every edge adds to its
        // owner, an internal edge also to its neighbour.
        const std::size_t nf = static_cast<std::size_t>(mesh.nFaces());
        std::vector<double> c(nf, 0.0);
        for (std::size_t e = 0; e < mesh.owner.size(); ++e) {
            const double a = std::fabs((*phis)[e]);
            c[static_cast<std::size_t>(mesh.owner[e])] += a;
            if (e < static_cast<std::size_t>(mesh.nInternalEdges()))
                c[static_cast<std::size_t>(mesh.neighbour[e])] += a;
        }
        for (std::size_t f = 0; f < nf; ++f) c[f] = 0.5 * step.deltaT * c[f] / mesh.S[f];
        if (exec && co.log && nf > 0) {
            // (Info at the controlDict writePrecision.)
            double hi = c[0], sum = 0;
            for (double x : c) {
                hi = std::max(hi, x);
                sum += x;
            }
            const int ip = std::max(1, control.writePrecision);
            std::cout << "Surface Courant number: mean: " << num(sum / static_cast<double>(nf), ip)
                      << " max: " << num(hi, ip) << "\n";
        }
        if (exec && co.toFile && nf > 0) {
            double lo = c[0], hi = c[0], sum = 0;
            for (double x : c) {
                lo = std::min(lo, x);
                hi = std::max(hi, x);
                sum += x;
            }
            const int w = co.precision + 8;
            const auto padTo = [w](const std::string& t) {
                return t.size() < static_cast<std::size_t>(w) ? t + std::string(w - t.size(), ' ') : t;
            };
            if (!co.file) {
                const fs::path dir =
                    fs::path(case_.dataDir()) / "postProcessing" / co.name / io::timeName(step.startTime, control);
                fs::create_directories(dir);
                co.file = std::make_unique<std::ofstream>(dir / "surfaceCourantNumber.dat");
                *co.file << "# Surface Courant Number\n" << padTo("# Time");
                for (const char* t : {"min", "max", "mean"}) *co.file << '\t' << padTo(t);
                *co.file << "\n";
            }
            char buf[64];
            *co.file << padTo(timeName);
            for (double x : {lo, hi, sum / static_cast<double>(nf)}) {
                std::snprintf(buf, sizeof buf, "%.*e", co.precision, x);
                *co.file << '\t' << buf;
            }
            *co.file << "\n";
            co.file->flush();
        }
        if (wr) {
            fa::AreaField<double> f(mesh, co.result, io::DimensionSet{}, 0.0, fa::BcKind::ZeroGradient);
            f.internal = c;
            f.evaluate();
            const bool sub = fs::exists(fs::path(case_.dir()) / "system" / "finite-area");
            const std::string loc = sub ? timeName + "/finite-area" : timeName;
            const fs::path dir = fs::path(case_.dataDir()) / loc;
            fs::create_directories(dir);
            io::WriteOptions opts = control.writeOptions();
            io::writeField((dir / co.result).string(), fa::areaFieldData(f), loc, opts);
            if (co.log) std::cout << "surfaceCourantNumber " << co.name << " write: " << co.result << "\n";
        }
    }
    std::vector<AreaFieldValues> values;
    bool made = false;
    for (auto& itp : items_) {
        Item& it = *itp;
        if (time < it.timeStart || time > it.timeEnd) continue;
        if (!it.control.check(time, step.startTime, step.deltaT, step.timeIndex, step.writeTime)) continue;
        if (!made) {
            values = fields();
            made = true;
        }
        // areaWrite::write
        if (!it.active) continue;
        std::vector<const AreaFieldValues*> selected;
        for (const AreaFieldValues& f : values) {
            // No registered centres or faceAreaNormals area fields from
            // v2306 (faMesh::thisDb, NO_REGISTER).
            if (io::esiSince(2306) && (f.name == "centres" || f.name == "faceAreaNormals")) continue;
            if (matches(it.fields, f.name)) selected.push_back(&f);
        }
        std::stable_sort(selected.begin(), selected.end(), [](const AreaFieldValues* a, const AreaFieldValues* b) {
            return a->nComponents != b->nComponents ? a->nComponents < b->nComponents : a->name < b->name;
        });
        // v2212 and v2306 write the internal (dimensioned) area fields after
        // the area fields; up to v2212 the face areas S are registered.
        AreaFieldValues faceAreas;
        if (io::esiSince(2212) && !io::esiSince(2306) && matches(it.fields, "S")) {
            faceAreas.name = "S";
            faceAreas.values.assign(mesh.S.begin(), mesh.S.end());
            selected.push_back(&faceAreas);
        }
        if (!it.missingReported) {
            for (const std::string& s : it.fields) {
                bool any = false;
                for (const AreaFieldValues& f : values) any = any || matches({s}, f.name);
                for (const std::string& n : otherNames) any = any || matches({s}, n);
                if (!any) {
                    io::notices().ignored(it.sourceFile, "functions/" + it.name + "/fields/" + s,
                                          "areaWrite: no registered field matches " + s);
                    it.missingReported = true;
                }
            }
        }
        const fs::path root = fs::path(case_.dir()) / "postProcessing" / it.name;
        const int P = std::max(1, control.writePrecision);
        std::vector<Vec3> points;
        points.reserve(mesh.points.size());
        for (const fa::P3& p : mesh.points) points.emplace_back(scalar(p[0]), scalar(p[1]), scalar(p[2]));

        if (!it.ensight) {
            // vtk: postProcessing/<name>/<time>/faMesh.vtp, geometry even
            // without fields.
            const fs::path dir = root / timeName;
            fs::create_directories(dir);
            const fs::path file = dir / (areaMeshName() + ".vtp");
            std::vector<label> conn, offsets;
            for (const std::vector<label>& f : mesh.faces) {
                conn.insert(conn.end(), f.begin(), f.end());
                offsets.push_back(static_cast<label>(conn.size()));
            }
            std::vector<VtpArray> arrays;
            for (const AreaFieldValues* f : selected)
                arrays.push_back(VtpArray{f->name, static_cast<std::size_t>(f->nComponents), f->values});
            writeVtp(file, timeName, time, it.vtkPrecision, it.vtkAscii, points, conn, offsets, false, arrays);
            const std::string rel = "<case>/" + fs::relative(file, case_.dir()).generic_string();
            for (const AreaFieldValues* f : selected) {
                auto p =
                    std::find_if(it.props.begin(), it.props.end(), [&](const auto& x) { return x.first == f->name; });
                if (p == it.props.end())
                    it.props.emplace_back(f->name, rel);
                else
                    p->second = rel;
            }
            continue;
        }

        // ensight, collated times: nothing at all without fields.
        if (selected.empty()) continue;
        const fs::path dir = root / areaMeshName();
        fs::create_directories(dir);
        std::size_t ti;
        if (!it.readPrevious) {
            it.readPrevious = true;
            it.times.clear();
            it.meshes.clear();
            it.fieldTypes.clear();
            try {
                readFieldsDict(dir / "fieldsDict", it.times, it.meshes, it.fieldTypes);
            } catch (const std::exception& e) {
                io::refuse("areaWrite", (dir / "fieldsDict").string() + ": " + e.what());
            }
        }
        ti = timeIndexOf(it.times, time);
        const bool meshChanged = !it.upToDate;
        it.upToDate = true;
        if (!it.meshes.empty() && ti + 1 < it.meshes.size()) it.meshes[ti] = false;
        it.meshes.resize(ti + 1, false);
        it.times.resize(ti + 1, kVGreat);
        if (meshChanged) it.meshes[ti] = true;
        if (!(std::fabs(it.times[ti] - time) <= kRootSmall)) it.times[ti] = time;
        std::size_t geomIndex = 0;
        for (std::size_t i = 0; i < it.meshes.size(); ++i)
            if (it.meshes[i]) geomIndex = i;
        for (const AreaFieldValues* f : selected) {
            const bool known = std::any_of(it.fieldTypes.begin(), it.fieldTypes.end(),
                                           [&](const auto& x) { return x.first == f->name; });
            if (!known) it.fieldTypes.emplace_back(f->name, f->nComponents == 1 ? "scalar" : "vector");
        }

        // fieldsDict (v2412: the writer's state file, times first, quoted
        // types, no names)
        // (the writer cache from v2012: "surface writer" in its comment
        // until v2112, times at 16 digits from v2312, quoted types from v2406)
        if (io::esiSince(2012)) {
            std::string s = io::esiSince(2206) ? "// State file for writer output\n\n"
                                               : "// State file for surface writer output\n\n";
            s += pad("times") + std::to_string(it.times.size()) + " (";
            for (double t : it.times) s += " " + num(t, io::esiSince(2312) ? 16 : P);
            s += " );\n\n";
            std::string g;
            long long ng = 0;
            for (std::size_t i = 0; i < it.meshes.size(); ++i)
                if (it.meshes[i]) {
                    g += " " + std::to_string(i);
                    ++ng;
                }
            s += pad("geometry") + std::to_string(ng) + " (" + g + " );\n\nfields\n{\n";
            const std::string q = io::esiSince(2406) ? "\"" : "";
            for (const auto& [name, type] : it.fieldTypes)
                s += "    " + name + "\n    {\n        " + pad("type") + q + type + q + ";\n" +
                     (ensightVarName(name) != name ? "        " + pad("name") + ensightVarName(name) + ";\n" : "") +
                     "    }\n";
            s += "}\n\n// End\n";
            std::ofstream os(dir / "fieldsDict");
            os << s;
        } else {
            std::string s = "// Summary of Ensight fields, times\n\n";
            std::string g;
            long long ng = 0;
            for (std::size_t i = 0; i < it.meshes.size(); ++i)
                if (it.meshes[i]) {
                    g += " " + std::to_string(i);
                    ++ng;
                }
            s += pad("geometry") + std::to_string(ng) + " (" + g + " );\n\n";
            s += pad("times") + std::to_string(it.times.size()) + " (";
            for (double t : it.times) s += " " + num(t, P);
            s += " );\n\nfields\n{\n";
            for (const auto& [name, type] : it.fieldTypes) {
                s += "    " + name + "\n    {\n        " + pad("type") + type + ";\n        " + pad("name") +
                     ensightVarName(name) + ";\n    }\n";
            }
            s += "}\n";
            std::ofstream os(dir / "fieldsDict");
            os << s;
        }
        // faMesh.case
        {
            std::ostringstream os;
            const std::string mask = "data/********/";
            long long nGeom = std::count(it.meshes.begin(), it.meshes.end(), true);
            const bool allGeom = std::all_of(it.meshes.begin(), it.meshes.end(), [](bool b) { return b; });
            const int tsGeom = nGeom <= 1 ? 0 : (it.meshes.size() == it.times.size() && allGeom) ? 1 : 2;
            os << "FORMAT\ntype: ensight gold\n\nGEOMETRY\n";
            if (tsGeom)
                os << "model:  " << tsGeom << "   " << mask << "geometry\n";
            else
                os << "model:  data/" << dirName(static_cast<long long>(geomIndex)) << "/geometry\n";
            os << "\nVARIABLE\n";
            char buf[512];
            for (const auto& [name, type] : it.fieldTypes) {
                const std::string v = ensightVarName(name);
                std::snprintf(buf, sizeof(buf), "%s per element: 1  %-15s %s%s\n", type.c_str(), v.c_str(),
                              mask.c_str(), v.c_str());
                os << buf;
            }
            os << "\nTIME\n";
            printTimes(os, 1, it.times, nullptr);
            if (tsGeom == 2) printTimes(os, 2, it.times, &it.meshes);
            os << "# end\n";
            std::ofstream f(dir / (areaMeshName() + ".case"));
            f << os.str();
        }
        const fs::path dataDir = dir / "data" / dirName(static_cast<long long>(ti));
        fs::create_directories(dataDir);
        // Faces by shape (tria3, quad4, nsided), each in face order.
        std::vector<std::vector<std::size_t>> byType(3);
        for (std::size_t i = 0; i < mesh.faces.size(); ++i) {
            const std::size_t n = mesh.faces[i].size();
            byType[n == 3 ? 0 : n == 4 ? 1 : 2].push_back(i);
        }
        static const char* typeNames[] = {"tria3", "quad4", "nsided"};
        const fs::path geomFile = dir / "data" / dirName(static_cast<long long>(geomIndex)) / "geometry";
        if (!fs::exists(geomFile)) {
            fs::create_directories(geomFile.parent_path());
            ensight::File os(geomFile, it.binary);
            if (it.binary) os.str("C Binary");
            os.str("Ensight Geometry File");
            {
                int r = io::foundationDialect() ? 0 : io::esiVersion();
                if (r < 1912) r = io::v2412Dialect() ? 2412 : 1912;
                os.str("Written by OpenFOAM " + std::to_string(r));
            }
            os.str("node id assign");
            os.str("element id assign");
            if (!mesh.faces.empty()) {
                os.str("part");
                os.integer(1);
                os.str("geometry");
                os.str("coordinates");
                os.integer(static_cast<long long>(mesh.points.size()));
                for (int d = 0; d < 3; ++d)
                    for (const fa::P3& p : mesh.points) os.value(p[static_cast<std::size_t>(d)]);
                for (int k = 0; k < 3; ++k) {
                    if (byType[static_cast<std::size_t>(k)].empty()) continue;
                    os.str(typeNames[k]);
                    os.integer(static_cast<long long>(byType[static_cast<std::size_t>(k)].size()));
                    if (k == 2)
                        for (std::size_t i : byType[2]) os.integer(static_cast<long long>(mesh.faces[i].size()));
                    for (std::size_t i : byType[static_cast<std::size_t>(k)]) {
                        std::vector<label> l = mesh.faces[i];
                        for (label& x : l) ++x;
                        os.line(l);
                    }
                }
            }
        }
        for (const AreaFieldValues* f : selected) {
            ensight::File os(dataDir / ensightVarName(f->name), it.binary);
            os.str(f->nComponents == 1 ? "scalar" : "vector");
            if (!mesh.faces.empty() && !f->values.empty()) {
                os.str("part");
                os.integer(1);
                for (int k = 0; k < 3; ++k) {
                    if (byType[static_cast<std::size_t>(k)].empty()) continue;
                    os.str(typeNames[k]);
                    for (int c = 0; c < f->nComponents; ++c)
                        for (std::size_t i : byType[static_cast<std::size_t>(k)])
                            os.value(
                                f->values[i * static_cast<std::size_t>(f->nComponents) + static_cast<std::size_t>(c)]);
                }
            }
        }
        {
            std::ofstream os(dataDir / "time");
            os << "#   timestep time\n" << dirName(static_cast<long long>(ti)) << " " << num(time, P) << "\n";
        }
        const std::string rel =
            "<case>/" + fs::relative(dir / (areaMeshName() + ".case"), case_.dir()).generic_string();
        for (const AreaFieldValues* f : selected) {
            auto p = std::find_if(it.props.begin(), it.props.end(), [&](const auto& x) { return x.first == f->name; });
            if (p == it.props.end()) it.props.emplace_back(f->name, rel);
        }
    }
    if (step.writeTime) writeState(timeName);
}

void AreaFunctionObjects::end(const fa::FaMesh& mesh, const Step& step, const FieldSource& fields,
                              const std::vector<std::string>& otherNames) {
    bool any = false;
    for (auto& itp : items_) any = any || itp->control.kind == WriteControl::Kind::onEnd;
    if (!any) return;
    // Only the onEnd items write: make the others skip this call.
    std::vector<WriteControl::Kind> kinds;
    for (auto& itp : items_) {
        kinds.push_back(itp->control.kind);
        itp->control.kind =
            itp->control.kind == WriteControl::Kind::onEnd ? WriteControl::Kind::timeStep : WriteControl::Kind::none;
    }
    Step s = step;
    s.timeIndex = 0;
    s.writeTime = false;
    auto courant = std::move(courant_);  // surfaceCourantNumber has no onEnd output
    courant_.clear();
    afterStep(mesh, s, fields, otherNames);
    courant_ = std::move(courant);
    for (std::size_t i = 0; i < items_.size(); ++i) items_[i]->control.kind = kinds[i];
}

void AreaFunctionObjects::writeState(const std::string& timeName) const {
    std::string body;
    for (const auto& itp : items_) {
        if (itp->props.empty()) continue;
        if (!body.empty()) body += "\n";
        body += itp->name + "\n{\n";
        for (const auto& [field, file] : itp->props)
            body += "    " + field + "\n    {\n        " + pad("file") + "\"" + file + "\";\n    }\n";
        body += "}\n";
    }
    if (body.empty()) return;
    io::WriteOptions opts;
    opts.precision = std::max(1, case_.control().writePrecision);
    const std::string dir = case_.dataDir() + "/" + timeName + "/uniform/functionObjects";
    fs::create_directories(dir);
    io::writeFileContents(
        dir + "/functionObjectProperties",
        io::fileHeader("dictionary", timeName + "/uniform/functionObjects", "functionObjectProperties", opts) + body +
            io::fileFooter(),
        false);
}

}  // namespace vela::functionObjects
