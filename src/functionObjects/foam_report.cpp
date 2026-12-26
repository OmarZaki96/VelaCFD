// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// foamReport (OpenFOAM v2412 utilityFunctionObjects): fills a text template
// (Markdown, HTML, ...) with run information at every write and writes it to
// postProcessing/<name>/<time>/<name>.<template extension>.
//
// A template key is {{name}}; names are trimmed and upper-cased, both in the
// template and in the substitution entries. A key is replaced by the first
// substitution model that has it, else by a built-in value (OF_TIME,
// OF_MESH_NCELLS, ...); a key nothing provides stays in the output in its
// cleaned form. Models: fileRegEx (last match of a regular expression in a
// text file, in the section after the last line starting with the section
// separator), dictionaryValue (an entry of a dictionary file or of a case
// dictionary), environmentVariable, userValue and functionObjectValue (a
// result another function object publishes).
#include <algorithm>
#include <array>
#include <limits>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

#include "types.hpp"
#include "vela/core/config.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;

namespace {

const std::string kBegin = "{{", kEnd = "}}";

std::string trim(const std::string& s) {
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::string cleanKey(const std::string& s) {
    std::string k = trim(s);
    for (char& c : k) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return k;
}

std::string keyify(const std::string& k) { return kBegin + k + kEnd; }

void replaceAll(std::string& s, const std::string& what, const std::string& with) {
    if (what.empty()) return;
    for (std::size_t p = s.find(what); p != std::string::npos; p = s.find(what, p + with.size()))
        s.replace(p, what.size(), with);
}

// The keys of one template line; the line is rewritten with each key in
// its cleaned form.
std::vector<std::string> lineKeys(std::string& line) {
    std::vector<std::string> keys;
    std::string out;
    std::size_t from = 0, pos = 0;
    while ((pos = line.find(kBegin, pos)) != std::string::npos) {
        out += line.substr(from, pos - from);
        const std::size_t end = line.find(kEnd, pos);
        if (end == std::string::npos) {
            from = pos;
            break;
        }
        const std::string k = cleanKey(line.substr(pos + kBegin.size(), end - pos - kBegin.size()));
        if (std::find(keys.begin(), keys.end(), k) == keys.end()) keys.push_back(k);
        out += keyify(k);
        pos = end + kEnd.size();
        from = pos;
    }
    out += line.substr(std::min(from, line.size()));
    line = out;
    return keys;
}

std::string number(double x, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*g", std::max(1, precision), x);
    return buf;
}

std::string twoDigits(int v) {
    char buf[8];
    std::snprintf(buf, sizeof buf, "%02d", v);
    return buf;
}

// OpenFOAM clock::date() and clock::clockTime() (local time).
std::string dateNow() {
    static const char* months[] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                   "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
    localtime_r(&t, &tm);
    char buf[32];
    std::snprintf(buf, sizeof buf, "%s %02d %04d", months[tm.tm_mon], tm.tm_mday, tm.tm_year + 1900);
    return buf;
}
std::string clockNow() {
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
    localtime_r(&t, &tm);
    return twoDigits(tm.tm_hour) + ":" + twoDigits(tm.tm_min) + ":" + twoDigits(tm.tm_sec);
}

// A path with OpenFOAM's <case>/<system>/<constant> tags, $FOAM_CASE and
// environment variables expanded; others are relative to the working
// directory, as OpenFOAM opens them.
std::string expandPath(const std::string& raw, const std::string& caseDir) {
    std::string p = raw;
    // (a named array: CUDA 12.6 cannot deduce a braced list's type here)
    using Tag = std::pair<std::string, std::string>;
    const std::array<Tag, 3> tags{Tag{"<case>", ""}, Tag{"<system>", "/system"}, Tag{"<constant>", "/constant"}};
    for (const auto& [tag, sub] : tags)
        if (p.rfind(tag, 0) == 0) {
            p = caseDir + sub + p.substr(tag.size());
            break;
        }
    std::string out;
    for (std::size_t i = 0; i < p.size(); ++i) {
        if (p[i] != '$') {
            out += p[i];
            continue;
        }
        const bool brace = i + 1 < p.size() && p[i + 1] == '{';
        std::size_t s = i + (brace ? 2 : 1), e = s;
        while (e < p.size() && (std::isalnum(static_cast<unsigned char>(p[e])) || p[e] == '_')) ++e;
        const std::string var = p.substr(s, e - s);
        if (var == "FOAM_CASE")
            out += caseDir;
        else if (const char* v = std::getenv(var.c_str()))
            out += v;
        i = (brace && e < p.size() && p[e] == '}') ? e : e - 1;
    }
    if (out.rfind("~/", 0) == 0)
        if (const char* home = std::getenv("HOME")) out = home + out.substr(1);
    return out;
}

// An entry's value as text (a quoted string without its quotes).
std::string entryText(const io::Entry& e) {
    const auto& s = e.stream();
    if (s.size() == 1 && (s.front().type == io::Token::Type::String || s.front().type == io::Token::Type::Word))
        return s.front().text;
    io::WriteOptions o;
    return io::renderTokens(s, o);
}

}  // namespace

FoamReport::FoamReport(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    std::string caseDir = fs::absolute(host.caseRef().dir()).lexically_normal().string();
    while (caseDir.size() > 1 && caseDir.back() == '/') caseDir.pop_back();
    precision_ = host.caseRef().control().writePrecision;
    templateFile_ = dict.get<std::string>("template");
    debugKeys_ = dict.getOrDefault<bool>("debugKeys", false);
    const fs::path tp(templateFile_);
    extension_ = tp.extension().string();
    if (!dict.isDict("substitutions")) throw std::runtime_error(dict.path() + ": substitutions dictionary expected");
    const io::Dictionary& subs = dict.subDict("substitutions");
    for (const io::Entry* e : subs.entries()) {
        if (!e->isDict())
            throw std::runtime_error(subs.path() + ": Substitution models must be provided in dictionary format");
        e->markUsed();
        const io::Dictionary& d = e->dict();
        Model m;
        m.type = d.get<std::string>("type");
        if (m.type == "fileRegEx") {
            m.path = d.get<std::string>("path");
            m.sectionSeparator = d.getOrDefault<std::string>("sectionSeparator", "Time =");
            m.separator = d.getOrDefault<std::string>("matchSeparator", " ");
            m.lastMatch = d.getOrDefault<bool>("lastMatch", true);
        } else if (m.type == "dictionaryValue") {
            if (d.found("object") && d.found("path"))
                throw std::runtime_error(d.path() + ": Specify either 'object' or 'path' but not both");
            if (d.found("object")) {
                m.object = d.get<std::string>("object");
                const std::string region = d.getOrDefault<std::string>("region", "region0");
                if (region != "region0")
                    io::refuse("functionObjects", d.path() + "/region: dictionaryValue on region " + region);
            }
            if (d.found("path")) m.path = expandPath(d.get<std::string>("path"), caseDir);
            m.separator = d.getOrDefault<std::string>("separator", " ");
        } else if (m.type == "functionObjectValue") {
            m.object = d.get<std::string>("functionObject");
            d.getOrDefault<bool>("debugValues", false);
        } else if (m.type != "environmentVariable" && m.type != "userValue") {
            io::refuse("functionObjects", d.path() + "/type: substitution model " + m.type +
                                              " (fileRegEx, dictionaryValue, environmentVariable, "
                                              "functionObjectValue and userValue are supported)");
        }
        const io::Dictionary& ed = d.subDict("entries");
        for (const io::Entry* x : ed.entries()) {
            x->markUsed();
            m.entries[cleanKey(x->keyword())] = entryText(*x);
        }
        models_.push_back(std::move(m));
    }

    // The template, read once (keys collected line by line).
    const std::string tf = expandPath(templateFile_, caseDir);
    std::ifstream is(tf);
    if (!is) throw std::runtime_error(dict.path() + "/template: Unable to open file " + tf);
    std::string line;
    while (std::getline(is, line)) {
        for (const std::string& k : lineKeys(line)) {
            auto it = std::find_if(keys_.begin(), keys_.end(), [&](const Key& x) { return x.name == k; });
            if (it == keys_.end()) {
                Key nk;
                nk.name = k;
                for (std::size_t i = 0; i < models_.size(); ++i)
                    if (models_[i].entries.count(k)) {
                        nk.model = static_cast<int>(i);
                        break;
                    }
                keys_.push_back(nk);
                it = keys_.end() - 1;
            }
            it->lines.push_back(lines_.size());
        }
        lines_.push_back(line);
    }
    // OpenFOAM's reader also gives the (empty) text after the last line
    // break as a line.
    lines_.emplace_back();

    // The built-ins fixed at the start.
    char host_[256] = {};
    if (gethostname(host_, sizeof host_ - 1) != 0) host_[0] = '\0';
    builtins_["OF_HOST"] = host_;
    builtins_["OF_PROC_ZERO_DIR"] = parallel::nRanks() > 1 ? "processor0" : "";
    builtins_["OF_API"] = "2412";
    builtins_["OF_PATCH"] = "";
    builtins_["OF_BUILD"] = std::string("VelaCFD-") + versionString;
    builtins_["OF_BUILD_ARCH"] = "LSB;label=32;scalar=64";
    builtins_["OF_VERSION"] = std::string("VelaCFD ") + versionString;
    builtins_["OF_DATE_START"] = dateNow();
    builtins_["OF_CLOCK_START"] = clockNow();
    const std::string app = host.caseRef().control().application;
    builtins_["OF_EXECUTABLE"] = app.empty() ? "vela" : app;
    builtins_["OF_CASE_PATH"] = caseDir;
    builtins_["OF_CASE_NAME"] = fs::path(caseDir).filename().string();
    builtins_["OF_NPROCS"] = std::to_string(std::max(1, parallel::nRanks()));

    const PolyMesh& mesh = host.polyMesh();
    long long nInternal = static_cast<long long>(mesh.nInternalFaces());
    long long nFaces = static_cast<long long>(mesh.nFaces());
    long long nBoundary = 0;
    int nPatches = 0;
    for (const Patch& p : mesh.patches) {
        if (p.type == "processor" || p.type == "processorCyclic") continue;
        nBoundary += p.size;
        ++nPatches;
    }
    std::set<std::pair<label, label>> edges;
    for (label f = 0; f < mesh.nFaces(); ++f) {
        const label* fp = mesh.face(f);
        const label n = mesh.faceSize(f);
        for (label i = 0; i < n; ++i) {
            label a = fp[i], b = fp[(i + 1) % n];
            if (a > b) std::swap(a, b);
            edges.insert({a, b});
        }
    }
    long long nEdges = static_cast<long long>(edges.size());
    long long nCells = static_cast<long long>(mesh.nCells);
    long long nPoints = static_cast<long long>(mesh.points.size());
    // (the build's largest scalar: single-precision builds too)
    constexpr scalar kHuge = std::numeric_limits<scalar>::max();
    Vec3 lo{kHuge, kHuge, kHuge}, hi{-kHuge, -kHuge, -kHuge};
    for (const Vec3& p : mesh.points) {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    if (parallel::nRanks() > 1) {
        // Processor faces count once per side, and shared points and edges
        // once per processor: the totals are approximate.
        io::notices().approximated(dict.sourceName(), "functions/" + this->name(),
                                   "foamReport in a decomposed run: face, edge and point counts add the "
                                   "processors' own counts (shared ones counted more than once)");
        nCells = parallel::sum(nCells);
        nFaces = parallel::sum(nFaces);
        nInternal = parallel::sum(nInternal);
        nBoundary = parallel::sum(nBoundary);
        nEdges = parallel::sum(nEdges);
        nPoints = parallel::sum(nPoints);
        lo = {parallel::min(lo.x), parallel::min(lo.y), parallel::min(lo.z)};
        hi = {parallel::max(hi.x), parallel::max(hi.y), parallel::max(hi.z)};
    }
    builtins_["OF_MESH_NCELLS"] = std::to_string(nCells);
    builtins_["OF_MESH_NFACES"] = std::to_string(nFaces);
    builtins_["OF_MESH_NEDGES"] = std::to_string(nEdges);
    builtins_["OF_MESH_NPOINTS"] = std::to_string(nPoints);
    builtins_["OF_MESH_NINTERNALFACES"] = std::to_string(nInternal);
    builtins_["OF_MESH_NBOUNDARYFACES"] = std::to_string(nBoundary);
    builtins_["OF_MESH_NPATCHES"] = std::to_string(nPatches);
    auto vec = [&](const Vec3& v) {
        return "(" + number(v.x, precision_) + " " + number(v.y, precision_) + " " + number(v.z, precision_) + ")";
    };
    builtins_["OF_MESH_BOUNDS_MIN"] = vec(lo);
    builtins_["OF_MESH_BOUNDS_MAX"] = vec(hi);
}

bool FoamReport::substitute(const Model& m, const std::string& key, std::string& line) const {
    const std::string& value = m.entries.at(key);
    std::string text;
    if (m.type == "userValue") {
        text = value;
    } else if (m.type == "environmentVariable") {
        const char* v = std::getenv(value.c_str());
        text = v ? v : "";
    } else if (m.type == "fileRegEx") {
        std::string path = m.path;
        for (const auto& [k, v] : builtins_) replaceAll(path, keyify(k), v);
        std::ifstream is(path);
        if (!is) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/substitutions",
                                  "foamReport: Unable to find file at " + m.path + ". Deactivating.");
            return false;
        }
        std::vector<std::string> section;
        bool started = m.sectionSeparator.empty();
        std::string l;
        while (std::getline(is, l)) {
            if (l.rfind(m.sectionSeparator, 0) == 0) {
                started = true;
                section.clear();
            }
            if (started) section.push_back(l);
        }
        const std::regex re(value);
        bool found = false;
        for (const std::string& d : section) {
            std::smatch match;
            if (!std::regex_match(d, match, re)) continue;
            text.clear();
            for (std::size_t i = 1; i < match.size(); ++i) {
                if (i > 1) text += m.separator;
                text += match[i].str();
            }
            found = !text.empty();
            if (!m.lastMatch) break;
        }
        if (!found) return false;
    } else if (m.type == "dictionaryValue") {
        const io::Dictionary* src = nullptr;
        io::Dictionary read;
        if (!m.path.empty()) {
            std::string path = m.path;
            for (const auto& [k, v] : builtins_) replaceAll(path, keyify(k), v);
            if (!fs::exists(path)) {
                io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/substitutions",
                                      "foamReport: Unable to find dictionary at " + path + ". Deactivating.");
                return false;
            }
            read = io::readDictionary(path);
            src = &read;
        } else {
            const io::Case& c = host_.caseRef();
            if (m.object == "fvSchemes")
                src = &c.fvSchemes();
            else if (m.object == "fvSolution")
                src = &c.fvSolution();
            else {
                read = io::readDictionary((fs::path(c.dir()) / "system" / m.object).string());
                src = &read;
            }
        }
        io::WriteOptions o;
        o.precision = precision_;
        if (value.empty()) {
            text = "\n{\n";
            io::writeDictionary(text, *src, 4, o);
            text += "}\n";
        } else {
            const io::Entry* e = src->findScoped(value);
            if (!e) {
                io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/substitutions",
                                      "foamReport: Unable to find entry " + value);
                return false;
            }
            if (e->isDict()) {
                std::string kw = e->keyword();
                text = kw + "\n{\n";
                io::writeDictionary(text, e->dict(), 4, o);
                text += "}\n";
            } else {
                for (const io::Token& t : e->stream()) {
                    if (!text.empty()) text += m.separator;
                    text += io::renderTokens(io::TokenList{t}, o);
                }
            }
        }
    } else if (m.type == "functionObjectValue") {
        const auto it = host_.functionObjectsByName.find(m.object);
        if (it == host_.functionObjectsByName.end()) return false;
        const auto& named = it->second->namedResults();
        const auto r = named.find(value);
        if (r == named.end() || r->second.empty()) return false;
        if (r->second.size() == 1) {
            text = number(r->second[0], precision_);
        } else {
            text = "(";
            for (std::size_t i = 0; i < r->second.size(); ++i)
                text += (i ? " " : "") + number(r->second[i], precision_);
            text += ")";
        }
    }
    replaceAll(line, keyify(key), text);
    return true;
}

void FoamReport::write() {
    if (!parallel::master()) return;
    builtins_["OF_TIME"] = host_.timeName();
    // Time::times(): the time directories and constant.
    long long nTimes = 0;
    std::error_code ec;
    for (const auto& d : fs::directory_iterator(host_.caseRef().dir(), ec)) {
        if (!d.is_directory()) continue;
        const std::string n = d.path().filename().string();
        char* end = nullptr;
        std::strtod(n.c_str(), &end);
        if (n == "constant" || (!n.empty() && end && *end == '\0')) ++nTimes;
    }
    builtins_["OF_NTIMES"] = std::to_string(nTimes);
    builtins_["OF_TIME_INDEX"] = std::to_string(host_.timeIndex());
    builtins_["OF_TIME_DELTAT"] = number(host_.deltaT(), precision_);
    builtins_["OF_DATE_NOW"] = dateNow();
    builtins_["OF_CLOCK_NOW"] = clockNow();
    builtins_["OF_NREGIONS"] = "1";
    builtins_["OF_NCLOUDS"] = "0";

    std::vector<std::string> out = lines_;
    for (const Key& k : keys_) {
        for (std::size_t li : k.lines) {
            if (k.model >= 0) {
                substitute(models_[static_cast<std::size_t>(k.model)], k.name, out[li]);
            } else if (const auto b = builtins_.find(k.name); b != builtins_.end()) {
                replaceAll(out[li], keyify(k.name), b->second);
            } else {
                io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/template",
                                      "foamReport: Unable to find substitution for " + k.name + " on line " +
                                          std::to_string(li));
            }
        }
    }
    const fs::path dir = fs::path(host_.postProcessingDir()) / name_ / host_.timeName();
    fs::create_directories(dir);
    fs::path path = dir / (name_ + extension_);
    if (fs::exists(path)) path = dir / (name_ + "_" + host_.timeName() + extension_);
    std::ofstream os(path);
    if (!os) throw std::runtime_error("cannot open " + path.string() + " for writing");
    for (const std::string& l : out) os << l << "\n";
    if (debugKeys_) {
        os << "Model keys:\n";
        for (const Model& m : models_) {
            os << m.type << ":";
            std::vector<std::string> ks;
            for (const auto& [k, v] : m.entries) ks.push_back(k);
            os << ks.size() << "(";
            for (std::size_t i = 0; i < ks.size(); ++i) os << (i ? " " : "") << ks[i];
            os << ")\n";
        }
        os << "Builtins:\n";
        for (const auto& [k, v] : builtins_) os << keyify(k) << " : " << v << "\n";
    }
}

}  // namespace vela::functionObjects
