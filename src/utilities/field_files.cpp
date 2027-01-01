// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "field_files.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <set>
#include <sstream>

#include "primitive_patch.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/create_zones.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

// Class of a field file from its header ("" if it has none).
std::string fieldClass(const std::string& path) {
    std::string text;
    try {
        text = io::readFileContents(path);
    } catch (const std::exception&) {
        return "";
    }
    static const std::regex re(R"(FoamFile\s*\{[^}]*\bclass\s+([A-Za-z0-9_:<>]+)\s*;)");
    std::smatch m;
    const std::string head = text.substr(0, std::min<std::size_t>(text.size(), 4096));
    return std::regex_search(head, m, re) ? m[1].str() : "";
}

FieldKind kindOf(const std::string& cls) {
    if (io::fieldComponents(cls) == 0) return FieldKind::other;
    if (cls.rfind("vol", 0) == 0) return FieldKind::vol;
    if (cls.rfind("surface", 0) == 0) return FieldKind::surface;
    if (cls.rfind("point", 0) == 0) return FieldKind::point;
    return FieldKind::other;
}

// Field files of a time directory: name -> class (gzipped names without .gz).
std::map<std::string, std::string> fieldsIn(const fs::path& dir, bool withOrig) {
    std::map<std::string, std::string> out;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        std::string name = e.path().filename().string();
        // Foam::readDir drops backup names: "~" or extension bak/BAK/old/save.
        if (!name.empty() && name.back() == '~') continue;
        if (const auto dot = name.rfind('.'); dot != std::string::npos && dot > 0) {
            const std::string ext = name.substr(dot + 1);
            if (ext == "bak" || ext == "BAK" || ext == "old" || ext == "save") continue;
        }
        if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
        if (!withOrig && name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) continue;
        const std::string cls = fieldClass((dir / name).string());
        if (kindOf(cls) != FieldKind::other) out[name] = cls;
    }
    return out;
}

int listComponents(const io::Token& t) {
    static const std::map<std::string, int> n = {{"List<scalar>", 1},
                                                 {"List<vector>", 3},
                                                 {"List<symmTensor>", 6},
                                                 {"List<tensor>", 9},
                                                 {"List<sphericalTensor>", 1}};
    if (t.isCompound()) {
        // An empty list ("List<scalar> 0()") by its type name.
        if (auto it = n.find(t.compound->typeName); it != n.end()) return it->second;
        return t.compound->nComponents;
    }
    if (!t.isWord()) return 0;
    auto it = n.find(t.text);
    return it == n.end() ? 0 : it->second;
}

const char* listType(int nc, const io::Token& t) {
    if (t.isCompound() && t.compound->elementType == "sphericalTensor") return "sphericalTensor";
    if (t.isWord() && t.text == "List<sphericalTensor>") return "sphericalTensor";
    switch (nc) {
        case 1:
            return "scalar";
        case 3:
            return "vector";
        case 6:
            return "symmTensor";
        default:
            return "tensor";
    }
}

std::string emptyListText(const char* type, bool binary);

std::string listText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts) {
    // (An empty list as the release writes it: "nonuniform 0()" before v2006.)
    if (v.empty()) return emptyListText(type, opts.binary);
    std::string s = "nonuniform List<" + std::string(type) + "> ";
    std::string list;
    io::appendScalarList(list, v.data(), v.size() / nc, nc, opts);
    if (!list.empty() && list.back() == '\n') list.pop_back();
    return s + list;
}

void setListEntry(io::Dictionary& d, const std::string& key, const std::vector<double>& v, int nc, const char* type,
                  const io::WriteOptions& opts) {
    if (!opts.binary || v.empty()) {
        d.setText(key, listText(v, nc, type, opts));
        return;
    }
    auto c = std::make_shared<io::CompoundList>();
    c->typeName = "List<" + std::string(type) + ">";
    c->elementType = type;
    c->nComponents = nc;
    c->data = v;
    io::Token t;
    t.type = io::Token::Type::Compound;
    t.compound = c;
    d.set(key, io::TokenList{io::Token::makeWord("nonuniform"), t});
}

std::vector<ListEntry> listEntries(const io::Dictionary& d, const char* tool) {
    std::vector<ListEntry> out;
    for (const io::Entry* e : d.entries()) {
        if (e->isDict() || e->keyword() == "value") continue;
        const io::TokenList& t = e->stream();
        if (t.size() < 2 || !t[0].isWord("nonuniform")) continue;
        // An empty list without a type ("nonuniform 0()"): a patch without
        // faces, empty on every processor too.
        if (t[1].isNumber() && t[1].number() == 0) continue;
        const int nc = listComponents(t[1]);
        if (nc == 0) {
            io::refuse(tool, d.path() + "/" + e->keyword() + ": list entries other than scalar/vector/tensor lists");
        }
        out.push_back({e->keyword(), nc, listType(nc, t[1])});
    }
    return out;
}

bool allSame(const std::vector<double>& v, int nc) {
    for (std::size_t i = static_cast<std::size_t>(nc); i < v.size(); ++i)
        if (v[i] != v[i % static_cast<std::size_t>(nc)]) return false;
    return true;
}

std::string entryText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts) {
    if (!v.empty() && allSame(v, nc)) {
        std::string s = "uniform ";
        if (nc == 1) {
            io::appendScalar(s, v[0], opts.precision);
        } else {
            s += "(";
            for (int k = 0; k < nc; ++k) {
                if (k) s += " ";
                io::appendScalar(s, v[static_cast<std::size_t>(k)], opts.precision);
            }
            s += ")";
        }
        return s;
    }
    return listText(v, nc, type, opts);
}

std::string emptyListText(const char* type, bool binary) {
    // OpenFOAM 13 keeps the list type: "nonuniform List<T> 0()".
    if (io::foundationDialect()) return std::string("nonuniform List<") + type + (binary ? "> \n0\n" : "> 0()");
    // OpenFOAM v2412 too (binary "nonuniform List<T> 0"), since v2006.
    if (io::esiSince(2006)) return std::string("nonuniform List<") + type + (binary ? "> 0" : "> 0()");
    return binary ? "nonuniform 0" : "nonuniform 0()";
}

void setFieldEntry(io::Dictionary& d, const std::string& key, const std::vector<double>& v, int nc, const char* type,
                   const io::WriteOptions& opts, bool uniformOk) {
    if (uniformOk && !v.empty() && allSame(v, nc)) {
        d.setText(key, entryText(v, nc, type, opts));
        return;
    }
    setListEntry(d, key, v, nc, type, opts);
}

std::string dictFieldText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts) {
    if (v.empty()) return emptyListText(type, opts.binary);
    if (!opts.binary) return entryText(v, nc, type, opts);
    io::WriteOptions a = opts;
    a.binary = false;
    if (allSame(v, nc)) return entryText(v, nc, type, a);
    a.precision = 17;
    return listText(v, nc, type, a);
}

// Patch types OpenFOAM writes without a value entry.
const std::set<std::string>& noValuePatchTypes() {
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

std::vector<std::string> selectTimes(const std::string& caseDir, const io::ControlDict& control, bool latest,
                                     bool noZero, const std::string& ranges) {
    const auto times = io::listTimes(caseDir);
    std::vector<std::string> out;
    if (latest) {
        if (!times.empty()) out.push_back(times.back().name);
        return out;
    }
    if (!ranges.empty()) {
        // "a", "a:b", ":b", "a:" separated by commas or spaces.
        std::string r = ranges;
        std::replace(r.begin(), r.end(), ',', ' ');
        std::vector<std::pair<double, double>> sel;
        std::size_t pos = 0;
        while (pos < r.size()) {
            while (pos < r.size() && r[pos] == ' ') ++pos;
            std::size_t end = r.find(' ', pos);
            if (end == std::string::npos) end = r.size();
            if (end > pos) {
                const std::string item = r.substr(pos, end - pos);
                const auto colon = item.find(':');
                if (colon == std::string::npos) {
                    const double v = std::stod(item);
                    sel.push_back({v, v});
                } else {
                    const std::string a = item.substr(0, colon), b = item.substr(colon + 1);
                    sel.push_back({a.empty() ? -1e300 : std::stod(a), b.empty() ? 1e300 : std::stod(b)});
                }
            }
            pos = end;
        }
        for (const auto& t : times)
            for (const auto& [a, b] : sel)
                if (t.value >= a - 1e-12 * std::max(1.0, std::abs(a)) &&
                    t.value <= b + 1e-12 * std::max(1.0, std::abs(b))) {
                    out.push_back(t.name);
                    break;
                }
        return out;
    }
    if (noZero) {
        for (const auto& t : times)
            if (t.value != 0) out.push_back(t.name);
        return out;
    }
    // Default (as decomposePar): the controlDict start time, if it exists
    // (startFrom firstTime/latestTime: the first/latest time directory).
    if (!times.empty() && (control.startFrom == "firstTime" || control.startFrom == "latestTime")) {
        out.push_back(control.startFrom == "firstTime" ? times.front().name : times.back().name);
        return out;
    }
    for (const auto& t : times)
        if (std::abs(t.value - control.startTime) <= 1e-12 * std::max(1.0, std::abs(control.startTime)))
            out.push_back(t.name);
    return out;
}

StartTime startTimeOf(const io::ControlDict& control, const std::string& caseDir) {
    if (control.startFrom != "firstTime" && control.startFrom != "latestTime")
        return {io::timeName(control.startTime, control), control.startTime};
    // Time::setControls: the startTime entry is not read; without time
    // directories (constant counts as 0) the time stays 0.
    const auto times = io::listTimes(caseDir);
    double v = 0;
    if (!times.empty()) v = control.startFrom == "firstTime" ? times.front().value : times.back().value;
    return {io::timeName(v, control), v};
}

std::vector<double> constantOf(const io::TokenList& t, int nc) {
    const std::size_t i0 = t.size() > 0 && (t[0].isWord("constant") || t[0].isWord("uniform")) ? 1 : 0;
    std::size_t i = i0;
    std::vector<double> c;
    if (i < t.size() && t[i].isPunct('(')) {
        for (++i; i < t.size() && !t[i].isPunct(')'); ++i)
            if (t[i].isNumber()) c.push_back(t[i].number());
    } else if (i < t.size() && t[i].isNumber()) {
        c.push_back(t[i].number());
    }
    if (static_cast<int>(c.size()) != nc || i0 + (nc == 1 ? 1 : static_cast<std::size_t>(nc) + 2) != t.size())
        c.clear();
    return c;
}

namespace {

double gFunction1Time = std::numeric_limits<double>::quiet_NaN();

io::TokenList scalarTokens(const io::TokenList& in) {
    io::TokenList out;
    for (const io::Token& t : in) out.push_back(t.isNumber() ? io::Token::makeScalar(t.number()) : t);
    return out;
}

// A "(x y)" / "N((x y) ...)" list of Tuple2 as v1912 writes it: the size
// first, the numbers as scalars. Empty when `ts` is not such a list.
io::TokenList tupleList(const io::TokenList& ts, std::size_t from) {
    std::size_t i = from;
    if (i < ts.size() && ts[i].isLabel()) ++i;
    if (i >= ts.size() || !ts[i].isPunct('(')) return {};
    int depth = 0, items = 0;
    std::size_t end = i;
    for (; end < ts.size(); ++end) {
        if (ts[end].isPunct('(')) {
            if (++depth == 2) ++items;
        } else if (ts[end].isPunct(')')) {
            if (--depth == 0) break;
        } else if (depth < 2) {
            return {};
        }
    }
    if (end + 1 != ts.size()) return {};
    io::TokenList out{io::Token::makeLabel(items)};
    const io::TokenList body(ts.begin() + static_cast<std::ptrdiff_t>(i), ts.end());
    const io::TokenList sb = scalarTokens(body);
    out.insert(out.end(), sb.begin(), sb.end());
    return out;
}

bool isValueTokens(const io::TokenList& t, std::size_t from, int nc) {
    const std::size_t n = t.size() - from;
    if (nc == 1) return n == 1 && t[from].isNumber();
    if (n != static_cast<std::size_t>(nc) + 2 || !t[from].isPunct('(') || !t.back().isPunct(')')) return false;
    for (std::size_t i = from + 1; i + 1 < t.size(); ++i)
        if (!t[i].isNumber()) return false;
    return true;
}

}  // namespace

void setFunction1Time(double t) { gFunction1Time = t; }

namespace {

// A unit as OpenFOAM 13 writes it back (unitConversion::write): its
// dimensions, then ": :" and the factor to SI. Named units (and prefixed
// ones) only.
std::string unitConversionText(const std::string& name, const std::string& at, const char* tool) {
    struct U {
        const char* name;
        std::array<int, 7> dims;
    };
    // [mass length time temperature moles current luminous intensity]
    static const U units[] = {
        {"m", {0, 1, 0, 0, 0, 0, 0}},     {"s", {0, 0, 1, 0, 0, 0, 0}},     {"kg", {1, 0, 0, 0, 0, 0, 0}},
        {"g", {1, 0, 0, 0, 0, 0, 0}},     {"K", {0, 0, 0, 1, 0, 0, 0}},     {"Pa", {1, -1, -2, 0, 0, 0, 0}},
        {"bar", {1, -1, -2, 0, 0, 0, 0}}, {"atm", {1, -1, -2, 0, 0, 0, 0}}, {"N", {1, 1, -2, 0, 0, 0, 0}},
        {"J", {1, 2, -2, 0, 0, 0, 0}},    {"W", {1, 2, -3, 0, 0, 0, 0}},    {"min", {0, 0, 1, 0, 0, 0, 0}},
        {"h", {0, 0, 1, 0, 0, 0, 0}},     {"hr", {0, 0, 1, 0, 0, 0, 0}},    {"day", {0, 0, 1, 0, 0, 0, 0}},
        {"l", {0, 3, 0, 0, 0, 0, 0}},     {"L", {0, 3, 0, 0, 0, 0, 0}}};
    std::string n = name;
    while (!n.empty() && n.back() == ' ') n.pop_back();
    const U* hit = nullptr;
    for (const U& u : units)
        if (n == u.name) hit = &u;
    static const char prefixes[] = "kMGcmun";
    if (!hit && n.size() > 1 && std::string(prefixes).find(n[0]) != std::string::npos)
        for (const U& u : units)
            if (n.substr(1) == u.name && std::string(u.name) != "kg") hit = &u;
    static const U userTime{"", {0, 0, 1, 0, 0, 0, 0}};
    double factor = 1;
    if (!hit && n == "CAD") hit = &userTime;
    if (!hit || !io::unitFactor(n, factor)) io::refuse(tool, at + ": the unit [" + n + "] of a table");
    if (factor == 1) io::refuse(tool, at + ": an SI unit [" + n + "] of a table");
    std::string text = "[";
    for (std::size_t k = 0; k < 7; ++k) text += (k ? " " : "") + std::to_string(hit->dims[k]);
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.15g", factor);
    return text + " : : " + buf + "]";
}

// OpenFOAM 13 Table with `format csv` (TableBase::write, then
// TableReaders::Csv::write): outOfBounds unless clamp, interpolationScheme
// unless linear, format, file, units as unit conversions, then the csv
// reader's entries; the rows are read again from the file.
io::Dictionary csvTableOf13(const io::Dictionary& C, const std::string& at, const char* tool) {
    for (const std::string& k : C.keys())
        if (k != "type" && k != "format" && k != "file" && k != "units" && k != "nHeaderLine" && k != "columns" &&
            k != "separator" && k != "mergeSeparators" && k != "outOfBounds" && k != "interpolationScheme")
            io::refuse(tool, at + ": the " + k + " entry of a csv table");
    io::Dictionary sub;
    sub.setText("type", "table");
    const std::string ob = C.getOrDefault<std::string>("outOfBounds", "clamp");
    if (ob != "clamp" && ob != "error" && ob != "warn" && ob != "repeat") io::refuse(tool, at + ": outOfBounds " + ob);
    if (ob != "clamp") sub.setText("outOfBounds", ob);
    const std::string is = C.getOrDefault<std::string>("interpolationScheme", "linear");
    if (is != "linear") io::refuse(tool, at + ": interpolationScheme " + is);
    sub.setText("format", "csv");
    sub.setText("file", "\"" + C.get<std::string>("file") + "\"");
    if (C.found("units")) {
        const io::TokenList& u = C.lookupStream("units");
        std::vector<std::string> texts;
        std::size_t k = 0;
        if (k < u.size() && u[k].isPunct('(')) ++k;
        while (k < u.size() && u[k].isPunct('[')) {
            std::string text;
            for (++k; k < u.size() && !u[k].isPunct(']'); ++k) {
                if (!u[k].isWord()) io::refuse(tool, at + ": units of a csv table other than unit names");
                text += u[k].text;
            }
            ++k;
            texts.push_back(text);
        }
        if (texts.size() != 2) io::refuse(tool, at + ": units of a csv table");
        sub.setText("units",
                    "(" + unitConversionText(texts[0], at, tool) + " " + unitConversionText(texts[1], at, tool) + ")");
    }
    sub.setText("nHeaderLine", std::to_string(C.getOrDefault<label>("nHeaderLine", 0)));
    const io::Entry* cols = C.findEntry("columns", false, false);
    if (!cols || !cols->isStream()) io::refuse(tool, at + ": a csv table without columns");
    std::string ct;
    for (const io::Token& t : cols->stream()) {
        if (t.isLabel())
            ct += (ct.empty() || ct.back() == '(' ? "" : " ") + std::to_string(t.labelValue);
        else if (t.isPunct('(') || t.isPunct(')'))
            ct += t.punct;
        else
            io::refuse(tool, at + ": csv columns");
    }
    sub.setText("columns", ct);
    sub.setText("separator", "\"" + C.getOrDefault<std::string>("separator", ",") + "\"");
    sub.setText("mergeSeparators", C.getOrDefault<bool>("mergeSeparators", false) ? "true" : "false");
    return sub;
}

}  // namespace

void writeFunction1Of13(const io::Dictionary& d, const std::string& key, int nc, io::Dictionary& out,
                        const io::WriteOptions& wo, const char* tool, const std::string& where) {
    const std::string at = where + ": " + key;
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e) io::refuse(tool, at + " missing");
    double scale = 1;  // the values' unit (a table's units entry)
    auto num = [&](double v) {
        std::string s;
        io::appendScalar(s, v * scale, wo.precision);
        return s;
    };
    // A value: a number, or nc numbers in parentheses; i advanced past it.
    double yScale = 1;  // a table's value unit (units ([x] [y])), to SI
    auto value = [&](const io::TokenList& t, std::size_t& i, std::string& text) {
        if (nc == 1) {
            if (i >= t.size() || !t[i].isNumber()) return false;
            text = num(yScale == 1 ? t[i++].number() : t[i++].number() * yScale);
            return true;
        }
        if (i + static_cast<std::size_t>(nc) + 1 >= t.size() || !t[i].isPunct('(')) return false;
        text = "(";
        for (int k = 0; k < nc; ++k) {
            if (!t[i + 1 + static_cast<std::size_t>(k)].isNumber()) return false;
            const double c = t[i + 1 + static_cast<std::size_t>(k)].number();
            text += (k ? " " : "") + num(yScale == 1 ? c : c * yScale);
        }
        if (!t[i + static_cast<std::size_t>(nc) + 1].isPunct(')')) return false;
        i += static_cast<std::size_t>(nc) + 2;
        text += ")";
        return true;
    };
    io::Dictionary sub;
    std::string type;
    io::TokenList body;  // the inline arguments, or the dictionary's list
    const io::Dictionary* C = nullptr;
    if (e->isDict()) {
        C = &e->dict();
        if (!C->found("type")) io::refuse(tool, at + ": Function1 dictionary without a type");
        type = C->get<std::string>("type");
        if (type == "table" && C->getOrDefault<std::string>("format", "foam") == "csv") {
            out.set(key, csvTableOf13(*C, at, tool));
            return;
        }
        const bool ramp = type == "linearRamp" || type == "quadraticRamp" || type == "halfCosineRamp" ||
                          type == "quarterSineRamp" || type == "quarterCosineRamp";
        if (type == "scale" || ramp) {
            io::Dictionary o;
            o.setText("type", type);
            if (ramp) {
                // Ramp::write: start then duration (start defaults to 0).
                for (const std::string& k : C->keys())
                    if (k != "type" && k != "start" && k != "duration")
                        io::refuse(tool, at + ": the " + k + " entry of a " + type + " Function1");
                if (!C->found("duration")) io::refuse(tool, at + ": a " + type + " without a duration");
                for (const char* k : {"start", "duration"}) {
                    double v = 0;
                    if (C->found(k)) {
                        const io::TokenList& t = C->lookupStream(k);
                        if (t.size() != 1 || !t[0].isNumber())
                            io::refuse(tool, at + ": a " + type + " " + k + " other than a number");
                        v = t[0].number();
                    }
                    o.setText(k, num(v));
                }
            } else {
                // Scale::write: scale and xScale (Function1s of x, xScale
                // constant 1 when not given), then value, each in its
                // dictionary written form.
                for (const std::string& k : C->keys())
                    if (k != "type" && k != "scale" && k != "xScale" && k != "value")
                        io::refuse(tool, at + ": the " + k + " entry of a scale Function1");
                if (!C->found("scale") || !C->found("value"))
                    io::refuse(tool, at + ": a scale Function1 without scale or value");
                writeFunction1Of13(*C, "scale", 1, o, wo, tool, at);
                if (C->found("xScale")) {
                    writeFunction1Of13(*C, "xScale", 1, o, wo, tool, at);
                } else {
                    io::Dictionary one;
                    one.setText("type", "constant");
                    one.setText("value", "1");
                    o.set("xScale", one);
                }
                writeFunction1Of13(*C, "value", nc, o, wo, tool, at);
            }
            out.set(key, o);
            return;
        }
        for (const std::string& k : C->keys())
            if (k != "type" && k != "values" && k != "value" && k != "coeffs" && k != "outOfBounds" &&
                k != "interpolationScheme" && !(k == "units" && type == "table"))
                io::refuse(tool, at + ": the " + k + " entry of a Function1");
        const char* lk = type == "table" ? "values" : type == "constant" || type == "uniform" ? "value" : "coeffs";
        if (const io::Entry* le = C->findEntry(lk, false, false); le && le->isStream()) body = le->stream();
    } else {
        const io::TokenList& ts = e->stream();
        if (ts.empty()) io::refuse(tool, at + ": empty Function1");
        if (!ts[0].isWord()) {
            type = "constant";
            body = ts;
        } else {
            type = ts[0].text;
            if (d.findDict(key + "Coeffs")) io::refuse(tool, at + ": a Function1 with a Coeffs dictionary");
            body.assign(ts.begin() + 1, ts.end());
        }
    }
    while (!body.empty() && body.back().isWord() && body.back().text.empty()) body.pop_back();
    // Already in this form (a utility writing its written form again).
    if (C && type == "table" && body.size() == 1 && body[0].isWord() && !body[0].text.empty() &&
        body[0].text[0] == '\n') {
        out.set(key, *C);
        return;
    }
    sub.setText("type", type);
    if (type == "zero" || type == "one") {
        if (!body.empty()) io::refuse(tool, at + ": " + type + " with arguments");
    } else if (type == "constant" || type == "uniform") {
        // (uniform: OpenFOAM 13's other name of constant, written as read.)
        // A value may carry its unit ("1.12 [m^3/min]"): OpenFOAM 13 reads
        // it into SI and writes it without the unit.
        if (!body.empty() && body.back().isPunct(']')) {
            std::size_t b = body.size() - 1;
            while (b > 0 && !body[b].isPunct('[')) --b;
            if (!body[b].isPunct('[')) io::refuse(tool, at + ": " + type + " value unit");
            std::string text;
            for (std::size_t k = b + 1; k + 1 < body.size(); ++k) {
                if (body[k].isWord())
                    text += body[k].text;
                else if (body[k].isNumber()) {
                    char nb[32];
                    std::snprintf(nb, sizeof nb, "%.17g", body[k].number());
                    text += nb;
                } else if (body[k].isPunct())
                    text += body[k].punct;
            }
            double f = 1;
            if (!io::unitFactor(text, f)) io::refuse(tool, at + ": the unit [" + text + "] of a " + type + " value");
            yScale = f;
            body.resize(b);
        }
        std::size_t i = 0;
        std::string v;
        if (!value(body, i, v) || i != body.size()) io::refuse(tool, at + ": " + type + " value of the wrong size");
        sub.setText("value", v);
    } else if (type == "table") {
        if (C) {
            const std::string ob = C->getOrDefault<std::string>("outOfBounds", "clamp");
            if (ob != "clamp" && ob != "error" && ob != "warn" && ob != "repeat")
                io::refuse(tool, at + ": outOfBounds " + ob);
            if (ob != "clamp") sub.setText("outOfBounds", ob);
            const std::string is = C->getOrDefault<std::string>("interpolationScheme", "linear");
            if (is != "linear") io::refuse(tool, at + ": interpolationScheme " + is);
        }
        // `units ([x-unit] [value-unit])`: OpenFOAM 13 reads the table into
        // SI values and arguments in user time (the arguments of a
        // Function1 of time), and writes it without the entry.
        double xScale = 1;
        if (C && C->found("units")) {
            const io::TokenList& u = C->lookupStream("units");
            std::vector<std::string> texts;
            std::size_t k = 0;
            if (k < u.size() && u[k].isPunct('(')) ++k;
            while (k < u.size() && u[k].isPunct('[')) {
                std::string text;
                for (++k; k < u.size() && !u[k].isPunct(']'); ++k) {
                    if (u[k].isWord())
                        text += u[k].text;
                    else if (u[k].isNumber())
                        text += num(u[k].number() / scale);
                    else if (u[k].isPunct())
                        text += u[k].punct;
                    text += ' ';
                }
                ++k;
                texts.push_back(text);
            }
            double fx = 1, fv = 1;
            if (texts.size() != 2 || !io::unitFactor(texts[0], fx) || !io::unitFactor(texts[1], fv))
                io::refuse(tool, at + ": units of a table");
            xScale = fx / io::userTimeUnitSeconds();
            scale = fv;
        }
        // List<Tuple2<scalar, Type>>: not contiguous, one entry per line.
        std::size_t i = 0;
        if (i < body.size() && body[i].isLabel()) ++i;
        if (i >= body.size() || !body[i].isPunct('(')) io::refuse(tool, at + ": table values");
        ++i;
        std::vector<std::string> rows;
        while (i < body.size() && !body[i].isPunct(')')) {
            std::string x, v;
            if (!body[i].isPunct('(') || i + 1 >= body.size() || !body[i + 1].isNumber())
                io::refuse(tool, at + ": table values");
            {
                const double vs = scale;
                scale = 1;
                x = num(body[i + 1].number() * xScale);
                scale = vs;
            }
            i += 2;
            if (!value(body, i, v) || i >= body.size() || !body[i].isPunct(')'))
                io::refuse(tool, at + ": table values");
            ++i;
            rows.push_back("(" + x + " " + v + ")");
        }
        if (i + 1 != body.size() || rows.empty()) io::refuse(tool, at + ": table values");
        std::string text = "\n" + std::to_string(rows.size()) + "\n(\n";
        for (const std::string& r : rows) text += r + "\n";
        sub.set("values", io::TokenList{io::Token::makeWord(text + ")\n")});  // (verbatim)
    } else if (type == "polynomial") {
        if (nc != 1) io::refuse(tool, at + ": a polynomial of a non-scalar");
        std::size_t i = 0;
        if (i < body.size() && body[i].isLabel()) ++i;
        if (i >= body.size() || !body[i].isPunct('(') || !body.back().isPunct(')'))
            io::refuse(tool, at + ": polynomial coefficients");
        std::vector<std::string> c;
        for (++i; i + 1 < body.size(); ++i) {
            if (!body[i].isNumber()) io::refuse(tool, at + ": polynomial coefficients other than scalars");
            c.push_back(num(body[i].number()));
        }
        if (c.empty() || c.size() > 10)
            io::refuse(tool, at + ": a polynomial of " + std::to_string(c.size()) + " coefficients");
        std::string text = "List<scalar> " + std::to_string(c.size()) + "(";
        for (std::size_t k = 0; k < c.size(); ++k) text += (k ? " " : "") + c[k];
        sub.setText("coeffs", text + ")");
    } else {
        io::refuse(tool, at + ": Function1 type " + type + " (OpenFOAM 13 written form)");
    }
    out.set(key, sub);
}

io::TokenList scalarTokensOf(const io::TokenList& t) { return scalarTokens(t); }

namespace {

// A dictionary as an OpenFOAM dictionary entry writes it back: the
// entries' tokens separated by spaces ("( 2 4 )", as primitiveEntry
// writes a token stream).
io::Dictionary spacedCopy(const io::Dictionary& d) {
    io::Dictionary out;
    io::WriteOptions opts;
    for (const io::Entry* e : d.entries()) {
        if (e->isDict()) {
            out.set(e->keyword(), spacedCopy(e->dict()));
            continue;
        }
        const io::TokenList& ts = e->stream();
        if (ts.size() < 2) {
            out.set(e->keyword(), ts);
            continue;
        }
        std::string text;
        for (const io::Token& t : ts) {
            if (!text.empty()) text += ' ';
            text += io::renderTokens(io::TokenList{t}, opts);
        }
        out.set(e->keyword(), io::TokenList{io::Token::makeWord(text)});  // (verbatim)
    }
    return out;
}

// OpenFOAM v2412's written form of a Function1 (Function1::writeData):
// constant/uniform "key type value;", zero/one "key type;", table and
// tableFile "key type;" then a keyCoeffs dictionary (outOfBounds and
// interpolationScheme when not the defaults, then the values or the file).
void writeFunction1Esi2412(const io::Dictionary& d, const std::string& key, int nc, io::Dictionary& out,
                           const char* tool, const std::string& where, int precision) {
    const std::string at = where + ": " + key;
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e) io::refuse(tool, at + " missing");
    auto num = [&](double v) {
        std::string s;
        io::appendScalar(s, v, precision);
        return s;
    };
    auto value = [&](const io::TokenList& t, std::size_t& i, std::string& text) {
        if (nc == 1) {
            if (i >= t.size() || !t[i].isNumber()) return false;
            text = num(t[i++].number());
            return true;
        }
        if (i + static_cast<std::size_t>(nc) + 1 >= t.size() || !t[i].isPunct('(')) return false;
        text = "(";
        for (int k = 0; k < nc; ++k) {
            if (!t[i + 1 + static_cast<std::size_t>(k)].isNumber()) return false;
            text += (k ? " " : "") + num(t[i + 1 + static_cast<std::size_t>(k)].number());
        }
        if (!t[i + static_cast<std::size_t>(nc) + 1].isPunct(')')) return false;
        i += static_cast<std::size_t>(nc) + 2;
        text += ")";
        return true;
    };
    std::string type;
    io::TokenList body;
    const io::Dictionary* C = nullptr;  // the coefficients
    if (e->isDict()) {
        C = &e->dict();
        if (!C->found("type")) io::refuse(tool, at + ": Function1 dictionary without a type");
        type = C->get<std::string>("type");
        if (const io::Entry* le = C->findEntry(type == "table" ? "values" : "value", false, false);
            le && le->isStream())
            body = le->stream();
    } else {
        const io::TokenList& ts = e->stream();
        if (ts.empty()) io::refuse(tool, at + ": empty Function1");
        if (!ts[0].isWord()) {
            type = "constant";
            body = ts;
        } else {
            type = ts[0].text;
            body.assign(ts.begin() + 1, ts.end());
            C = d.findDict(key + "Coeffs");
            if (!C) C = &d;
            if (body.empty() && type == "table")
                if (const io::Entry* le = C->findEntry("values", false, false); le && le->isStream())
                    body = le->stream();
        }
    }
    if (type == "constant" || type == "uniform") {
        std::size_t i = 0;
        std::string v;
        if (!value(body, i, v) || i != body.size()) io::refuse(tool, at + ": " + type + " value of the wrong size");
        out.setText(key, type + " " + v);
        return;
    }
    if (type == "zero" || type == "one") {
        if (!body.empty()) io::refuse(tool, at + ": " + type + " with arguments");
        out.setText(key, type);
        return;
    }
    if (type == "expression" && e->isDict()) {
        // PatchFunction1 expression (PatchExprField): its dictionary as
        // read, entries in their order (variables, functions<..>,
        // expression as a verbatim string).
        // OpenFOAM writes the entries token by token, one space apart:
        // "( 2 4 )".
        std::function<io::Dictionary(const io::Dictionary&)> spaced = [&](const io::Dictionary& in) {
            io::Dictionary o;
            for (const io::Entry* x : in.entries()) {
                if (x->isDict()) {
                    o.set(x->keyword(), spaced(x->dict()));
                    continue;
                }
                std::string text;
                for (const io::Token& t : x->stream()) text += (text.empty() ? "" : " ") + t.toString();
                io::Token w;
                w.type = io::Token::Type::Word;
                w.text = text;
                o.set(x->keyword(), io::TokenList{w});
            }
            return o;
        };
        out.set(key, spaced(e->dict()));
        return;
    }
    // scale, sine/cosine/square and the ramps: "key type;" then keyCoeffs
    // with the coefficients, each nested Function1 in its own written form
    // (v2412 Scale/Sine/Square/ramp::writeEntries orders).
    const auto nested = [&](const std::string& k, int n, io::Dictionary& o) {
        writeFunction1Esi2412(*C, k, n, o, tool, at, precision);
    };
    const auto writeCoeffs = [&](const io::Dictionary& coeffs) {
        out.setText(key, type);
        out.set(key + "Coeffs", coeffs);
    };
    if (type == "scale" && C) {
        io::Dictionary sc;
        nested("scale", 1, sc);
        nested("value", nc, sc);
        writeCoeffs(sc);
        return;
    }
    if ((type == "sine" || type == "cosine" || type == "square") && C) {
        io::Dictionary sc;
        if (type == "square") {
            for (const char* k : {"mark", "space"})
                if (const double v = C->getOrDefault<double>(k, 1.0); v != 1.0) sc.setText(k, num(v));
        }
        if (const double t0 = C->getOrDefault<double>("t0", 0.0); t0 != 0.0) sc.setText("t0", num(t0));
        for (const char* k : {"amplitude", "period", "frequency"})
            if (C->found(k)) nested(k, 1, sc);
        nested("scale", nc, sc);
        nested("level", nc, sc);
        writeCoeffs(sc);
        return;
    }
    if ((type == "linearRamp" || type == "quadraticRamp" || type == "halfCosineRamp" || type == "quarterCosineRamp" ||
         type == "quarterSineRamp") &&
        C && nc == 1) {
        io::Dictionary sc;
        sc.setText("start", num(C->getOrDefault<double>("start", 0.0)));
        sc.setText("duration", num(C->get<double>("duration")));
        writeCoeffs(sc);
        return;
    }
    if (type != "table" && type != "tableFile") io::refuse(tool, at + ": Function1 type " + type + " (v2412 form)");
    io::Dictionary sub;
    const std::string ob = C ? C->getOrDefault<std::string>("outOfBounds", "clamp") : "clamp";
    if (ob != "clamp" && ob != "error" && ob != "warn" && ob != "repeat") io::refuse(tool, at + ": outOfBounds " + ob);
    if (ob != "clamp") sub.setText("outOfBounds", ob);
    const std::string is = C ? C->getOrDefault<std::string>("interpolationScheme", "linear") : "linear";
    if (is != "linear") io::refuse(tool, at + ": interpolationScheme " + is);
    const io::Entry* fe = C ? C->findEntry("file", false, false) : nullptr;
    if (type == "tableFile" || (fe && body.empty())) {
        if (!fe || !fe->isStream() || fe->stream().size() != 1 || !fe->stream()[0].isStringOrWord())
            io::refuse(tool, at + ": " + type + " without a file name");
        sub.set("file", io::TokenList{io::Token::makeString(fe->stream()[0].text)});
    } else {
        // List<Tuple2<scalar, Type>>: not contiguous, one entry per line
        // (a single entry on one line).
        std::size_t i = 0;
        if (i < body.size() && body[i].isLabel()) ++i;
        if (i >= body.size() || !body[i].isPunct('(')) io::refuse(tool, at + ": table values");
        ++i;
        std::vector<std::string> rows;
        while (i < body.size() && !body[i].isPunct(')')) {
            std::string v;
            if (!body[i].isPunct('(') || i + 1 >= body.size() || !body[i + 1].isNumber())
                io::refuse(tool, at + ": table values");
            const std::string x = num(body[i + 1].number());
            i += 2;
            if (!value(body, i, v) || i >= body.size() || !body[i].isPunct(')'))
                io::refuse(tool, at + ": table values");
            ++i;
            rows.push_back("(" + x + " " + v + ")");
        }
        if (i + 1 != body.size() || rows.empty()) io::refuse(tool, at + ": table values");
        std::string text;
        if (rows.size() == 1) {
            text = "1(" + rows[0] + ")";
        } else {
            text = "\n" + std::to_string(rows.size()) + "\n(\n";
            for (const std::string& r : rows) text += r + "\n";
            text += ")\n";
        }
        sub.set("values", io::TokenList{io::Token::makeWord(text)});  // (verbatim)
    }
    out.setText(key, type);
    out.set(key + "Coeffs", sub);
}

}  // namespace

void writeFunction1(const io::Dictionary& d, const std::string& key, int nc, io::Dictionary& out, const char* tool,
                    const std::string& where, const io::WriteOptions* wo) {
    if (io::esiSince(2106)) {
        // (csvFile: v2412 writes the v1912 form, "csvFile" and its Coeffs.)
        const io::Entry* fe = d.findEntry(key, false, false);
        const std::string ft = !fe            ? ""
                               : fe->isDict() ? fe->dict().getOrDefault<std::string>("type", "")
                               : !fe->stream().empty() && fe->stream()[0].isWord() ? fe->stream()[0].text
                                                                                   : "";
        if (ft != "csvFile") {
            writeFunction1Esi2412(d, key, nc, out, tool, where, wo ? wo->precision : 6);
            return;
        }
    }
    const std::string at = where + ": " + key;
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e) io::refuse(tool, at + " missing");
    // OpenFOAM 13/14's coded Function1 (Function1s::Coded): a dictionary
    // with the type, the code name, then code, codeInclude, codeOptions and
    // codeLibs as read (verbatim). Inline ("key coded;") it reads these from
    // the enclosing dictionary.
    if (io::foundationDialect() &&
        ((e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "coded") ||
         (e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord("coded")))) {
        const io::Dictionary& C = e->isDict() ? e->dict() : d;
        io::Dictionary sub;
        sub.setText("type", "coded");
        if (C.found("name")) sub.setText("name", C.get<std::string>("name"));
        for (const char* ck : {"code", "codeInclude", "codeOptions", "codeLibs"}) {
            const io::Entry* ce = C.findEntry(ck, false, false);
            if (!ce) continue;
            if (!ce->isStream() || ce->stream().size() != 1 || ce->stream()[0].type != io::Token::Type::Verbatim ||
                ce->stream()[0].text.find('$') != std::string::npos)
                io::refuse(tool, at + ": coded " + ck + " other than one #{ #} block without variables");
            sub.set(ck, ce->stream());
        }
        out.set(key, sub);
        return;
    }
    // OpenFOAM 13's Function1s::Table read from a CSV file (TableReaders::
    // Csv): outOfBounds and interpolationScheme when not the defaults, the
    // format and file, then nHeaderLine, columns (refColumn and
    // componentColumns folded into it), separator and mergeSeparators.
    if (io::foundationDialect() && e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "table" &&
        e->dict().getOrDefault<std::string>("format", "") == "csv") {
        const io::Dictionary& C = e->dict();
        if (C.found("units")) io::refuse(tool, at + ": table units");
        io::Dictionary sub;
        sub.setText("type", "table");
        const std::string ob = C.getOrDefault<std::string>("outOfBounds", "clamp");
        if (ob != "clamp") sub.setText("outOfBounds", ob);
        const std::string is = C.getOrDefault<std::string>("interpolationScheme", "linear");
        if (is != "linear") sub.setText("interpolationScheme", is);
        sub.setText("format", "csv");
        sub.set("file", io::TokenList{io::Token::makeString(C.get<std::string>("file"))});
        sub.set("nHeaderLine", io::TokenList{io::Token::makeLabel(C.get<label>("nHeaderLine"))});
        if (C.found("refColumn") && C.found("componentColumns")) {
            std::string cols = "(" + std::to_string(C.get<label>("refColumn")) + " ";
            std::vector<label> cc;
            for (const io::Token& t : C.lookupStream("componentColumns"))
                if (t.isLabel()) cc.push_back(static_cast<label>(t.labelValue));
            // A leading count in "3(1 2 3)" is not a column.
            if (cc.size() == static_cast<std::size_t>(nc) + 1 && cc[0] == nc) cc.erase(cc.begin());
            if (cc.size() != static_cast<std::size_t>(nc))
                io::refuse(tool, at + ": componentColumns of the wrong size");
            if (nc == 1) {
                cols += std::to_string(cc[0]);
            } else {
                cols += "(";
                for (std::size_t k = 0; k < cc.size(); ++k) cols += (k ? " " : "") + std::to_string(cc[k]);
                cols += ")";
            }
            sub.setText("columns", cols + ")");
        } else {
            sub.set("columns", C.lookupStream("columns"));
        }
        sub.set("separator", io::TokenList{io::Token::makeString(C.getOrDefault<std::string>("separator", ","))});
        sub.setText("mergeSeparators", C.get<bool>("mergeSeparators") ? "true" : "false");
        out.set(key, sub);
        return;
    }
    if (io::foundationDialect() && e->isDict()) {
        // OpenFOAM 13/14 write every Function1 in dictionary form (a
        // restart time written by OpenFOAM, or by VelaCFD in that dialect)
        // and their decomposePar copies it as read.
        out.set(key, e->dict());
        return;
    }
    const io::Dictionary* coeffs = nullptr;
    std::string type;
    const io::TokenList* ts = nullptr;
    if (e->isDict()) {
        coeffs = &e->dict();
        if (!coeffs->found("type")) io::refuse(tool, at + ": Function1 dictionary without a type");
        type = coeffs->get<std::string>("type");
    } else {
        ts = &e->stream();
        if (ts->empty()) io::refuse(tool, at + ": empty Function1");
        if (!(*ts)[0].isWord()) {
            if (!isValueTokens(*ts, 0, nc)) io::refuse(tool, at + ": Function1 value of the wrong size");
            io::TokenList c{io::Token::makeWord("constant")};
            const io::TokenList v = scalarTokens(*ts);
            c.insert(c.end(), v.begin(), v.end());
            out.set(key, c);
            return;
        }
        type = (*ts)[0].text;
        coeffs = d.findDict(key + "Coeffs");
        if (!coeffs) coeffs = &d;
    }
    const io::Dictionary& C = *coeffs;
    auto inlineOnly = [&]() {
        if (!ts) io::refuse(tool, at + ": " + type + " in dictionary form (OpenFOAM v1912 reads it inline only)");
    };
    auto tableEntries = [&](io::Dictionary& o) {
        const std::string ob = C.getOrDefault<std::string>("outOfBounds", "clamp");
        if (ob != "clamp" && ob != "error" && ob != "warn" && ob != "repeat")
            io::refuse(tool, at + ": outOfBounds " + ob);
        if (ob != "clamp") o.setText("outOfBounds", ob);
        const std::string is = C.getOrDefault<std::string>("interpolationScheme", "linear");
        // v1912 interpolationWeights: linear and spline (no step).
        if (is != "linear") io::refuse(tool, at + ": interpolationScheme " + is);
    };
    auto scalarEntry = [&](io::Dictionary& o, const char* k, double v) {
        o.set(k, io::TokenList{io::Token::makeScalar(v)});
    };
    if (type == "constant" || type == "uniform") {
        inlineOnly();
        if (!isValueTokens(*ts, 1, nc)) io::refuse(tool, at + ": " + type + " value of the wrong size");
        out.set(key, scalarTokens(*ts));
        return;
    }
    if (type == "zero" || type == "one") {
        out.setText(key, type);
        return;
    }
    if (type == "table" || type == "polynomial") {
        inlineOnly();
        io::TokenList l = tupleList(*ts, 1);
        if (l.empty()) io::refuse(tool, at + ": " + type + " list");
        l.insert(l.begin(), io::Token::makeWord(type));
        out.set(key, l);
        if (type == "table") tableEntries(out);
        return;
    }
    io::Dictionary sub;
    if (type == "csvFile") {
        tableEntries(sub);
        sub.set("nHeaderLine", io::TokenList{io::Token::makeLabel(C.get<label>("nHeaderLine"))});
        sub.set("refColumn", io::TokenList{io::Token::makeLabel(C.get<label>("refColumn"))});
        io::TokenList cols = tupleList(C.lookupStream("componentColumns"), 0);
        if (cols.empty()) {  // a plain label list
            const io::TokenList& cc = C.lookupStream("componentColumns");
            std::size_t i = cc.size() > 0 && cc[0].isLabel() ? 1 : 0;
            io::TokenList body;
            for (; i < cc.size(); ++i)
                if (cc[i].isLabel()) body.push_back(cc[i]);
            cols = {io::Token::makeLabel(static_cast<std::int64_t>(body.size())), io::Token::makePunct('(')};
            cols.insert(cols.end(), body.begin(), body.end());
            cols.push_back(io::Token::makePunct(')'));
        }
        sub.set("componentColumns", cols);
        sub.set("separator", io::TokenList{io::Token::makeString(C.getOrDefault<std::string>("separator", ","))});
        sub.set("mergeSeparators", io::TokenList{io::Token::makeLabel(C.get<bool>("mergeSeparators") ? 1 : 0)});
        sub.set("file", io::TokenList{io::Token::makeString(C.get<std::string>("file"))});
    } else if (type == "tableFile") {
        tableEntries(sub);
        sub.set("file", io::TokenList{io::Token::makeString(C.get<std::string>("file"))});
    } else if (type == "sine" || type == "square") {
        scalarEntry(sub, "t0", C.getOrDefault<double>("t0", 0.0));
        if (type == "square") scalarEntry(sub, "markSpace", C.getOrDefault<double>("markSpace", 1.0));
        writeFunction1(C, "amplitude", 1, sub, tool, where);
        writeFunction1(C, "frequency", 1, sub, tool, where);
        writeFunction1(C, "scale", nc, sub, tool, where);
        writeFunction1(C, "level", nc, sub, tool, where);
    } else if (type == "scale") {
        writeFunction1(C, "scale", 1, sub, tool, where);
        writeFunction1(C, "value", nc, sub, tool, where);
    } else if (type == "linearRamp" || type == "quadraticRamp" || type == "halfCosineRamp" ||
               type == "quarterSineRamp" || type == "quarterCosineRamp") {
        if (nc != 1) io::refuse(tool, at + ": " + type + " of a non-scalar");
        scalarEntry(sub, "start", C.getOrDefault<double>("start", 0.0));
        scalarEntry(sub, "duration", C.get<double>("duration"));
    } else {
        io::refuse(tool, at + ": Function1 type " + type);
    }
    out.setText(key, type);
    out.set(key + "Coeffs", sub);
}

std::vector<double> evaluateFunction1(const io::Dictionary& d, const std::string& key, int nc, const char* tool,
                                      const std::string& where) {
    // Constants need no time; anything else is evaluated at the field's.
    auto at = [&](bool constant) {
        if (constant) return 0.0;
        if (!std::isnan(gFunction1Time)) return gFunction1Time;
        // Unset: the time of the field file's directory (<time>[/<region>]/<field>),
        // the time a utility reading that field runs at.
        const std::string file = where.substr(0, where.find(": "));
        for (fs::path d = fs::path(file).parent_path(); !d.empty() && d.has_filename(); d = d.parent_path()) {
            const std::string n = d.filename().string();
            char* end = nullptr;
            const double t = std::strtod(n.c_str(), &end);
            if (!n.empty() && end && *end == '\0') return t;
            if (n == "constant" || n == "system") break;
        }
        io::refuse(tool, where + ": " + key + " evaluated at an unknown time");
    };
    try {
        if (nc == 1) {
            const auto f = fv::Function1<scalar>::New(key, d);
            return {static_cast<double>(f->value(at(f->isConstant())))};
        }
        if (nc == 3) {
            const auto f = fv::Function1<Vec3>::New(key, d);
            const Vec3 v = f->value(at(f->isConstant()));
            return {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)};
        }
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::exception& ex) {
        io::refuse(tool, where + ": " + key + ": " + ex.what());
    }
    io::refuse(tool, where + ": " + key + " of " + std::to_string(nc) + " components");
}

// Field(key, dict) reads the value after `uniform` and ignores what
// follows, so a missing ';' ("inletValue uniform 10 value uniform 10;")
// writes back as the value alone (real patch field classes only).
void dropTrailingTokens(io::PatchFieldData& pd, int nc) {
    std::vector<std::pair<std::string, std::string>> fixes;
    for (const io::Entry* e : pd.dict.entries()) {
        if (!e->isStream() || e->stream().empty() || !e->stream()[0].isWord("uniform")) continue;
        io::TokenStream ts(e->stream(), e->keyword());
        try {
            bool uniform = true;
            std::vector<double> v;
            io::readFieldValue(ts, nc, uniform, v);
        } catch (const std::exception&) {
            continue;
        }
        if (ts.eof()) continue;
        const io::TokenList head(e->stream().begin(), e->stream().begin() + static_cast<std::ptrdiff_t>(ts.position()));
        fixes.emplace_back(e->keyword(), io::toString(head));
    }
    for (const auto& [k, t] : fixes) pd.dict.setText(k, t);
}

namespace {
std::string& meshNameSlot() {
    static std::string name;
    return name;
}

// A list of numbers as v2412 writes it inline: "(a b c)", or the bare
// number for one component.
std::string numbersText(const std::vector<double>& v, bool bare, int precision) {
    std::string s = bare ? "" : "(";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) s += ' ';
        io::appendScalar(s, v[i], precision);
    }
    if (!bare) s += ')';
    return s;
}

// v2412 PatchFunction1::writeData of a ConstantField (uniform value:
// "<key> constant <v>"; Zero on a patch without faces, where nothing is
// read) or a MappedFile ("<key> mappedFile;" and its non-default entries in
// <key>Coeffs). Other types are refused.
void writePatchFunction1Esi2412(const io::Dictionary& d, const std::string& key, int nc, label size,
                                io::Dictionary& out, int precision, const char* tool, const std::string& where) {
    const std::string at = where + ": " + key;
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e) io::refuse(tool, at + " missing");
    const io::Dictionary* C = nullptr;
    std::string type;
    if (e->isDict()) {
        C = &e->dict();
        type = C->getOrDefault<std::string>("type", "");
        if (type.empty()) io::refuse(tool, at + ": PatchFunction1 dictionary without a type");
    } else {
        const io::TokenList& ts = e->stream();
        if (ts.empty()) io::refuse(tool, at + ": empty PatchFunction1");
        if (!ts[0].isWord() || ts[0].isWord("constant") || ts[0].isWord("uniform")) {
            std::vector<double> c = constantOf(ts, nc);
            if (c.empty()) io::refuse(tool, at + ": PatchFunction1 value other than one uniform value");
            // (Zero on a patch without faces before v2112: nothing read.)
            if (size == 0 && !io::esiSince(2112)) c.assign(static_cast<std::size_t>(nc), 0.0);
            out.setText(key, "constant " + numbersText(c, nc == 1, precision));
            return;
        }
        if (ts.size() != 1) io::refuse(tool, at + ": PatchFunction1 " + ts[0].text + " with inline arguments");
        type = ts[0].text;
        C = d.findDict(key + "Coeffs");
        if (!C) C = &d;
    }
    if (type != "mappedFile") io::refuse(tool, at + ": PatchFunction1 type " + type + " (v2412 form)");
    for (const char* k : {"sampleFormat", "offset", "coordinateSystem"})
        if (C->found(k)) io::refuse(tool, at + ": mappedFile with " + k + " (v2412 form)");
    io::Dictionary sub;
    std::string ft = C->getOrDefault<std::string>("fieldTable", key);
    if (ft.empty()) ft = key;
    if (ft != key) sub.setText("fieldTable", ft);
    const std::string pts = C->getOrDefault<std::string>("points", "points");
    if (pts != "points") sub.setText("points", pts);
    const std::string mm = C->getOrDefault<std::string>("mapMethod", "");
    if (!mm.empty() && mm.rfind("planar", 0) != 0) sub.setText("mapMethod", mm);
    if (C->getOrDefault<bool>("setAverage", false)) sub.setText("setAverage", "1");
    const double perturb = C->getOrDefault<double>("perturb", 1e-5);
    if (perturb != 1e-5) sub.setText("perturb", numbersText({perturb}, true, precision));
    const double fr = C->getOrDefault<double>("filterRadius", 0.0);
    const label fs = C->getOrDefault<label>("filterSweeps", 0);
    if (fs >= 1 && fr > 1e-300) {
        sub.setText("filterRadius", numbersText({fr}, true, precision));
        sub.setText("filterSweeps", std::to_string(fs));
    }
    out.setText(key, "mappedFile");
    out.set(key + "Coeffs", sub);
}
}  // namespace

// OpenFOAM 13/14 utilities (decomposePar, ...) link no turbulence library:
// omegaWallFunction and epsilonWallFunction are generic patch fields,
// written as read, unless a library is loaded, by the case's controlDict
// `libs` or by a patch `libs` entry in a field file of the same directory
// (a library such as libmultiphaseEulerFvModels brings in the momentum
// transport models). Cached per field directory.
bool foundationLibraryLoaded(const std::string& where) {
    namespace fs = std::filesystem;
    static std::map<std::string, bool> cache;
    const fs::path dir = fs::path(where.substr(0, where.find(": patch "))).parent_path();
    const auto it = cache.find(dir.string());
    if (it != cache.end()) return it->second;
    static const std::regex libs(R"((^|[\s;{])libs\s*[(0-9])");
    auto mentions = [&](const fs::path& f) {
        std::ifstream is(f);
        std::string line;
        while (std::getline(is, line))
            if (std::regex_search(line, libs)) return true;
        return false;
    };
    bool loaded = false;
    std::error_code ec;
    for (const fs::path& c : {dir.parent_path() / "system" / "controlDict",
                              dir.parent_path().parent_path() / "system" / "controlDict"})
        if (!loaded && fs::is_regular_file(c, ec)) loaded = mentions(c);
    // (A processor directory's fields: also the undecomposed case's.)
    std::vector<fs::path> dirs{dir};
    if (dir.parent_path().filename().string().rfind("processor", 0) == 0)
        dirs.push_back(dir.parent_path().parent_path() / dir.filename());
    for (const fs::path& d : dirs) {
        if (loaded || !fs::is_directory(d, ec)) continue;
        for (const auto& e : fs::directory_iterator(d, ec)) {
            if (!e.is_regular_file(ec) || e.file_size(ec) > (64u << 20)) continue;
            if (mentions(e.path())) {
                loaded = true;
                break;
            }
        }
    }
    return cache[dir.string()] = loaded;
}

void setWrittenFormMeshName(const std::string& name) { meshNameSlot() = name; }
const std::string& writtenFormMeshName() { return meshNameSlot(); }

void writtenForm(io::PatchFieldData& pd, const std::vector<double>& pi, int nc, label size, bool cyclicOwner,
                 const io::WriteOptions& wo, const std::string& where, const char* tool, const std::string& fieldName,
                 const std::vector<double>* deltaCoeffs,
                 bool dictionaryOnly, bool reevaluate) {
    if (finiteVolumeTypes().count(pd.type)) dropTrailingTokens(pd, nc);
    io::Dictionary& d = pd.dict;
    if (io::foundationDialect()) {
        // OpenFOAM 13/14 fvPatchField::write: libs as a fileNameList, its
        // size before the parenthesis.
        const io::Entry* e = d.findEntry("libs", false, false);
        if (e && e->isStream() && e->stream().size() >= 2 && e->stream().front().isPunct('(') &&
            e->stream().back().isPunct(')')) {
            const io::TokenList& ts = e->stream();
            std::string names;
            bool ok = true;
            for (std::size_t i = 1; i + 1 < ts.size(); ++i) {
                if (!ts[i].isStringOrWord()) ok = false;
                names += (i > 1 ? " \"" : "\"") + ts[i].text + "\"";
            }
            if (ok && ts.size() > 2) d.setText("libs", std::to_string(ts.size() - 2) + "(" + names + ")");
        }
    }
    const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
    auto has = [&](const char* k) { return d.findEntry(k, false, false) != nullptr; };
    auto setValue = [&](std::vector<double> v) {
        pd.hasValue = true;
        pd.valueUniform = false;
        pd.value = std::move(v);
        // (as text: the writer writes the list in the file's format)
        io::WriteOptions ao = wo;
        ao.binary = false;
        d.setText("value", size > 0 ? entryText(pd.value, nc, ltype, ao) : listText(pd.value, nc, ltype, ao));
    };
    auto fill = [&](const std::vector<double>& c) {
        std::vector<double> v;
        for (label i = 0; i < size; ++i) v.insert(v.end(), c.begin(), c.end());
        return v;
    };
    auto entryValues = [&](const char* k) {
        const io::TokenList& t = d.lookupStream(k);
        std::vector<double> c = constantOf(t, nc);
        if (!c.empty()) return fill(c);
        return io::readPatchEntry(d, k, nc, static_cast<std::size_t>(size));
    };
    // OpenFOAM 14's waveAlpha and waveVelocity (fixedValueInletOutlet):
    // type, libs (a sized list), value (the patch-internal values when the
    // file has none), phi if not "phi", liquid if false.
    if (io::foundationVersion() >= 14 && (pd.type == "waveAlpha" || pd.type == "waveVelocity")) {
        io::Dictionary out;
        out.setText("type", pd.type);
        if (const io::Entry* e = d.findEntry("libs", false, false); e && e->isStream()) {
            std::vector<std::string> libs;
            for (const io::Token& t : e->stream())
                if (t.isStringOrWord()) libs.push_back(t.text);
            io::TokenList t{io::Token::makeLabel(static_cast<std::int64_t>(libs.size())), io::Token::makePunct('(')};
            for (const std::string& l : libs) t.push_back(io::Token::makeString(l));
            t.push_back(io::Token::makePunct(')'));
            out.set("libs", t);
        }
        if (const io::Entry* v = d.findEntry("value", false, false)) {
            out.set("value", v->stream());
        } else {
            pd.value = pi;
            pd.valueUniform = false;
            // (as text: the writer writes the list in the file's format)
            io::WriteOptions ao = wo;
            ao.binary = false;
            out.setText("value", size > 0 ? entryText(pd.value, nc, ltype, ao) : listText(pd.value, nc, ltype, ao));
        }
        if (has("phi") && d.get<std::string>("phi") != "phi") out.setText("phi", d.get<std::string>("phi"));
        if (pd.type == "waveAlpha" && has("liquid") && !d.get<bool>("liquid")) out.setText("liquid", "false");
        d = std::move(out);
        pd.hasValue = true;
        return;
    }
    auto reorder = [&](const std::vector<std::string>& first, const std::vector<std::string>& last,
                       const std::vector<std::string>& drop) {
        io::Dictionary out;
        auto put = [&](const std::string& k) {
            if (const io::Entry* e = d.findEntry(k, false, false)) {
                if (e->isDict())
                    out.set(k, e->dict());
                else
                    out.set(k, e->stream());
            }
        };
        for (const std::string& k : first) put(k);
        for (const io::Entry* e : d.entries()) {
            const std::string& k = e->keyword();
            if (std::find(first.begin(), first.end(), k) != first.end() ||
                std::find(last.begin(), last.end(), k) != last.end() ||
                std::find(drop.begin(), drop.end(), k) != drop.end())
                continue;
            put(k);
        }
        for (const std::string& k : last) put(k);
        d = std::move(out);
    };
    const std::string& t = pd.type;
    if (t == "extrapolatedCalculated") {
        // Its constructor evaluates: the patch internal values.
        io::Dictionary out;
        out.setText("type", t);
        d = std::move(out);
        setValue(pi);
        return;
    }
    // Types that write a fixed list of entries (probed): `keep` writes the
    // entry when present, `func1` a Function1 in its "constant X" form,
    // `ifDiff` only when it differs from the default, `always` with its
    // default when absent. Unlisted entries are dropped. `valueFrom`: the
    // entry the value comes from when the file has none.
    struct Key {
        const char* key;
        enum { keep, func1, ifDiff, always } how;
        const char* def;
    };
    struct Form {
        std::vector<Key> keys;
        const char* valueFrom;
        bool value = true;  // whether the type writes a value
    };
    using K = Key;
    static const std::map<std::string, Form> forms = {
        {"uniformInletOutlet", {{{"phi", K::ifDiff, "phi"}, {"uniformInletValue", K::func1, ""}}, "uniformInletValue"}},
        {"inletOutlet", {{{"phi", K::ifDiff, "phi"}, {"inletValue", K::keep, ""}}, "inletValue"}},
        {"outletInlet", {{{"phi", K::ifDiff, "phi"}, {"outletValue", K::keep, ""}}, "outletValue"}},
        {"waveTransmissive",
         {{{"phi", K::ifDiff, "phi"},
           {"rho", K::ifDiff, "rho"},
           {"psi", K::ifDiff, "thermo:psi"},
           {"gamma", K::keep, ""},
           {"fieldInf", K::keep, ""},
           {"lInf", K::keep, ""}},
          nullptr}},
        {"advective",
         {{{"phi", K::ifDiff, "phi"}, {"rho", K::ifDiff, "rho"}, {"fieldInf", K::keep, ""}, {"lInf", K::keep, ""}},
          nullptr}},
        {"turbulentInlet",
         {{{"fluctuationScale", K::keep, ""}, {"referenceField", K::keep, ""}, {"alpha", K::always, "0.1"}}, nullptr}},
        {"pressureInletOutletVelocity", {{{"phi", K::ifDiff, "phi"}, {"tangentialVelocity", K::keep, ""}}, nullptr}},
        // (freestream: inletOutlet-like; without a value, freestreamValue.)
        {"freestream", {{{"phi", K::ifDiff, "phi"}, {"freestreamValue", K::keep, ""}}, "freestreamValue"}},
        {"freestreamVelocity", {{{"freestreamValue", K::keep, ""}}, "freestreamValue"}},
        {"freestreamPressure", {{{"freestreamValue", K::keep, ""}}, "freestreamValue"}},
        {"SRFVelocity", {{{"relative", K::keep, ""}, {"inletValue", K::keep, ""}}, nullptr}},
        {"rotatingWallVelocity", {{{"origin", K::keep, ""}, {"axis", K::keep, ""}, {"omega", K::func1, ""}}, nullptr}},
        {"outletPhaseMeanVelocity",
         {{{"Umean", K::keep, ""}, {"UnMean", K::keep, ""}, {"alpha", K::keep, ""}}, nullptr}},
        {"variableHeightFlowRateInletVelocity", {{{"flowRate", K::func1, ""}, {"alpha", K::keep, ""}}, nullptr}},
        {"interstitialInletVelocity", {{{"alpha", K::keep, ""}, {"inletVelocity", K::keep, ""}}, nullptr}},
        {"prghTotalPressure",
         {{{"U", K::ifDiff, "U"}, {"phi", K::ifDiff, "phi"}, {"rho", K::ifDiff, "rho"}, {"p0", K::keep, ""}}, "p0"}},
        {"flowRateInletVelocity",
         {{{"massFlowRate", K::func1, ""},
           {"volumetricFlowRate", K::func1, ""},
           {"rho", K::ifDiff, "rho"},
           {"rhoInlet", K::keep, ""},
           {"extrapolateProfile", K::always, "false"}},
          nullptr}},
        {"prghTotalHydrostaticPressure",
         {{{"U", K::ifDiff, "U"},
           {"phi", K::ifDiff, "phi"},
           {"rho", K::ifDiff, "rho"},
           {"ph_rgh", K::ifDiff, "ph_rgh"}},
          nullptr}},
        {"fixedValue", {{}, nullptr}},
        {"calculated", {{}, nullptr}},
        {"movingWallVelocity", {{}, nullptr}},
        {"cyclicAMI", {{}, nullptr}},
        {"zeroGradient", {{}, nullptr, false}},
        {"noSlip", {{}, nullptr, false}},
        {"slip", {{}, nullptr, false}},
        {"empty", {{}, nullptr, false}},
        {"symmetry", {{}, nullptr, false}},
        {"symmetryPlane", {{}, nullptr, false}},
        {"wedge", {{}, nullptr, false}},
        {"cyclic", {{}, nullptr, false}},
        {"fixedGradient", {{{"gradient", K::keep, ""}}, nullptr, false}},
        {"uniformFixedValue", {{{"uniformValue", K::func1, ""}}, "uniformValue"}},
        // (psi: written unless it is "psi", so the thermo:psi default too)
        {"inletOutletTotalTemperature",
         {{{"U", K::ifDiff, "U"},
           {"phi", K::ifDiff, "phi"},
           {"psi", K::always, "thermo:psi"},
           {"gamma", K::keep, ""},
           {"T0", K::keep, ""}},
          "T0"}},
        {"totalTemperature",
         {{{"U", K::ifDiff, "U"},
           {"phi", K::ifDiff, "phi"},
           {"psi", K::ifDiff, "thermo:psi"},
           {"gamma", K::keep, ""},
           {"T0", K::keep, ""}},
          "T0"}},
        {"supersonicFreestream",
         {{{"T", K::ifDiff, "T"},
           {"p", K::ifDiff, "p"},
           {"psi", K::ifDiff, "thermo:psi"},
           {"UInf", K::keep, ""},
           {"pInf", K::keep, ""},
           {"TInf", K::keep, ""},
           {"gamma", K::keep, ""}},
          nullptr}},
        {"activeBaffleVelocity",
         {{{"p", K::ifDiff, "p"},
           {"cyclicPatch", K::keep, ""},
           {"orientation", K::keep, ""},
           {"openingTime", K::keep, ""},
           {"maxOpenFractionDelta", K::keep, ""},
           {"openFraction", K::keep, ""}},
          nullptr}},
        {"filmPyrolysisVelocityCoupled",
         {{{"filmRegion", K::ifDiff, "surfaceFilmProperties"},
           {"pyrolysisRegion", K::ifDiff, "pyrolysisProperties"},
           {"phi", K::ifDiff, "phi"},
           {"rho", K::ifDiff, "rho"}},
          nullptr}},
        {"filmHeightInletVelocity",
         {{{"phi", K::ifDiff, "phi"}, {"rho", K::ifDiff, "rho"}, {"deltaf", K::ifDiff, "deltaf"}}, nullptr}},
        {"inclinedFilmNusseltHeight",
         {{{"filmRegion", K::ifDiff, "surfaceFilmProperties"},
           {"GammaMean", K::func1, ""},
           {"a", K::func1, ""},
           {"omega", K::func1, ""}},
          nullptr}},
        {"inclinedFilmNusseltInletVelocity",
         {{{"filmRegion", K::ifDiff, "surfaceFilmProperties"},
           {"GammaMean", K::func1, ""},
           {"a", K::func1, ""},
           {"omega", K::func1, ""}},
          nullptr}},
        {"activePressureForceBaffleVelocity",
         {{{"p", K::ifDiff, "p"},
           {"cyclicPatch", K::keep, ""},
           {"openingTime", K::keep, ""},
           {"maxOpenFractionDelta", K::keep, ""},
           {"openFraction", K::keep, ""},
           {"minThresholdValue", K::keep, ""},
           {"forceBased", K::keep, ""},
           {"opening", K::keep, ""}},
          nullptr}},
    };
    // Scalar Function1 entries (the others have the field's type).
    auto f1Components = [&](const std::string& k) {
        return k == "omega" || k == "flowRate" || k == "massFlowRate" || k == "volumetricFlowRate" || k == "p0" ||
                       k == "UnMean"
                   ? 1
                   : nc;
    };
    auto applyForm = [&](const Form& form) {
        io::Dictionary out;
        out.setText("type", t);
        // fvPatchField::write: the patchType (overset, ...) right after the type.
        if (const io::Entry* e = d.findEntry("patchType", false, false); e && e->isStream())
            out.set("patchType", e->stream());
        std::vector<double> f1Value;  // the valueFrom Function1, evaluated on the entries as read
        bool f1Constant = false;      // ... a constant (PatchFunction1 ConstantField)
        for (const Key& k : form.keys) {
            const io::Entry* e = d.findEntry(k.key, false, false);
            // (v2412 flowRateInletVelocity writes extrapolateProfile only when on, since v2106.)
            if (t == "flowRateInletVelocity" && std::string(k.key) == "extrapolateProfile" &&
                io::esiSince(2106)) {
                if (e && d.get<bool>(k.key)) out.setText(k.key, "true");
                continue;
            }
            if (k.how == Key::always && !e) {
                out.setText(k.key, k.def);
                continue;
            }
            // (OpenFOAM 14 always writes the tangential velocity, zero by default.)
            if (!e && t == "pressureInletOutletVelocity" && std::string(k.key) == "tangentialVelocity" &&
                io::foundationVersion() >= 14) {
                out.setText(k.key, "uniform (0 0 0)");
                continue;
            }
            if (!e) continue;
            if (k.how == Key::func1 && t == "uniformFixedValue" && e->isStream() && !e->stream().empty() &&
                (!e->stream()[0].isWord() || e->stream()[0].isWord("constant") || e->stream()[0].isWord("uniform") ||
                 e->stream()[0].isWord("nonuniform"))) {
                // A PatchFunction1 ConstantField: written `constant X`; read on a
                // patch without faces it is Zero (nothing is read) before
                // v2112 (from v2112 the uniform value is read whatever the size).
                const io::TokenList& ts = e->stream();
                if (ts[0].isWord("nonuniform")) io::refuse(tool, where + ": uniformValue nonuniform");
                const std::size_t from = ts[0].isWord() ? 1 : 0;
                io::TokenList c{io::Token::makeWord("constant")};
                std::vector<double> v;
                if (size == 0 && !io::esiSince(2112)) {
                    v.assign(static_cast<std::size_t>(nc), 0.0);
                } else {
                    if (!(nc == 1 ? ts.size() == from + 1 && ts[from].isNumber()
                                  : ts.size() == from + static_cast<std::size_t>(nc) + 2 && ts[from].isPunct('(')))
                        io::refuse(tool, where + ": uniformValue of the wrong size");
                    for (std::size_t i = from; i < ts.size(); ++i)
                        if (ts[i].isNumber()) v.push_back(ts[i].number());
                }
                if (nc == 1) {
                    c.push_back(io::Token::makeScalar(v[0]));
                } else {
                    c.push_back(io::Token::makePunct('('));
                    for (double x : v) c.push_back(io::Token::makeScalar(x));
                    c.push_back(io::Token::makePunct(')'));
                }
                out.set(k.key, c);
                f1Value = v;
                f1Constant = true;
                continue;
            }
            if (io::foundationVersion() >= 14 && t == "pressureInletOutletVelocity" &&
                std::string(k.key) == "tangentialVelocity" && e->isStream() && !e->stream().empty() &&
                (e->stream()[0].isWord("uniform") || e->stream()[0].isWord("nonuniform"))) {
                // (OpenFOAM 14 writes a uniform tangential velocity as read.)
                out.set(k.key, e->stream());
                continue;
            }
            if (io::foundationDialect() && t == "pressureInletOutletVelocity" &&
                std::string(k.key) == "tangentialVelocity") {
                // (OpenFOAM 13: a Function1 of time, its dictionary form.)
                writeFunction1Of13(d, k.key, 3, out, wo, tool, where);
                continue;
            }
            if (io::foundationDialect() && t == "rotatingWallVelocity" && std::string(k.key) == "omega") {
                // (OpenFOAM 13: Function1s::omega, its dictionary form.)
                writeFunction1Of13(d, k.key, 1, out, wo, tool, where);
                continue;
            }
            if (io::foundationDialect() && std::string(k.key) == "UnMean") {
                // OpenFOAM 13 writes this Function1 with its units: the
                // dictionary form.
                writeFunction1Of13(d, k.key, 1, out, wo, tool, where);
                continue;
            }
            if (k.how == Key::func1 && t == "uniformFixedValue" && e->isDict() &&
                e->dict().getOrDefault<std::string>("type", "") == "expression" && io::esiVersion() >= 2412 &&
                !io::foundationDialect()) {
                // A v2412 PatchExprField writes its dictionary as read; the
                // patch keeps the file's value (an expression is evaluated
                // only without one, from the run's fields).
                if (!has("value")) io::refuse(tool, where + ": uniformValue expression without a value");
                out.set(k.key, spacedCopy(e->dict()));
                continue;
            }
            if (k.how == Key::func1) {
                writeFunction1(d, k.key, f1Components(k.key), out, tool, where, &wo);
                // (a v2412 expression keeps the mapped value, as its
                // decomposePar writes it)
                const bool expr =
                    e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "expression" && has("value");
                if (form.valueFrom && std::string(form.valueFrom) == k.key &&
                    (!has("value") || t == "uniformFixedValue") && !expr)
                    f1Value = evaluateFunction1(d, k.key, f1Components(k.key), tool, where);
                continue;
            }
            if (e->isDict()) {
                out.set(k.key, e->dict());
                continue;
            }
            const io::TokenList& ts = e->stream();
            if (k.how == Key::ifDiff && ts.size() == 1 && ts[0].text == k.def) continue;
            out.set(k.key, ts);
        }
        if (io::foundationDialect() && t == "freestreamPressure") {
            // OpenFOAM 13 writes its supersonic Switch (as read, default false).
            const io::Entry* e = d.findEntry("supersonic", false, false);
            out.setText("supersonic",
                        e && e->isStream() && e->stream().size() == 1 ? e->stream()[0].text : std::string("false"));
        }
        if (!form.value) {
            d = std::move(out);
            pd.hasValue = false;
            return;
        }
        if (const io::Entry* v = d.findEntry("value", false, false)) out.set("value", v->stream());
        // v2412 expression: the value as read (mapped).
        const io::Entry* fe = form.valueFrom ? d.findEntry(form.valueFrom, false, false) : nullptr;
        const bool exprValue =
            fe && fe->isDict() && fe->dict().getOrDefault<std::string>("type", "") == "expression" && has("value");
        d = std::move(out);
        // uniformFixedValue: OpenFOAM 13/14 re-evaluate it from its Function1
        // at construction. v1912/v2412 keep the value entry: the dictionary
        // constructor reads it, decomposePar's mapping constructor maps it,
        // and the topology-change utilities' autoMap re-evaluates only a
        // constant uniformValue. (The dictionary constructor with a constant
        // is still re-evaluated here.)
        const std::string tl = tool;
        const bool mappingTool =
            tl == "decomposePar" || tl == "redistributePar" || tl == "subsetMesh" || dictionaryOnly;
        const bool evaluated =
            !has("value") || (t == "uniformFixedValue" && (io::foundationDialect() || (f1Constant && !mappingTool)));
        if (!f1Value.empty() && evaluated)
            setValue(fill(f1Value));
        else if (!has("value") && (t == "inletOutlet" || t == "outletInlet") && io::esiSince(2306))
            // v2412 starts these from the cell values next to the patch
            // (extrapolateInternal); v1912 and OpenFOAM 13 from inletValue.
            setValue(pi);
        else if (evaluated && form.valueFrom && !exprValue)
            setValue(entryValues(form.valueFrom));
        // (outletPhaseMeanVelocity without a value: its constructor takes
        // the patch internal values.)
        else if (!has("value") && t == "outletPhaseMeanVelocity")
            setValue(pi);
        // cyclicAMI without a value: OpenFOAM interpolates it from the other
        // side, rounding included (refused below).
        if (!has("value")) io::refuse(tool, where + ": " + t + " without a value");
    };
    if (t == "flowRateInletVelocity" && !has("massFlowRate")) d.remove("rho");
    if (t == "mapped") {
        // field (default: the field's own name), setAverage and average only
        // when averaging, interpolationScheme, value.
        io::Dictionary out;
        out.setText("type", t);
        const io::Entry* fe = d.findEntry("field", false, false);
        if (fe && fe->isStream())
            out.set("field", fe->stream());
        else
            out.setText("field", fieldName);
        bool avg = false;
        if (const io::Entry* e = d.findEntry("setAverage", false, false);
            e && e->isStream() && e->stream().size() == 1) {
            const std::string& v = e->stream()[0].text;
            avg = v == "true" || v == "on" || v == "yes" || v == "1" ||
                  (e->stream()[0].isNumber() && e->stream()[0].number() != 0);
        }
        if (avg) {
            out.setText("setAverage", "true");
            if (const io::Entry* e = d.findEntry("average", false, false)) out.set("average", e->stream());
        }
        if (const io::Entry* e = d.findEntry("interpolationScheme", false, false))
            out.set("interpolationScheme", e->stream());
        if (const io::Entry* v = d.findEntry("value", false, false)) out.set("value", v->stream());
        d = std::move(out);
        if (!has("value")) io::refuse(tool, where + ": mapped without a value");
        return;
    }
    if (t == "timeVaryingMappedFixedValue")
        io::refuse(tool, where + ": timeVaryingMappedFixedValue (evaluated from boundaryData)");
    if (t == "fixedNormalInletOutletVelocity") {
        // write(): phi if different, fixTangentialInflow, the normalVelocity
        // patch field (its own written form, value included), value.
        const io::Entry* nv = d.findEntry("normalVelocity", false, false);
        if (!nv || !nv->isDict()) io::refuse(tool, where + ": " + t + " without a normalVelocity dictionary");
        if (!has("value") || !has("fixTangentialInflow")) io::refuse(tool, where + ": " + t + " without a value");
        io::PatchFieldData n;
        n.name = pd.name;
        n.dict = nv->dict();
        n.type = n.dict.getOrDefault<std::string>("type", "");
        if (n.dict.findEntry("value", false, false)) {
            n.hasValue = true;
            n.value = io::readPatchEntry(n.dict, "value", nc, static_cast<std::size_t>(size));
            n.valueUniform = false;
        }
        writtenForm(n, pi, nc, size, cyclicOwner, wo, where + "/normalVelocity", tool, fieldName, deltaCoeffs);
        if (n.valueInPlace || n.typeInPlace) io::refuse(tool, where + ": normalVelocity of type " + n.type);
        io::Dictionary nd;
        nd.setText("type", n.type);
        for (const io::Entry* e : n.dict.entries()) {
            if (e->keyword() == "type" || e->keyword() == "value") continue;
            if (e->isDict())
                nd.set(e->keyword(), e->dict());
            else
                nd.set(e->keyword(), e->stream());
        }
        if (n.hasValue) {
            std::vector<double> v = n.value;
            if (n.valueUniform) {
                v.clear();
                for (label i = 0; i < size; ++i) v.insert(v.end(), n.value.begin(), n.value.end());
            }
            // A nested list is not decomposed face by face: uniform values only.
            if (size > 0 && !allSame(v, nc)) io::refuse(tool, where + ": nonuniform normalVelocity value");
            nd.setText("value", dictFieldText(v, nc, ltype, wo));
        }
        io::Dictionary out;
        out.setText("type", t);
        if (const io::Entry* e = d.findEntry("patchType", false, false)) out.set("patchType", e->stream());
        if (const io::Entry* e = d.findEntry("phi", false, false);
            e && !(e->isStream() && e->stream().size() == 1 && e->stream()[0].text == "phi"))
            out.set("phi", e->stream());
        out.set("fixTangentialInflow", d.findEntry("fixTangentialInflow", false, false)->stream());
        out.set("normalVelocity", nd);
        out.set("value", d.findEntry("value", false, false)->stream());
        d = std::move(out);
        return;
    }
    if (t == "exprFixedValue") {
        // write(): value, evalOnConstruct if true, valueExpr, variables (a
        // list of strings, written even if empty); the expression is not
        // evaluated unless evalOnConstruct.
        auto isTrue = [&](const char* k) {
            const io::Entry* e = d.findEntry(k, false, false);
            if (!e || !e->isStream() || e->stream().size() != 1) return false;
            const std::string w = e->stream()[0].text;
            return w == "true" || w == "on" || w == "yes" || w == "y" || w == "1";
        };
        if (!has("value"))
            io::refuse(tool, where + ": exprFixedValue without a value (set from the cells, with a warning)");
        if (isTrue("evalOnConstruct")) io::refuse(tool, where + ": exprFixedValue with evalOnConstruct");
        const io::Entry* ve = d.findEntry("valueExpr", false, false);
        if (!ve || !ve->isStream() || ve->stream().size() != 1 || !ve->stream()[0].isString())
            io::refuse(tool, where + ": exprFixedValue without a valueExpr string");
        for (const char* k : {"storedVariables", "delayedVariables", "globalScopes", "timelines", "lookuptables",
                              "lookuptables2D", "variableValues"})
            if (has(k)) io::refuse(tool, where + ": exprFixedValue " + k);
        io::TokenList vars{io::Token::makePunct('('), io::Token::makePunct(')')};
        if (const io::Entry* e = d.findEntry("variables", false, false)) {
            bool ok = e->isStream();
            if (ok) {
                const io::TokenList& ts = e->stream();
                ok = ts.size() >= 2 && ts.front().isPunct('(') && ts.back().isPunct(')');
                for (std::size_t i = 1; ok && i + 1 < ts.size(); ++i) ok = ts[i].isString();
                if (ok) vars = ts;
            }
            if (!ok) io::refuse(tool, where + ": exprFixedValue variables other than a list of strings");
        }
        io::Dictionary out;
        out.setText("type", t);
        if (const io::Entry* e = d.findEntry("patchType", false, false)) out.set("patchType", e->stream());
        out.set("value", d.findEntry("value", false, false)->stream());
        out.set("valueExpr", ve->stream());
        out.set("variables", vars);
        d = std::move(out);
        pd.valueInPlace = true;
        return;
    }
    if (io::foundationDialect() && t == "mappedValue" && has("samePatch") && d.getOrDefault<bool>("samePatch", false) &&
        !has("neighbourRegion") && !has("neighbourPatch")) {
        // OpenFOAM 13/14 mappedValue on a patch that is not mapped: its own
        // mapper reads samePatch as this region and patch, and
        // mappedPatchBaseBase::write writes them as neighbourRegion and
        // neighbourPatch after field (and average), before the value.
        const std::string file = where.substr(0, where.find(": patch "));
        const std::filesystem::path parent = std::filesystem::path(file).parent_path();
        const std::string dir = parent.filename().string();
        const bool timeDir = !dir.empty() && dir.find_first_not_of("0123456789.eE+-") == std::string::npos;
        d.setText("neighbourRegion", timeDir ? "region0" : dir);
        d.setText("neighbourPatch", pd.name);
        reorder({}, {"neighbourRegion", "neighbourPatch", "value"}, {"samePatch"});
        return;
    }
    if (io::foundationDialect() && nc == 1 &&
        (t == "turbulentMixingLengthFrequencyInlet" || t == "turbulentMixingLengthDissipationRateInlet" ||
         t == "turbulentOmega" || t == "turbulentEpsilon") &&
        foundationLibraryLoaded(where)) {
        // OpenFOAM 13/14 write: mixingLength, phi and k (always, defaults
        // phi and k), value; Cmu is read but not written.
        if (!has("phi")) d.setText("phi", "phi");
        if (!has("k")) d.setText("k", "k");
        reorder({"mixingLength", "phi", "k"}, {"value"}, {"Cmu"});
        return;
    }
    if (io::foundationDialect() && nc == 3 && (t == "MRFslip" || t == "MRFnoSlip")) {
        // OpenFOAM 13/14 MRFslip and MRFnoSlip (finiteVolume): the value
        // as read, zero without one; written type, MRFZoneName when given,
        // value.
        if (!has("value")) setValue(std::vector<double>(static_cast<std::size_t>(size * nc), 0.0));
        reorder({"type", "MRFZoneName"}, {"value"}, {});
        return;
    }
    if (io::foundationDialect() && nc == 1 &&
        (t == "omegaWallFunction" || t == "epsilonWallFunction" || t == "epsilonmWallFunction") &&
        foundationLibraryLoaded(where)) {
        // OpenFOAM 13/14 wallCellWallFunction: the dictionary constructor
        // sets the value to the patch-internal field (zero gradient on
        // start-up); omegaWallFunction::write puts beta1 and blended (as
        // read, defaults 0.075 and false) before the fixedValue entries.
        std::vector<std::string> first;
        if (t == "omegaWallFunction") {
            if (!has("beta1")) d.setText("beta1", "0.075");
            if (!has("blended")) d.setText("blended", "false");
            first = {"beta1", "blended", "type"};
            if (!has("type")) d.setText("type", t);
            pd.typeInPlace = true;
        }
        reorder(first, {"value"}, {});
        setValue(pi);
        return;
    }
    if (io::foundationDialect() && (t == "totalPressure" || t == "prghTotalPressure" || t == "entrainmentPressure" ||
                                    t == "prghEntrainmentPressure")) {
        // OpenFOAM 13 dynamicPressure::write: rho, psi, gamma (as read,
        // default 1), p0, value (p0 if none); totalPressure then writes U
        // and phi if different, and the Prgh form its rho once more.
        if (!has("value") && constantOf(d.lookupStream("p0"), nc).empty() &&
            !(d.lookupStream("p0").size() > 0 && d.lookupStream("p0")[0].isWord("nonuniform")))
            io::refuse(tool, where + ": " + t + " with a p0 other than a constant and no value");
        std::vector<double> v;
        if (!has("value")) v = entryValues("p0");
        io::Dictionary out;
        out.setText("type", t);
        const io::TokenList rho = has("rho") ? d.lookupStream("rho") : io::TokenList{io::Token::makeWord("rho")};
        out.set("rho", rho);
        out.set("psi", has("psi") ? d.lookupStream("psi") : io::TokenList{io::Token::makeWord("none")});
        out.set("gamma",
                has("gamma") ? scalarTokensOf(d.lookupStream("gamma")) : io::TokenList{io::Token::makeLabel(1)});
        out.set("p0", d.lookupStream("p0"));
        if (has("value")) out.set("value", d.lookupStream("value"));
        io::Dictionary after;
        // (entrainmentPressure: phi only)
        for (const char* k : {"U", "phi"})
            if (const io::Entry* e = d.findEntry(k, false, false))
                if (!((t == "entrainmentPressure" || t == "prghEntrainmentPressure") && std::string(k) == "U") &&
                    !(e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord(k)))
                    after.set(k, e->stream());
        d = std::move(out);
        if (!v.empty()) setValue(v);
        for (const io::Entry* e : after.entries()) d.set(e->keyword(), e->stream());
        pd.valueInPlace = true;
        if (t == "prghTotalPressure" || t == "prghEntrainmentPressure") pd.trailing.set("rho", rho);
        return;
    }
    if (io::foundationDialect() && t == "flowRateInletVelocity") {
        // OpenFOAM 13 flowRateInletVelocity::write: the flow rate (one of
        // volumetricFlowRate, massFlowRate, meanVelocity) as a Function1
        // dictionary, the profile as a dictionary, rho and rhoInlet (mass
        // flow rate) and alpha when different, the value. No
        // extrapolateProfile.
        if (!has("value")) io::refuse(tool, where + ": flowRateInletVelocity without a value");
        io::Dictionary out;
        out.setText("type", t);
        const char* rate = has("volumetricFlowRate") ? "volumetricFlowRate"
                           : has("massFlowRate")     ? "massFlowRate"
                           : has("meanVelocity")     ? "meanVelocity"
                                                     : nullptr;
        if (!rate) io::refuse(tool, where + ": flowRateInletVelocity without a flow rate");
        writeFunction1Of13(d, rate, 1, out, wo, tool, where);
        if (const io::Entry* e = d.findEntry("profile", false, false)) {
            if (e->isDict()) {
                out.set("profile", e->dict());
            } else {
                const io::TokenList& ts = e->stream();
                if (ts.size() != 1 || !ts[0].isWord()) io::refuse(tool, where + ": profile other than a name");
                io::Dictionary pr;
                pr.setText("type", ts[0].text);
                out.set("profile", pr);
            }
            // OpenFOAM 13's turbulentBL writes its exponent (default 1/7).
            if (io::Dictionary* pr = out.findDict("profile");
                pr && pr->getOrDefault<std::string>("type", "") == "turbulentBL" && !pr->found("exponent")) {
                std::string x;
                io::appendScalar(x, 1.0 / 7.0, wo.precision);
                pr->setText("exponent", x);
            }
        }
        if (std::string(rate) == "massFlowRate") {
            if (const io::Entry* e = d.findEntry("rho", false, false);
                e && e->isStream() && !(e->stream().size() == 1 && e->stream()[0].isWord("rho")))
                out.set("rho", e->stream());
            if (const io::Entry* e = d.findEntry("rhoInlet", false, false); e && e->isStream())
                out.set("rhoInlet", e->stream());
        }
        if (const io::Entry* e = d.findEntry("alpha", false, false); e && e->isStream()) out.set("alpha", e->stream());
        out.set("value", d.lookupStream("value"));
        d = std::move(out);
        pd.valueInPlace = true;
        return;
    }
    if (t == "mappedField" && io::esiSince(2106)) {
        // ESI mappedFieldFvPatchField::write (from v2106): mappedPatchBase::
        // write (sampleMode, sampleRegion and samplePatch when set, then
        // offsetMode and offset unless a collocated nearestPatchFace),
        // mappedPatchFieldBase::write (field, from v2206 only when it is not
        // the field's own name; setAverage/average only when set;
        // interpolationScheme for nearestCell), then the value.
        const std::string mode = d.get<std::string>("sampleMode");
        if (mode != "nearestPatchFace" && mode != "nearestCell")
            io::refuse(tool, where + ": mappedField sampleMode " + mode + " in an ESI case");
        for (const char* k : {"sampleWorld", "sampleDatabase", "coupleGroup", "offsets", "distance"})
            if (has(k)) io::refuse(tool, where + ": mappedField with " + k + " in a v2412 case");
        if (has("offsetMode") && d.get<std::string>("offsetMode") != "uniform")
            io::refuse(tool, where + ": mappedField offsetMode " + d.get<std::string>("offsetMode"));
        std::vector<double> off = {0, 0, 0};
        if (has("offset")) {
            off = d.get<std::vector<double>>("offset");
            if (off.size() != 3) throw std::runtime_error(where + ": offset: not a vector");
        }
        const bool collocated = mode == "nearestPatchFace" && off[0] == 0 && off[1] == 0 && off[2] == 0;
        if (d.getOrDefault<bool>("setAverage", false))
            io::refuse(tool, where + ": mappedField with setAverage in an ESI case");
        io::Dictionary out;
        out.setText("type", t);
        if (const io::Entry* e = d.findEntry("patchType", false, false); e && e->isStream())
            out.set("patchType", e->stream());
        out.setText("sampleMode", mode);
        // (Without a sampleRegion: the patch's own mesh.)
        std::string sr = has("sampleRegion") ? d.get<std::string>("sampleRegion") : std::string();
        if (sr.empty()) sr = writtenFormMeshName();
        if (sr.empty()) io::refuse(tool, where + ": mappedField without a sampleRegion");
        out.setText("sampleRegion", sr);
        if (has("samplePatch") && !d.get<std::string>("samplePatch").empty())
            out.setText("samplePatch", d.get<std::string>("samplePatch"));
        if (!collocated) {
            out.setText("offsetMode", "uniform");
            out.set("offset", d.lookupStream("offset"));
        }
        const std::string fn = has("field") ? d.get<std::string>("field") : fieldName;
        if (fn != fieldName || !io::esiSince(2206)) out.setText("field", fn);
        if (mode == "nearestCell")
            out.setText("interpolationScheme",
                        has("interpolationScheme") ? d.get<std::string>("interpolationScheme") : "cell");
        if (!has("value")) io::refuse(tool, where + ": mappedField without a value");
        out.set("value", d.lookupStream("value"));
        d = std::move(out);
        pd.valueInPlace = true;
        return;
    }
    if (t == "fixedProfile") {
        // The dictionary constructor evaluates the profile (every version):
        // a constant one gives every face its value.
        const io::Entry* pe = d.findEntry("profile", false, false);
        const std::vector<double> c = pe && pe->isStream() ? constantOf(pe->stream(), nc) : std::vector<double>{};
        if (!c.empty())
            setValue(fill(c));
        else if (has("value"))
            io::notices().approximated(where, "value",
                                       "fixedProfile with a non-constant profile: value kept as read (OpenFOAM "
                                       "evaluates the profile at the face centres)");
        else
            io::refuse(tool, where + ": fixedProfile without a value and with a non-constant profile");
    }
    if (t == "partialSlip" && !io::foundationDialect()) {
        // partialSlipFvPatchField::write (v1912, ESI): refValue (zero unless
        // given), valueFraction; v2106+ writeValue adds the value.
        if (d.getOrDefault<bool>("writeValue", false)) io::refuse(tool, where + ": partialSlip with writeValue");
        const std::vector<double> ref =
            has("refValue") ? entryValues("refValue")
                            : std::vector<double>(static_cast<std::size_t>(size) * static_cast<std::size_t>(nc), 0.0);
        io::Dictionary out;
        out.setText("type", t);
        if (const io::Entry* e = d.findEntry("patchType", false, false); e && e->isStream())
            out.set("patchType", e->stream());
        setFieldEntry(out, "refValue", ref, nc, ltype, wo, size > 0);
        out.set("valueFraction", d.lookupStream("valueFraction"));
        d = std::move(out);
        pd.hasValue = false;
        return;
    }
    if (t == "surfaceNormalFixedValue" && !io::foundationDialect() && io::esiVersion() >= 2412) {
        // v2412 writes refValue, then ramp (a Function1) when given, never a
        // value.
        io::Dictionary out;
        out.setText("type", t);
        if (const io::Entry* e = d.findEntry("patchType", false, false); e && e->isStream())
            out.set("patchType", e->stream());
        out.set("refValue", d.lookupStream("refValue"));
        if (has("ramp")) writeFunction1(d, "ramp", 1, out, tool, where, &wo);
        d = std::move(out);
        pd.hasValue = false;
        return;
    }
    if (t == "codedFixedValue" && (io::foundationDialect() || io::esiVersion() >= 2412)) {
        // codedFixedValue::write: type, value, name, then the code entries
        // (others dropped): v2412 codedBase::writeCodeDict's order; OpenFOAM
        // 13 dynamicCodeContext::write, code, codeInclude, localCode, then
        // codeOptions and codeLibs.
        if (!has("value")) io::refuse(tool, where + ": codedFixedValue without a value");
        io::Dictionary out, rest;
        out.setText("type", t);
        out.set("value", d.lookupStream("value"));
        const auto copy = [&](const std::string& from, const std::string& to) {
            const io::Entry* e = d.findEntry(from, false, false);
            if (!e) return;
            if (e->isDict())
                rest.set(to, e->dict());
            else
                rest.set(to, e->stream());
        };
        copy(has("name") ? "name" : "redirectType", "name");
        if (io::foundationDialect()) {
            for (const char* k : {"code", "codeInclude", "localCode", "codeOptions", "codeLibs"}) copy(k, k);
        } else {
            for (const char* k : {"codeContext", "codeInclude", "localCode", "code", "codeOptions", "codeLibs"})
                copy(k, k);
        }
        d = std::move(out);
        pd.trailing = std::move(rest);
        return;
    }
    if (t == "turbulentDFSEMInlet" && !io::foundationDialect() && io::esiVersion() >= 2106) {  // (v2412 form from v2106)
        // turbulentDFSEMInletFvPatchVectorField::write: delta, the scalars
        // and nCellPerEddy/writeEddies when not the default, the U, R and L
        // PatchFunction1s, then the value.
        static const std::set<std::string> known = {
            "type", "patchType",    "value",       "delta", "d",       "kappa", "Uref",    "Lref", "scale",
            "m",    "nCellPerEddy", "writeEddies", "U",     "UCoeffs", "R",     "RCoeffs", "L",    "LCoeffs"};
        for (const std::string& k : d.keys())
            if (!known.count(k)) io::refuse(tool, where + ": turbulentDFSEMInlet entry " + k + " (v2412 form)");
        if (!pd.hasValue && !has("value")) io::refuse(tool, where + ": turbulentDFSEMInlet without a value");
        io::Dictionary out;
        out.setText("type", t);
        if (const io::Entry* e = d.findEntry("patchType", false, false); e && e->isStream())
            out.set("patchType", e->stream());
        out.setText("delta", numbersText({d.get<double>("delta")}, true, wo.precision));
        for (const auto& [k, def] : std::vector<std::pair<const char*, double>>{
                 {"d", 1.0}, {"kappa", 0.41}, {"Uref", 1.0}, {"Lref", 1.0}, {"scale", 1.0}, {"m", 0.5}}) {
            const double v = d.getOrDefault<double>(k, def);
            if (v != def) out.setText(k, numbersText({v}, true, wo.precision));
        }
        if (const label n = d.getOrDefault<label>("nCellPerEddy", 5); n != 5)
            out.setText("nCellPerEddy", std::to_string(n));
        if (d.getOrDefault<bool>("writeEddies", false)) out.setText("writeEddies", "1");
        writePatchFunction1Esi2412(d, "U", 3, size, out, wo.precision, tool, where);
        writePatchFunction1Esi2412(d, "R", 6, size, out, wo.precision, tool, where);
        writePatchFunction1Esi2412(d, "L", 1, size, out, wo.precision, tool, where);
        d = std::move(out);
        return;
    }
    if (t == "turbulentDigitalFilterInlet" && !io::foundationDialect() && io::esiVersion() >= 2206 &&  // (its first release)
        (nc == 1 || nc == 3)) {
        // turbulentDigitalFilterInletFvPatchField::write: the mean and R
        // PatchFunction1s, the AMI (AMIInterpolation::write and the
        // method's own entries), IntegralScaleBox::write (fsm when on, n, L,
        // kernelType), then the value.
        static const std::set<std::string> known = {"type",
                                                    "patchType",
                                                    "value",
                                                    "mean",
                                                    "meanCoeffs",
                                                    "R",
                                                    "RCoeffs",
                                                    "AMIMethod",
                                                    "fsm",
                                                    "n",
                                                    "L",
                                                    "kernelType",
                                                    "reverseTarget",
                                                    "restartUncoveredSourceFace"};
        for (const std::string& k : d.keys())
            if (!known.count(k)) io::refuse(tool, where + ": turbulentDigitalFilterInlet entry " + k + " (v2412 form)");
        if (!pd.hasValue && !has("value")) io::refuse(tool, where + ": turbulentDigitalFilterInlet without a value");
        const std::string ami = d.getOrDefault<std::string>("AMIMethod", "faceAreaWeightAMI");
        if (ami != "faceAreaWeightAMI" && ami != "nearestFaceAMI")
            io::refuse(tool, where + ": turbulentDigitalFilterInlet AMIMethod " + ami + " (v2412 form)");
        const std::string kernel = d.getOrDefault<std::string>("kernelType", "Gaussian");
        if (kernel != "Gaussian" && kernel != "exponential")
            io::refuse(tool, where + ": turbulentDigitalFilterInlet kernelType " + kernel);
        const std::vector<label> n = d.get<std::vector<label>>("n");
        const std::vector<double> L = d.get<std::vector<double>>("L");
        if (n.size() != 2) io::refuse(tool, where + ": turbulentDigitalFilterInlet n: not two labels");
        if (L.size() != static_cast<std::size_t>(nc == 1 ? 3 : 9))
            io::refuse(tool, where + ": turbulentDigitalFilterInlet L of the wrong size");
        io::Dictionary out;
        out.setText("type", t);
        if (const io::Entry* e = d.findEntry("patchType", false, false); e && e->isStream())
            out.set("patchType", e->stream());
        writePatchFunction1Esi2412(d, "mean", nc, size, out, wo.precision, tool, where);
        writePatchFunction1Esi2412(d, "R", nc == 1 ? 1 : 6, size, out, wo.precision, tool, where);
        out.setText("AMIMethod", ami);
        // (reverseTarget defaults to flipNormals, on.)
        if (d.getOrDefault<bool>("reverseTarget", true)) out.setText("reverseTarget", "1");
        if (ami == "faceAreaWeightAMI" && d.getOrDefault<bool>("restartUncoveredSourceFace", true))
            out.setText("restartUncoveredSourceFace", "1");
        if (d.getOrDefault<bool>("fsm", false)) out.setText("fsm", "1");
        out.setText("n", "(" + std::to_string(n[0]) + " " + std::to_string(n[1]) + ")");
        out.setText("L", numbersText(L, false, wo.precision));
        out.setText("kernelType", kernel);
        d = std::move(out);
        return;
    }
    for (const char* r : {"turbulentDFSEMInlet", "turbulentDigitalFilterInlet", "codedFixedValue", "codedMixed"})
        if (t == r) io::refuse(tool, where + ": " + t + " (not decoded yet)");
    if (t == "freestream" && has("freestreamBC")) io::refuse(tool, where + ": freestream with a freestreamBC");
    if (t == "freestreamPressure" && io::foundationDialect()) {
        // OpenFOAM 13/14: U if different, freestreamValue, supersonic always.
        static const Form of13 = {
            {{"U", K::ifDiff, "U"}, {"freestreamValue", K::keep, ""}, {"supersonic", K::always, "false"}},
            "freestreamValue"};
        applyForm(of13);
        return;
    }
    if (const auto it = forms.find(t); it != forms.end()) {
        applyForm(it->second);
        return;
    }
    if (t == "uniformTotalPressure") {
        // write(): U, phi if different, rho, psi, gamma (1 unless psi is
        // given), p0 (Function1), value (p0 at the field's time if none).
        io::Dictionary out;
        out.setText("type", t);
        for (const char* k : {"U", "phi"})
            if (const io::Entry* e = d.findEntry(k, false, false))
                if (!(e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord(k))) out.set(k, e->stream());
        out.set("rho", has("rho") ? d.lookupStream("rho") : io::TokenList{io::Token::makeWord("rho")});
        const io::TokenList psi = has("psi") ? d.lookupStream("psi") : io::TokenList{io::Token::makeWord("none")};
        out.set("psi", psi);
        if (psi.size() == 1 && psi[0].isWord("none"))
            out.set("gamma", io::TokenList{io::Token::makeLabel(1)});
        else
            out.set("gamma", scalarTokensOf(d.lookupStream("gamma")));
        if (io::foundationDialect())
            writeFunction1Of13(d, "p0", 1, out, wo, tool, where);
        else
            writeFunction1(d, "p0", 1, out, tool, where, &wo);
        std::vector<double> v;
        // decomposePar/redistributePar build each processor's patch field with
        // the mapping constructor, which sets the value to p0 at the current
        // time in every release (the value entry is not mapped); OpenFOAM 13
        // a Function1 dictionary as any other form.
        const std::string tl = tool;
        const bool mapping = tl == "decomposePar" || tl == "redistributePar";
        if (!has("value") || mapping) {
            v = fill(evaluateFunction1(d, "p0", 1, tool, where));
        }
        if (const io::Entry* e = d.findEntry("value", false, false); e && !mapping) out.set("value", e->stream());
        d = std::move(out);
        if (!v.empty()) setValue(v);
        return;
    }
    if (t == "totalPressure" || t == "fanPressure") {
        if (!has("value") && constantOf(d.lookupStream("p0"), nc).empty() &&
            !(d.lookupStream("p0").size() > 0 && d.lookupStream("p0")[0].isWord("nonuniform")))
            io::refuse(tool, where + ": " + t + " with a p0 other than a constant and no value");
        for (const char* k : {"U", "phi"})
            if (const io::Entry* e = d.findEntry(k, false, false))
                if (e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord(k)) d.remove(k);
        if (!has("rho")) d.setText("rho", "rho");
        if (!has("psi")) d.setText("psi", "none");
        // gamma is read only with a psi: 1 otherwise, whatever the file says.
        if (!has("gamma") || (d.lookupStream("psi").size() == 1 && d.lookupStream("psi")[0].isWord("none")))
            d.setText("gamma", "1");
        if (!has("value")) setValue(entryValues("p0"));
        std::vector<std::string> last;
        if (t == "fanPressure" && io::esiSince(2106)) {
            // v2412: the fan curve as TableFile writes it ("fanCurve table;"
            // and fanCurveCoeffs with its outOfBounds/interpolationScheme
            // when not the defaults, then file), then direction.
            if (has("nonDimensional")) io::refuse(tool, where + ": fanPressure nonDimensional");
            const io::Entry* fe = d.findEntry("fanCurve", false, false);
            if (fe && fe->isStream() && fe->stream().size() > 1 && !d.findDict("fanCurveCoeffs")) {
                // An inline Function1 (fanCurve table (...), ...): written as
                // that Function1 writes itself.
                io::Dictionary f1;
                writeFunction1(d, "fanCurve", 1, f1, tool, where, &wo);
                d.remove("fanCurve");
                last.clear();
                for (const io::Entry* e : f1.entries()) {
                    if (e->isDict())
                        d.set(e->keyword(), e->dict());
                    else
                        d.set(e->keyword(), e->stream());
                    last.push_back(e->keyword());
                }
                if (!has("direction")) io::refuse(tool, where + ": fanPressure without a direction");
                last.push_back("direction");
                pd.valueInPlace = true;
                reorder({"type", "U", "phi", "rho", "psi", "gamma", "p0", "value"}, last,
                        {"readerType", "hasHeaderLine"});
                return;
            }
            io::Dictionary src;
            if (const io::Dictionary* fc = d.findDict("fanCurve")) {
                src = *fc;
            } else if (const io::Dictionary* cc = d.findDict("fanCurveCoeffs")) {
                src = *cc;
                const io::TokenList& ft = d.lookupStream("fanCurve");
                if (ft.size() == 1 && ft[0].isWord()) src.setText("type", ft[0].text);
            } else {
                io::refuse(tool, where + ": fanPressure fanCurve other than a table file");
            }
            if (src.getOrDefault<std::string>("type", "") != "table" || !src.found("file"))
                io::refuse(tool, where + ": fanPressure fanCurve other than a table file");
            io::Dictionary coeffs;
            if (const io::Entry* e = src.findEntry("outOfBounds", false, false))
                if (!(e->stream().size() == 1 && e->stream()[0].isWord("clamp")))
                    coeffs.set("outOfBounds", e->stream());
            if (const io::Entry* e = src.findEntry("interpolationScheme", false, false))
                if (!(e->stream().size() == 1 && e->stream()[0].isWord("linear")))
                    coeffs.set("interpolationScheme", e->stream());
            coeffs.set("file", src.lookupStream("file"));
            for (const io::Entry* e : src.entries())
                if (e->keyword() != "type" && e->keyword() != "file" && e->keyword() != "outOfBounds" &&
                    e->keyword() != "interpolationScheme")
                    io::refuse(tool, where + ": fanPressure fanCurve entry " + e->keyword());
            d.remove("fanCurve");
            d.remove("fanCurveCoeffs");
            d.setText("fanCurve", "table");
            d.set("fanCurveCoeffs", coeffs);
            if (!has("direction")) io::refuse(tool, where + ": fanPressure without a direction");
            last = {"fanCurve", "fanCurveCoeffs", "direction"};
            pd.valueInPlace = true;
        } else if (t == "fanPressure") {
            last = {"file", "outOfBounds", "direction"};
            pd.valueInPlace = true;
        }
        reorder({"type", "U", "phi", "rho", "psi", "gamma", "p0", "value"}, last, {"readerType", "hasHeaderLine"});
    } else if (t == "prghPressure" || t == "prghTotalPressure") {
        if (!has("value")) setValue(entryValues(t == "prghPressure" ? "p" : "p0"));
        if (io::foundationDialect() && t == "prghPressure") {
            // OpenFOAM 13/14 PrghPressure::write: p, value, then rho
            // (always; default rho).
            // (after the value: the patch's trailing entries)
            const io::TokenList rho = has("rho") ? d.lookupStream("rho") : io::TokenList{io::Token::makeWord("rho")};
            reorder({"type", "p"}, {}, {"rho"});
            pd.trailing = io::Dictionary();
            pd.trailing.set("rho", rho);
        }
    } else if (t == "fixedFluxPressure" || t == "fixedFluxExtrapolatedPressure") {
        // OpenFOAM's dictionary constructor reads gradient and value when
        // both are given (a written time, as a restart reads it); without
        // them the gradient is zero and the value the patch-internal one.
        if (!(has("gradient") && has("value"))) {
            d.setText("gradient",
                      size > 0 ? entryText(std::vector<double>(static_cast<std::size_t>(size * nc), 0.0), nc, ltype, wo)
                               : listText({}, nc, ltype, wo));
            setValue(pi);
        }
        io::Dictionary out;
        for (const char* k : {"type", "gradient", "value"})
            if (const io::Entry* e = d.findEntry(k, false, false)) out.set(k, e->stream());
        d = std::move(out);
    } else if (t == "prghTotalHydrostaticPressure") {
        d.remove("p0");
    } else if (t == "variableHeightFlowRate" || t == "overset") {
        if (!has("value")) setValue(pi);
    } else if (t == "mixed") {
        // Re-evaluated as on reading (mixedFvPatchField's dictionary
        // constructor, every version), whatever the file's value:
        // f*refValue + (1 - f)*(internal + refGradient/deltaCoeffs); the
        // deltaCoeffs (the field as read on its own mesh) only matter with a
        // refGradient.
        const auto grad = entryValues("refGradient");
        const bool anyGrad = std::any_of(grad.begin(), grad.end(), [](double g) { return g != 0; });
        if (reevaluate && anyGrad && !deltaCoeffs && has("value"))
            io::notices().approximated(where, "value",
                                       "mixed with a refGradient: value kept as read (OpenFOAM evaluates it again "
                                       "with the patch's deltaCoeffs)");
        if (!has("value") || (reevaluate && (deltaCoeffs || !anyGrad))) {
            const auto ref = entryValues("refValue");
            const auto f = io::readPatchEntry(d, "valueFraction", 1, static_cast<std::size_t>(size));
            if (anyGrad && !deltaCoeffs) io::refuse(tool, where + ": mixed without a value and with a refGradient");
            std::vector<double> v(pi.size());
            for (std::size_t i = 0; i < v.size(); ++i) {
                const std::size_t face = i / static_cast<std::size_t>(nc);
                const double w = f[face];
                const double b = anyGrad ? pi[i] + grad[i] / (*deltaCoeffs)[face] : pi[i];
                v[i] = w * ref[i] + (1 - w) * b;
            }
            setValue(v);
        }
        if (io::esiSince(2112)) {
            // mixed also writes its source term (zero, never read), from v2112.
            const std::vector<double> zero(static_cast<std::size_t>(size) * static_cast<std::size_t>(nc), 0.0);
            setFieldEntry(d, "source", zero, nc, ltype, wo, size > 0);
            reorder({"type", "refValue", "refGradient", "valueFraction", "source"}, {"value"}, {});
        }
    } else if (t == "inletOutlet" || t == "outletInlet") {
        if (!has("value")) setValue(entryValues(t == "inletOutlet" ? "inletValue" : "outletValue"));
    } else if (t == "uniformFixedValue") {
        const std::vector<double> c = constantOf(d.lookupStream("uniformValue"), nc);
        if (c.empty()) io::refuse(tool, where + ": uniformValue other than a constant");
        setValue(fill(c));
        reorder({"type", "uniformValue", "value"}, {}, {});
    } else if (t == "fixedMean") {
        const io::TokenList& mv = d.lookupStream("meanValue");
        if (mv.size() == 1 && mv[0].isNumber())
            d.set("meanValue", io::TokenList{io::Token::makeWord("constant"), mv[0]});
    } else if (t == "fanPressureJump" && io::foundationDialect()) {
        // OpenFOAM 13: fixedJump writes the jump on the owner half only,
        // then phi/rho when not the default, the fanCurve or jumpTable
        // (Function1 form) and reverse when set; no value.
        for (const io::Entry* e : d.entries())
            if (const std::string& k = e->keyword(); k != "type" && k != "patchType" && k != "jump" && k != "value" &&
                                                     k != "jumpTable" && k != "fanCurve" && k != "phi" && k != "rho" &&
                                                     k != "reverse")
                io::refuse(tool, where + ": the " + k + " entry of fanPressureJump");
        io::Dictionary out;
        out.setText("type", t);
        if (has("patchType")) out.set("patchType", d.lookupStream("patchType"));
        pd.hasValue = false;
        if (cyclicOwner) {
            if (!has("jump")) throw std::runtime_error(where + ": keyword jump is undefined");
            const std::vector<double> j = entryValues("jump");
            bool uniform = size > 0;
            for (std::size_t i = 1; i < j.size(); ++i) uniform = uniform && j[i] == j[0];
            if (uniform) {
                std::string u = "uniform ";
                io::appendScalar(u, j[0], wo.precision);
                out.setText("jump", u);
            } else {
                out.setText("jump", std::string("nonuniform ") +
                                        (size > 0 ? entryText(j, 1, "scalar", wo) : listText(j, 1, "scalar", wo)));
            }
            for (const char* k : {"phi", "rho"})
                if (has(k)) {
                    const io::TokenList& v = d.lookupStream(k);
                    if (!(v.size() == 1 && v[0].isWord(k))) out.set(k, v);
                }
            writeFunction1Of13(d, has("fanCurve") ? "fanCurve" : "jumpTable", 1, out, wo, tool, where);
            if (has("reverse")) {
                const io::TokenList& v = d.lookupStream("reverse");
                const bool on = v.size() == 1 && (v[0].isWord("true") || v[0].isWord("yes") || v[0].isWord("on") ||
                                                  (v[0].isLabel() && v[0].labelValue != 0));
                if (on) out.setText("reverse", "true");
            }
        }
        d = std::move(out);
        return;
    } else if (t == "fan" && !io::foundationDialect() && io::esiVersion() >= 2412) {
        // v2412: uniformJump (owner: jump, value, jumpTable; neighbour:
        // value), phi/rho when not the defaults, then mode. A polynomial
        // jumpTable writes its coefficients on the next line.
        pd.valueInPlace = true;
        const std::string mode = d.getOrDefault<std::string>("mode", "velocity");
        if (mode != "velocity" && mode != "uniformVelocity") io::refuse(tool, where + ": fan mode " + mode);
        for (const char* k : {"phi", "rho"})
            if (has(k)) {
                const io::TokenList& v = d.lookupStream(k);
                if (v.size() == 1 && v[0].isWord(k)) d.remove(k);
            }
        if (cyclicOwner && has("jumpTable")) {
            const io::TokenList jt = d.lookupStream("jumpTable");
            if (jt.empty() || !jt[0].isWord()) io::refuse(tool, where + ": fan jumpTable form");
            if (jt[0].isWord("polynomial")) {
                std::vector<io::Token> nums;
                for (std::size_t i = 1; i < jt.size(); ++i)
                    if (jt[i].isNumber()) nums.push_back(jt[i]);
                // (an optional leading count)
                if (nums.size() % 2 == 1) nums.erase(nums.begin());
                if (nums.empty() || nums.size() > 20) io::refuse(tool, where + ": fan jumpTable polynomial size");
                io::WriteOptions o = wo;
                o.binary = false;
                // (one coefficient pair inline, more as a long list)
                const bool one = nums.size() == 2;
                std::string text = "polynomial\n        " + std::string(one ? "" : "\n") +
                                   std::to_string(nums.size() / 2) + (one ? "(" : "\n(\n");
                for (std::size_t i = 0; i < nums.size(); i += 2)
                    text += "(" + io::renderTokens(io::TokenList{nums[i]}, o) + " " +
                            io::renderTokens(io::TokenList{nums[i + 1]}, o) + (one ? ")" : ")\n");
                text += one ? ")" : ")\n";
                d.set("jumpTable", io::TokenList{io::Token::makeWord(text)});
            } else {
                io::refuse(tool, where + ": fan jumpTable " + jt[0].text);
            }
        }
        d.setText("mode", mode);
        if (cyclicOwner)
            reorder({"type", "patchType", "jump", "value", "jumpTable", "phi", "rho", "mode"}, {}, {});
        else
            reorder({"type", "patchType", "value", "phi", "rho", "mode"}, {}, {"jump", "jumpTable"});
    } else if (t == "fan") {
        // The owner half writes the jump; the neighbour half only its value.
        pd.valueInPlace = true;
        if (cyclicOwner)
            reorder({"type", "patchType", "jump", "value", "jumpTable"}, {}, {});
        else
            reorder({"type", "patchType", "value"}, {}, {"jump", "jumpTable"});
    }
}

// Patch field types of OpenFOAM's finiteVolume and meshTools libraries,
// the ones transformPoints knows without the case's `libs`. Other types are
// read as generic patch fields and written back as they are, unless a
// library in the controlDict's `libs` brings their real class.
const std::set<std::string>& finiteVolumeTypes() {
    static const std::set<std::string> s = {"SRFFreestreamVelocity",
                                            "SRFVelocity",
                                            "activePressureForceBaffleVelocity",
                                            "advective",
                                            "calculated",
                                            "codedFixedValue",
                                            "codedMixed",
                                            "extrapolatedCalculated",
                                            "cyclic",
                                            "cyclicACMI",
                                            "cyclicAMI",
                                            "cyclicJump",
                                            "cyclicSlip",
                                            "cylindricalInletVelocity",
                                            "directionMixed",
                                            "empty",
                                            "exprFixedValue",
                                            "fan",
                                            "fanPressure",
                                            "fixedFluxExtrapolatedPressure",
                                            "fixedFluxPressure",
                                            "fixedGradient",
                                            "fixedInternalValue",
                                            "fixedJump",
                                            "fixedJumpAMI",
                                            "fixedMean",
                                            "fixedMeanOutletInlet",
                                            "fixedNormalInletOutletVelocity",
                                            "fixedNormalSlip",
                                            "fixedProfile",
                                            "fixedValue",
                                            "flowRateInletVelocity",
                                            "flowRateOutletVelocity",
                                            "fluxCorrectedVelocity",
                                            "freestream",
                                            "freestreamPressure",
                                            "freestreamVelocity",
                                            "inletOutlet",
                                            "interstitialInletVelocity",
                                            "mapped",
                                            "mappedField",
                                            "mappedFixedInternalValue",
                                            "mappedFixedPushedInternalValue",
                                            "mappedFixedValue",
                                            "mappedFlowRate",
                                            "mappedVelocityFlux",
                                            "matchedFlowRateOutletVelocity",
                                            "mixed",
                                            "movingWallVelocity",
                                            "noSlip",
                                            "nonuniformTransformCyclic",
                                            "outletInlet",
                                            "outletMappedUniformInlet",
                                            "outletPhaseMeanVelocity",
                                            "partialSlip",
                                            "plenumPressure",
                                            "pressureDirectedInletOutletVelocity",
                                            "pressureDirectedInletVelocity",
                                            "pressureInletOutletParSlipVelocity",
                                            "pressureInletOutletVelocity",
                                            "pressureInletUniformVelocity",
                                            "pressureInletVelocity",
                                            "pressureNormalInletOutletVelocity",
                                            "prghPressure",
                                            "prghEntrainmentPressure",
                                            "prghTotalHydrostaticPressure",
                                            "prghTotalPressure",
                                            "prghUniformDensityHydrostaticPressure",
                                            "processor",
                                            "processorCyclic",
                                            "rotatingPressureInletOutletVelocity",
                                            "rotatingTotalPressure",
                                            "rotatingWallVelocity",
                                            "sliced",
                                            "slip",
                                            "supersonicFreestream",
                                            "surfaceNormalFixedValue",
                                            "swirlFlowRateInletVelocity",
                                            "symmetry",
                                            "symmetryPlane",
                                            "timeVaryingMappedFixedValue",
                                            "totalPressure",
                                            "totalTemperature",
                                            "transform",
                                            "translatingWallVelocity",
                                            "turbulentDFSEMInlet",
                                            "turbulentDigitalFilterInlet",
                                            "turbulentInlet",
                                            "turbulentIntensityKineticEnergyInlet",
                                            "uniformFixedGradient",
                                            "uniformFixedValue",
                                            "uniformInletOutlet",
                                            "uniformJump",
                                            "uniformJumpAMI",
                                            "uniformNormalFixedValue",
                                            "uniformTotalPressure",
                                            "variableHeightFlowRate",
                                            "variableHeightFlowRateInletVelocity",
                                            "waveSurfacePressure",
                                            "waveTransmissive",
                                            "wedge",
                                            "zeroGradient"};
    return s;
}

// The controlDict `libs` names (read as text when the dictionary cannot
// be expanded).
std::vector<std::string> controlDictLibNames(const std::filesystem::path& root, const std::string& caseDir) {
    std::vector<std::string> libs;
    try {
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary cd = io::readDictionary((root / "system" / "controlDict").string(), po);
        if (cd.found("libs"))
            for (const io::Token& t : cd.lookupStream("libs"))
                if (t.isStringOrWord()) libs.push_back(t.text);
        return libs;
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::exception&) {
    }
    static const std::regex re(R"((?:^|\n)\s*libs\s*\(([^)]*)\))");
    const std::string text = io::readFileContents((root / "system" / "controlDict").string());
    std::smatch m;
    if (std::regex_search(text, m, re)) {
        static const std::regex word(R"([A-Za-z0-9_.]+)");
        const std::string body = m[1];
        for (auto it = std::sregex_iterator(body.begin(), body.end(), word); it != std::sregex_iterator(); ++it)
            libs.push_back(it->str());
    }
    return libs;
}

// True when the controlDict loads libraries (`libs`): their patch types are
// then real classes that write their own form.
bool controlDictLibs(const std::filesystem::path& root, const std::string& caseDir) {
    bool libs = false;
    try {
        io::ParseOptions cpo;
        cpo.caseDir = caseDir;
        const io::Dictionary cd = io::readDictionary((root / "system" / "controlDict").string(), cpo);
        if (const io::Entry* e = cd.findEntry("libs", false, false))
            libs =
                !e->isStream() || e->stream().size() > 2 || (e->stream().size() == 1 && !e->stream()[0].isPunct('('));
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::exception&) {
        // A controlDict entry VelaCFD cannot expand: look for libs
        // in the text.
        static const std::regex re(R"((^|\n)\s*libs\s*\([^)]*[A-Za-z])");
        libs = std::regex_search(io::readFileContents((root / "system" / "controlDict").string()), re);
    }
    return libs;
}

// A field's internalField as GeometricField writes it: "uniform X", or
// "nonuniform List<T> " then the list on its own lines and ';' on the next.
std::string geometricValueText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& wo) {
    if (!v.empty() && allSame(v, nc)) return entryText(v, nc, type, wo) + ";\n";
    if (v.empty()) return emptyListText(type, wo.binary) + ";\n";
    std::string s = "nonuniform List<";
    s += type;
    s += "> \n";
    io::appendScalarList(s, v.data(), v.size() / static_cast<std::size_t>(nc), nc, wo);
    // ASCII: ')' and ';' on lines of their own; binary: ");".
    if (wo.binary) {
        while (!s.empty() && s.back() == '\n') s.pop_back();
    } else if (s.back() != '\n') {
        s += '\n';
    }
    return s + ";\n";
}

std::string foamFileHeader(const char* cls, const std::string& location, const std::string& name,
                           const io::WriteOptions& wo) {
    std::string s = io::fileHeader(cls, location, name, wo);
    // OpenFOAM writes the arch line in binary headers only, after the class.
    const std::size_t a = s.find("    arch ");
    if (a != std::string::npos) {
        const std::string archLine = s.substr(a, s.find('\n', a) + 1 - a);
        s.erase(a, archLine.size());
        if (wo.binary) {
            const std::size_t c = s.find("    class ");
            if (c != std::string::npos) s.insert(s.find('\n', c) + 1, archLine);
        }
    }
    return s;
}

std::string geometricFieldHeader(const char* cls, const std::string& time, const std::string& name, const char* dims,
                                 const io::WriteOptions& wo) {
    std::string s = foamFileHeader(cls, time, name, wo);
    // DimensionedField::writeData: the dimensions entry, then two new lines.
    s += "dimensions      ";
    s += dims;
    s += ";\n\n\n";
    return s;
}

// primitiveEntry::write (v2412): the tokens separated by single spaces,
// kept as one word so the writer leaves them as they are.
io::TokenList primitiveEntryText(const io::TokenList& t, const io::WriteOptions& wo) {
    for (const io::Token& k : t)
        if (k.isCompound()) return t;
    if (t.size() < 2) return t;
    std::string text;
    for (std::size_t i = 0; i < t.size(); ++i) {
        if (i) text += ' ';
        text += t[i].type == io::Token::Type::Punctuation ? std::string(1, t[i].punct)
                                                          : io::renderTokens(io::TokenList{t[i]}, wo);
    }
    return io::TokenList{io::Token::makeWord(text)};
}

// primitiveEntry::write: a generic patch field's entries other than type,
// value and nonuniform fields, every token separated by a space.
// Sub-dictionaries write their entries the same way (all of them).
void spaceDictEntries(io::Dictionary& d, const io::WriteOptions& opts, bool top) {
    std::vector<std::string> keys;
    for (const io::Entry* ce : d.entries()) keys.push_back(ce->keyword());
    for (const std::string& k : keys) {
        io::Entry* e = d.findEntry(k, false, false);
        if (!e) continue;
        if (e->isDict()) {
            spaceDictEntries(e->dict(), opts, false);
            continue;
        }
        if (top && (k == "type" || k == "value")) continue;
        if (e->stream().empty() || e->stream()[0].isWord("nonuniform")) continue;
        e->stream() = primitiveEntryText(e->stream(), opts);
    }
}

void spaceGenericEntries(io::PatchFieldData& pd, const io::WriteOptions& opts) {
    spaceDictEntries(pd.dict, opts, true);
}

void spaceIfGeneric(io::PatchFieldData& pd, const std::string& cls, const std::vector<std::string>& libNames,
                    const io::WriteOptions& opts) {
    if (io::foundationDialect() || pd.type.empty()) return;
    if (libraryPatchType(cls, pd.type, libNames) == LibraryPatchType::generic) spaceGenericEntries(pd, opts);
}

std::vector<double> patchValueOnRead(const io::FieldData& f, std::size_t q, const Patch& mp,
                                     const std::vector<label>& owner, const std::vector<double>& cells, bool libs,
                                     const io::WriteOptions& wo, const std::string& where, const char* tool,
                                     bool generic) {
    const io::PatchFieldData& pd = f.patches[q];
    const std::string& t = pd.type;
    const int nc = f.nComponents;
    const auto size = static_cast<std::size_t>(mp.size);
    // The utility links finiteVolume only (no generic patch
    // fields): other types stop OpenFOAM unless controlDict libs bring
    // them, and then their read value is not known here.
    if (!finiteVolumeTypes().count(t) && generic && !libs) {
        // A generic patch field (utilities linking genericPatchFields):
        // its value as written.
        if (!pd.hasValue) io::refuse(tool, where + ": generic patch type " + t + " without a value");
        return f.patchValues(q, size);
    }
    if (!finiteVolumeTypes().count(t))
        io::refuse(tool, where + ": patch type " + t + " (not a finiteVolume type; OpenFOAM stops on it" +
                             (libs ? " unless a controlDict library defines it)" : ")"));
    std::vector<double> pi;
    pi.reserve(size * static_cast<std::size_t>(nc));
    for (label i = 0; i < mp.size; ++i) {
        const label cell = owner[static_cast<std::size_t>(mp.start + i)];
        for (int k = 0; k < nc; ++k) pi.push_back(cells[static_cast<std::size_t>(cell) * nc + k]);
    }
    auto zeroEntry = [&](const char* key) {
        const std::vector<double> g = io::readPatchEntry(pd.dict, key, nc, size);
        return std::all_of(g.begin(), g.end(), [](double x) { return x == 0; });
    };
    if (t == "zeroGradient" || t == "extrapolatedCalculated") {
        return pi;
    } else if (t == "noSlip") {
        return std::vector<double>(size * static_cast<std::size_t>(nc), 0.0);
    } else if (t == "fixedGradient") {
        if (!zeroEntry("gradient")) io::refuse(tool, where + ": fixedGradient with a non-zero gradient");
        return pi;
    } else if (t == "slip") {
        if (nc != 1) io::refuse(tool, where + ": slip on a non-scalar field");
        return pi;
    } else if (t == "fixedFluxPressure" || t == "fixedFluxExtrapolatedPressure") {
        if (pd.hasValue && pd.dict.findEntry("gradient", false, false))
            return f.patchValues(q, size);
        else
            return pi;
    } else if (noValuePatchTypes().count(t)) {
        io::refuse(tool, where + ": patch type " + t + " (value on read not decoded yet)");
    } else {
        // Value from the file, or as OpenFOAM constructs it.
        io::PatchFieldData copy = pd;
        writtenForm(copy, pi, nc, mp.size, true, wo, where, tool, f.name);
        if (pd.hasValue) {
            return f.patchValues(q, size);
        } else if (copy.hasValue && !copy.valueUniform && copy.value.size() == size * static_cast<std::size_t>(nc)) {
            return copy.value;
        } else {
            io::refuse(tool, where + ": " + t + " without a value");
        }
    }
    io::refuse(tool, where + ": " + t + " without a value");
}

void openfoamArchLine(const std::string& path, const io::WriteOptions& wo) {
    std::string text = io::readFileContents(path);
    const std::size_t a = text.find("    arch ");
    if (a == std::string::npos) return;
    const std::string archLine = text.substr(a, text.find('\n', a) + 1 - a);
    text.erase(a, archLine.size());
    if (wo.binary) {
        const std::size_t c = text.find("    class ");
        if (c != std::string::npos) text.insert(text.find('\n', c) + 1, archLine);
    }
    io::writeFileContents(path, text, wo.compress);
}

std::vector<WordRe> parseWordRes(const std::string& arg, const std::string& option, const char* tool) {
    std::vector<WordRe> out;
    std::size_t i = 0;
    const std::size_t n = arg.size();
    auto skip = [&]() {
        while (i < n && std::isspace(static_cast<unsigned char>(arg[i]))) ++i;
    };
    skip();
    const bool list = i < n && arg[i] == '(';
    if (list) ++i;
    for (;;) {
        skip();
        if (i >= n) {
            if (list) throw std::runtime_error(option + ": missing ')'");
            break;
        }
        if (list && arg[i] == ')') {
            ++i;
            skip();
            if (i != n) throw std::runtime_error(option + ": text after ')'");
            break;
        }
        WordRe p;
        if (arg[i] == '"') {
            ++i;
            while (i < n && arg[i] != '"') {
                if (arg[i] == '\\' && i + 1 < n) ++i;
                p.text += arg[i++];
            }
            if (i >= n) throw std::runtime_error(option + ": missing closing quote");
            ++i;
            p.regex = true;
        } else {
            while (i < n && !std::isspace(static_cast<unsigned char>(arg[i])) && arg[i] != ')' && arg[i] != '(' &&
                   arg[i] != '"')
                p.text += arg[i++];
            if (p.text.empty()) throw std::runtime_error(option + ": cannot read '" + arg + "'");
        }
        out.push_back(p);
        if (!list) {
            skip();
            if (i != n) io::refuse(tool, option + " with several items outside a list");
            break;
        }
    }
    return out;
}

bool matchesWordRes(const std::vector<WordRe>& pats, const std::string& name, const char* tool) {
    for (const WordRe& p : pats) {
        if (!p.regex) {
            if (p.text == name) return true;
        } else {
            for (char c : p.text)
                if (c == '\\' || c == '[' || c == '{')
                    io::refuse(tool, "pattern \"" + p.text + "\" (only . * + ? | ( ) are supported)");
            if (std::regex_match(name, std::regex(p.text, std::regex::extended))) return true;
        }
    }
    return false;
}

// Iteration order of an OpenFOAM labelHashSet constructed with `requested`
// buckets and filled in `inserted` order (repeats ignored): identity hash,
// power-of-two capacity (at least 8), new entries at the head of their
// bucket, doubled once size/capacity exceeds 0.8.
std::vector<label> labelHashSetOrder(const std::vector<label>& inserted, label requested) {
    auto canonical = [](label n) -> std::size_t {
        std::size_t c = 8;
        while (c < static_cast<std::size_t>(n)) c *= 2;
        return c;
    };
    // (An unsized table: v1912 grows it to 8 buckets on the first insert,
    // v2412 imposes 128.)
    std::size_t cap =
        requested < 1 && !io::foundationDialect() && io::esiVersion() >= 2412 ? 128 : canonical(requested);
    std::vector<std::vector<label>> table(cap);
    std::set<label> seen;
    auto rehash = [&](std::size_t newCap) {
        std::vector<std::vector<label>> nt(newCap);
        for (const auto& bucket : table)
            for (label k : bucket) {
                auto& b = nt[static_cast<std::size_t>(k) & (newCap - 1)];
                b.insert(b.begin(), k);
            }
        table.swap(nt);
        cap = newCap;
    };
    for (label k : inserted) {
        if (!seen.insert(k).second) continue;
        auto& b = table[static_cast<std::size_t>(k) & (cap - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(seen.size()) / static_cast<double>(cap) > 0.8)
            rehash(canonical(static_cast<label>(2 * cap)));
    }
    std::vector<label> out;
    for (const auto& bucket : table) out.insert(out.end(), bucket.begin(), bucket.end());
    return out;
}

void writeCellSet(const std::filesystem::path& setsDir, const std::string& name, const std::vector<label>& keys,
                  const io::WriteOptions& wo, const std::string& location) {
    std::string body;
    if (keys.size() <= 10) {
        body = std::to_string(keys.size()) + "(";
        for (std::size_t i = 0; i < keys.size(); ++i) body += (i ? " " : "") + std::to_string(keys[i]);
        body += ")";
    } else {
        body = "\n" + std::to_string(keys.size()) + "\n(\n";
        for (label k : keys) body += std::to_string(k) + "\n";
        body += ")\n";
    }
    std::filesystem::create_directories(setsDir);
    // The labels are text in binary files too (HashSet output); the header
    // says binary (with arch) as the write format does.
    io::writeFileContents((setsDir / name).string(),
                          foamFileHeader("cellSet", location, name, wo) + body + io::fileFooter(), wo.compress);
}

GraphFormat graphFormat(const std::string& format, int precision, const char* tool) {
    GraphFormat g;
    g.format = format;
    g.precision = precision;
    if (format == "raw")
        g.ext = "xy";
    else if (format == "gnuplot")
        g.ext = "gplt";
    else if (format == "xmgr")
        g.ext = "agr";
    else if (format == "jplot")
        g.ext = "dat";
    else
        io::refuse(tool, "graphFormat " + format);
    return g;
}

void writeGraph(const std::filesystem::path& dir, const std::string& name, const std::vector<double>& x,
                const std::vector<double>& y, const GraphFormat& g) {
    std::ostringstream os;
    os.precision(g.precision);
    auto xy = [&]() {
        for (std::size_t i = 0; i < x.size(); ++i) os << std::setw(10) << x[i] << ' ' << std::setw(10) << y[i] << "\n";
    };
    // Titles and names are strings: OpenFOAM writes them quoted.
    const std::string q = "\"" + name + "\"";
    if (g.format == "raw") {
        xy();
    } else if (g.format == "jplot") {
        os << "# JPlot file\n# column 1: \"x\"\n# column 2: " << q << "\n";
        xy();
    } else if (g.format == "gnuplot") {
        os << "#set term postscript color\nset output \"" << name << ".ps\"\nset title " << q
           << " 0,0\nshow title\nset xlabel \"x\" 0,0\nshow xlabel\nset ylabel " << q
           << " 0,0\nshow ylabel\nplot'-' title " << q << " with lines; pause -1\n\n";
        xy();
    } else {
        os << "@title " << q << "\n@xaxis label \"x\"\n@yaxis label " << q << "\n@s0 legend " << q
           << "\n@target G0.S0\n@type xy\n";
        xy();
        os << "\n";
    }
    std::ofstream f(dir / (name + "." + g.ext));
    if (!f) throw std::runtime_error("cannot write " + (dir / (name + "." + g.ext)).string());
    f << os.str();
}

}  // namespace vela::utilities

namespace vela::utilities {

bool hasControlDictLibs(const std::string& caseDir, const io::ParseOptions& opts) {
    const io::Dictionary cd = io::readDictionary(caseDir + "/system/controlDict", opts);
    if (cd.found("libs") && !cd.lookupStream("libs").empty()) {
        const io::TokenList& t = cd.lookupStream("libs");
        if (!(t.size() == 2 && t[0].isPunct('(') && t[1].isPunct(')'))) return true;
    }
    return false;
}

void refuseControlDictLibs(const std::string& caseDir, const char* tool, const io::ParseOptions& opts) {
    if (hasControlDictLibs(caseDir, opts))
        io::refuse(tool, "controlDict libs (their patch types are written in their own form)");
}

namespace {
bool hasProcessorPatches(const PolyMesh& mesh) {
    for (const Patch& p : mesh.patches)
        if (p.type == "processor" || p.type == "processorCyclic") return true;
    return false;
}
}  // namespace

// What patch field constructors compute when the file has no value:
// flowRateInletVelocity (-Q/sum(rho*magSf) along the normals) and
// cyclicAMI on an all-zero stencil. Sets the value entry.
namespace {
// The OpenFOAM Foundation release in a field file's banner ("Version:  14"
// under openfoam.org), 0 for other files.
int foundationFileVersion(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    bool foundation = false;
    for (int n = 0; n < 12 && std::getline(in, line); ++n) {
        if (line.find("openfoam.org") != std::string::npos) foundation = true;
        const auto k = line.find("Version:");
        if (k == std::string::npos) continue;
        std::size_t i = k + 8;
        while (i < line.size() && line[i] == ' ') ++i;
        int v = 0;
        while (i < line.size() && std::isdigit(static_cast<unsigned char>(line[i]))) v = 10 * v + (line[i++] - '0');
        return foundation ? v : 0;
    }
    return 0;
}
}  // namespace

namespace {
// Whether the case's controlDict loads atmosphericModels (its patch types
// are constructed; without it they are generic, kept as read). The case is
// the first directory above the field file holding system/controlDict.
bool atmosphericModelsLoaded(const std::string& fieldPath) {
    std::filesystem::path d = std::filesystem::path(fieldPath).parent_path();
    for (int i = 0; i < 5 && !d.empty(); ++i, d = d.parent_path()) {
        if (!io::fileExists((d / "system" / "controlDict").string())) continue;
        for (std::string l : controlDictLibNames(d, d.string())) {
            if (l.rfind("lib", 0) == 0) l = l.substr(3);
            if (l.size() > 3 && l.compare(l.size() - 3, 3, ".so") == 0) l.resize(l.size() - 3);
            if (l == "atmosphericModels") return true;
        }
        return false;
    }
    return true;  // (no controlDict found: as before)
}
}  // namespace

void evaluateUnsetPatchValues(io::FieldData& f, const std::vector<double>& original, int nc, const PolyMesh& mesh,
                              const io::WriteOptions& wo, const std::string& path, const char* tool,
                              const char* onlyType, const std::vector<const std::vector<label>*>* fvFaces) {
    std::unique_ptr<MeshGeometry> geo;
    std::unique_ptr<Couplings> couplings;
    for (std::size_t p = 0; p < f.patches.size() && p < mesh.patches.size(); ++p) {
        if (fvFaces && p < fvFaces->size() && (*fvFaces)[p]) continue;
        io::PatchFieldData& pd = f.patches[p];
        if (onlyType && pd.type != onlyType) continue;
        const Patch& mp = mesh.patches[p];
        std::vector<double> pi;
        for (label i = 0; i < mp.size; ++i) {
            const label o = mesh.owner[static_cast<std::size_t>(mp.start + i)];
            for (int k = 0; k < nc; ++k) pi.push_back(original[static_cast<std::size_t>(o) * nc + k]);
        }
        if (pd.type == "flowRateInletVelocity" && nc == 3 && !pd.dict.findEntry("value", false, false)) {
            // Without a value the constructor evaluates it: -Q(t)/sum(rho*magSf)
            // along the face normals (rho = rhoInlet without a registered rho).
            const io::Dictionary& d = pd.dict;
            const bool volumetric = d.findEntry("volumetricFlowRate", false, false) != nullptr;
            if (io::foundationDialect() && d.findEntry("meanVelocity", false, false) &&
                !d.findEntry("profile", false, false)) {
                // (OpenFOAM 13/14 meanVelocity: -n*U(t) on every face)
                const std::string where = path + ": patch " + mp.name;
                const double u = evaluateFunction1(d, "meanVelocity", 1, tool, where)[0];
                if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                std::vector<double> v;
                for (label i = 0; i < mp.size; ++i) {
                    const Vec3 a = geo->faceAreas[mp.start + i];
                    const Vec3 n = a / mag(a);
                    v.push_back(-u * double(n.x));
                    v.push_back(-u * double(n.y));
                    v.push_back(-u * double(n.z));
                }
                pd.dict.setText("value", dictFieldText(v, 3, "vector", wo));
                pd.value = v;
                pd.valueUniform = false;
                pd.hasValue = true;
                continue;
            }
            const std::string rhoName = d.getOrDefault<std::string>("rho", "rho");
            const bool extrapolate = [&] {
                const std::string w = d.getOrDefault<std::string>("extrapolateProfile", "false");
                return w == "true" || w == "on" || w == "yes" || w == "y" || w == "1";
            }();
            const fs::path rhoFile = fs::path(path).parent_path() / rhoName;
            // OpenFOAM 13/14 profile: the flow rate's mean velocity times the
            // profile of each face (meanVelocity: U(t) area/sum(profile magSf)).
            const bool profiled = io::foundationDialect() && d.findEntry("profile", false, false);
            const bool mean = profiled && d.findEntry("meanVelocity", false, false);
            if (!extrapolate && (mean || volumetric || rhoName == "none" ||
                                 (d.findEntry("rhoInlet", false, false) && !fs::exists(rhoFile)))) {
                const std::string where = path + ": patch " + mp.name;
                const double q = evaluateFunction1(
                    d, mean ? "meanVelocity" : (volumetric ? "volumetricFlowRate" : "massFlowRate"), 1, tool, where)[0];
                const double rho = (mean || volumetric || rhoName == "none") ? 1.0 : d.get<double>("rhoInlet");
                if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                std::vector<double> prof(static_cast<std::size_t>(mp.size), 1.0);
                if (profiled) {
                    const std::vector<scalar> pr =
                        fv::flowRateInletProfile(mesh, geo->faceCentres, static_cast<label>(p), d);
                    for (std::size_t i = 0; i < prof.size(); ++i) prof[i] = double(pr[i]);
                }
                double sum = 0, area = 0;
                for (label i = 0; i < mp.size; ++i) {
                    const double m = double(mag(geo->faceAreas[mp.start + i]));
                    sum += rho * prof[static_cast<std::size_t>(i)] * m;
                    area += m;
                }
                const double avgU = -(mean ? area : 1.0) * q / sum;
                std::vector<double> v;
                for (label i = 0; i < mp.size; ++i) {
                    const Vec3 a = geo->faceAreas[mp.start + i];
                    const Vec3 n = a / mag(a);
                    const double u = avgU * prof[static_cast<std::size_t>(i)];
                    v.push_back(u * double(n.x));
                    v.push_back(u * double(n.y));
                    v.push_back(u * double(n.z));
                }
                pd.dict.setText("value", dictFieldText(v, 3, "vector", wo));
                pd.value = v;
                pd.valueUniform = false;
                pd.hasValue = true;
            }
        }
        if (pd.type == "rotatingWallVelocity" && nc == 3 && !io::foundationDialect() &&
            !pd.dict.findEntry("value", false, false)) {
            // Without a value the constructor evaluates the wall velocity:
            // Up = -omega(t) (Cf - origin) ^ axis/|axis|, less its normal
            // component (Up - n (n & Up)).
            const io::Dictionary& d = pd.dict;
            const std::string where = path + ": patch " + mp.name;
            const double om = evaluateFunction1(d, "omega", 1, tool, where)[0];
            const auto o = d.get<std::vector<double>>("origin");
            const auto ax = d.get<std::vector<double>>("axis");
            if (o.size() != 3 || ax.size() != 3) io::refuse(tool, where + ": origin and axis must be vectors");
            const double ma = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
            const double a[3] = {ax[0] / ma, ax[1] / ma, ax[2] / ma};
            if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
            std::vector<double> v;
            for (label i = 0; i < mp.size; ++i) {
                const Vec3 c = geo->faceCentres[mp.start + i];
                const double r[3] = {double(c.x) - o[0], double(c.y) - o[1], double(c.z) - o[2]};
                const double x[3] = {r[1] * a[2] - r[2] * a[1], r[2] * a[0] - r[0] * a[2], r[0] * a[1] - r[1] * a[0]};
                const double up[3] = {-om * x[0], -om * x[1], -om * x[2]};
                const Vec3 sf = geo->faceAreas[mp.start + i];
                const double ms =
                    std::sqrt(double(sf.x) * double(sf.x) + double(sf.y) * double(sf.y) + double(sf.z) * double(sf.z));
                const double n[3] = {double(sf.x) / ms, double(sf.y) / ms, double(sf.z) / ms};
                const double nu = n[0] * up[0] + n[1] * up[1] + n[2] * up[2];
                for (int k = 0; k < 3; ++k) v.push_back(up[k] - n[k] * nu);
            }
            pd.dict.setText("value", dictFieldText(v, 3, "vector", wo));
            pd.value = v;
            pd.valueUniform = false;
            pd.hasValue = true;
        }
        if (!io::foundationDialect() && io::esiVersion() >= 2412 &&
            (pd.type == "atmBoundaryLayerInletVelocity" || pd.type == "atmBoundaryLayerInletK" ||
             pd.type == "atmBoundaryLayerInletEpsilon" || pd.type == "atmBoundaryLayerInletOmega") &&
            atmosphericModelsLoaded(path)) {
            // v2412 atmBoundaryLayer: with initABL (default on) the constructor
            // sets the value to the profile at the face centres (and initABL
            // off); otherwise the value must be in the file.
            const io::Dictionary& d = pd.dict;
            const std::string where = path + ": patch " + mp.name;
            const std::string init = d.getOrDefault<std::string>("initABL", "true");
            const bool on = init == "true" || init == "on" || init == "yes" || init == "y" || init == "1";
            if (on) {
                auto scalarOr = [&](const char* k, double def) {
                    const io::Entry* e = d.findEntry(k, false, false);
                    if (!e) return def;
                    if (!e->isStream() || e->stream().size() != 1 || !e->stream()[0].isNumber())
                        io::refuse(tool, where + ": " + k + " is not a number");
                    return e->stream()[0].number();
                };
                // z0, d: uniform PatchFunction1 (ConstantField) only.
                auto patchConstant = [&](const char* k) {
                    const io::Entry* e = d.findEntry(k, false, false);
                    const io::TokenList* t = e && e->isStream() ? &e->stream() : nullptr;
                    if (t && t->size() == 1 && (*t)[0].isNumber()) return (*t)[0].number();
                    if (t && t->size() == 2 && ((*t)[0].isWord("uniform") || (*t)[0].isWord("constant")) &&
                        (*t)[1].isNumber())
                        return (*t)[1].number();
                    io::refuse(tool, where + ": " + pd.type + " " + k + " other than a uniform value");
                };
                const double kappa = scalarOr("kappa", 0.41), Cmu = scalarOr("Cmu", 0.09);
                const double C1 = scalarOr("C1", 0.0), C2 = scalarOr("C2", 1.0);
                auto unit = [&](const char* k) {
                    const std::vector<double> v = evaluateFunction1(d, k, 3, tool, where);
                    const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                    if (m < 1e-15) io::refuse(tool, where + ": " + k + " of zero magnitude");
                    return std::array<double, 3>{v[0] / m, v[1] / m, v[2] / m};
                };
                const auto flowDir = unit("flowDir"), zDir = unit("zDir");
                const double Uref = evaluateFunction1(d, "Uref", 1, tool, where)[0];
                const double Zref = evaluateFunction1(d, "Zref", 1, tool, where)[0];
                const double z0 = std::max(patchConstant("z0"), 1e-150), dd = patchConstant("d");
                if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                // boundBox(localPoints).min()
                double pmin[3] = {1e300, 1e300, 1e300};
                for (label i = 0; i < mp.size; ++i)
                    for (label k = 0; k < mesh.faceSize(mp.start + i); ++k) {
                        const Vec3 x = mesh.points[static_cast<std::size_t>(mesh.face(mp.start + i)[k])];
                        pmin[0] = std::min(pmin[0], double(x.x));
                        pmin[1] = std::min(pmin[1], double(x.y));
                        pmin[2] = std::min(pmin[2], double(x.z));
                    }
                const double groundMin = zDir[0] * pmin[0] + zDir[1] * pmin[1] + zDir[2] * pmin[2];
                const double Ustar = kappa * Uref / std::log((Zref + z0) / z0);
                std::vector<double> v;
                for (label i = 0; i < mp.size; ++i) {
                    const Vec3 c = geo->faceCentres[mp.start + i];
                    const double zc = zDir[0] * double(c.x) + zDir[1] * double(c.y) + zDir[2] * double(c.z);
                    const double z = zc - groundMin - dd + z0;
                    const double lg = std::log(z / z0);
                    if (pd.type == "atmBoundaryLayerInletVelocity") {
                        const double un = (Ustar / kappa) * lg;
                        for (int k = 0; k < 3; ++k) v.push_back(flowDir[static_cast<std::size_t>(k)] * un);
                    } else if (pd.type == "atmBoundaryLayerInletK") {
                        v.push_back(Ustar * Ustar / std::sqrt(Cmu) * std::sqrt(C1 * lg + C2));
                    } else if (pd.type == "atmBoundaryLayerInletEpsilon") {
                        v.push_back(Ustar * (Ustar * Ustar) / (kappa * z) *
                                    std::sqrt(C1 * lg + C2));  // (pow3 = s*sqr(s))
                    } else {
                        v.push_back(Ustar / (kappa * std::sqrt(Cmu) * z));
                    }
                }
                if (static_cast<int>(v.size()) != mp.size * nc) io::refuse(tool, where + ": " + pd.type);
                pd.dict.setText("initABL", "0");
                pd.dict.setText("value", dictFieldText(v, nc, nc == 1 ? "scalar" : "vector", wo));
                pd.value = v;
                pd.valueUniform = false;
                pd.hasValue = true;
            }
        }
        if (pd.type == "pressureInletOutletVelocity" && nc == 3 && foundationFileVersion(path) >= 14) {
            // OpenFOAM 14: tangentialVelocity (zero by default) shares the
            // refValue storage, which loses its normal part, and is written
            // before the value. Without a value the constructor evaluates the
            // patch (OpenFOAM 13 requires one): valueFraction = neg(Up & n)
            // (I - nn) from the patch-internal velocity, then directionMixed:
            // vf & refValue + (I - vf) & Up, in OpenFOAM's operation order.
            const bool tv = pd.dict.findEntry("tangentialVelocity", false, false) != nullptr;
            const auto n = static_cast<std::size_t>(mp.size);
            std::vector<double> r =
                tv ? io::readPatchEntry(pd.dict, "tangentialVelocity", 3, n) : std::vector<double>(n * 3, 0.0);
            if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
            std::vector<double> nx(n * 3);
            for (std::size_t i = 0; i < n; ++i) {
                const Vec3 a = geo->faceAreas[mp.start + static_cast<label>(i)];
                const double m = double(mag(a));
                const double nn[3] = {double(a.x) / m, double(a.y) / m, double(a.z) / m};
                for (int k = 0; k < 3; ++k) nx[i * 3 + k] = nn[k];
                double* t = &r[i * 3];
                const double tn = nn[0] * t[0] + nn[1] * t[1] + nn[2] * t[2];
                for (int k = 0; k < 3; ++k) t[k] -= nn[k] * tn;
            }
            const bool hadValue = pd.dict.findEntry("value", false, false) != nullptr;
            io::TokenList valueStream;
            if (hadValue) {
                valueStream = pd.dict.findEntry("value", false, false)->stream();
                pd.dict.remove("value");
            }
            pd.dict.remove("tangentialVelocity");
            pd.dict.setText("tangentialVelocity", dictFieldText(r, 3, "vector", wo));
            if (hadValue) {
                pd.dict.set("value", valueStream);
            } else {
                std::vector<double> v(pi);
                for (std::size_t i = 0; i < n; ++i) {
                    const double* nn = &nx[i * 3];
                    const double* u = &pi[i * 3];
                    const double un = nn[0] * u[0] + nn[1] * u[1] + nn[2] * u[2];
                    const double f = un < 0 ? 1.0 : 0.0;  // neg(phip)
                    // vf = f (I - nn) (symmetric); g = I - vf.
                    double vf[3][3], g[3][3];
                    for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b) {
                            vf[a][b] = f * ((a == b ? 1.0 : 0.0) - nn[a] * nn[b]);
                            g[a][b] = (a == b ? 1.0 : 0.0) - vf[a][b];
                        }
                    const double* t = &r[i * 3];
                    for (int a = 0; a < 3; ++a)
                        v[i * 3 + a] = (vf[a][0] * t[0] + vf[a][1] * t[1] + vf[a][2] * t[2]) +
                                       (g[a][0] * u[0] + g[a][1] * u[1] + g[a][2] * u[2]);
                }
                pd.dict.setText("value", dictFieldText(v, 3, "vector", wo));
                pd.value = v;
                pd.valueUniform = false;
                pd.hasValue = true;
            }
        }
        if (pd.type == "flowRateOutletVelocity" && nc == 3 && !pd.dict.findEntry("value", false, false)) {
            // Without a value the constructor evaluates it: the patch-internal
            // velocity with its outward normal part scaled (or shifted) to the
            // flow rate Q(t) (volumetric, or rho none; else refused).
            const io::Dictionary& d = pd.dict;
            const bool volumetric = d.findEntry("volumetricFlowRate", false, false) != nullptr;
            const std::string where = path + ": patch " + mp.name;
            if (!volumetric && d.getOrDefault<std::string>("rho", "rho") != "none")
                io::refuse(tool, where + ": flowRateOutletVelocity with a mass flow rate and no value");
            const double q =
                evaluateFunction1(d, volumetric ? "volumetricFlowRate" : "massFlowRate", 1, tool, where)[0];
            if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
            const auto n = static_cast<std::size_t>(mp.size);
            std::vector<double> nx(n * 3), up(pi), nup(n), magSf(n);
            double est = 0, sumSf = 0;
            for (std::size_t i = 0; i < n; ++i) {
                const Vec3 a = geo->faceAreas[mp.start + static_cast<label>(i)];
                const double m = double(mag(a));
                magSf[i] = m;
                const double nn[3] = {double(a.x) / m, double(a.y) / m, double(a.z) / m};
                for (int k = 0; k < 3; ++k) nx[i * 3 + k] = nn[k];
                const double* u = &up[i * 3];
                double s = nn[0] * u[0] + nn[1] * u[1] + nn[2] * u[2];
                for (int k = 0; k < 3; ++k) up[i * 3 + k] -= s * nn[k];
                nup[i] = std::max(s, 0.0);
                est += m * nup[i];
                sumSf += m;
            }
            for (std::size_t i = 0; i < n; ++i) {
                if (est > 0.5 * q)
                    nup[i] *= std::abs(q) / std::abs(est);
                else
                    nup[i] += (q - est) / sumSf;
                for (int k = 0; k < 3; ++k) up[i * 3 + k] += nup[i] * nx[i * 3 + k];
            }
            pd.dict.setText("value", dictFieldText(up, 3, "vector", wo));
            pd.value = up;
            pd.valueUniform = false;
            pd.hasValue = true;
        }
        if (pd.type == "pressureInletOutletVelocity" && nc == 3 && io::foundationDialect() &&
            !pd.dict.findEntry("value", false, false)) {
            // (OpenFOAM 13 requires a value; 14 evaluates the patch.)
            if (foundationFileVersion(path) < 14)
                io::refuse(tool, path + ": patch " + mp.name + ": pressureInletOutletVelocity without a value");
            // OpenFOAM 14 evaluates it without a value: the patch-internal
            // velocity, reduced to its normal part on faces where that part
            // points into the domain (U.n < 0).
            // On those faces the tangential part of tangentialVelocity(t)
            // is added.
            std::vector<double> tv(3, 0.0);
            if (pd.dict.findEntry("tangentialVelocity", false, false))
                tv = evaluateFunction1(pd.dict, "tangentialVelocity", 3, tool, path + ": patch " + mp.name);
            if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
            std::vector<double> v(pi), rv(pi.size());
            for (label i = 0; i < mp.size; ++i) {
                const Vec3 a = geo->faceAreas[mp.start + i];
                const double m = double(mag(a)) + 1e-300;
                const double nn[3] = {double(a.x) / m, double(a.y) / m, double(a.z) / m};
                double* u = &v[static_cast<std::size_t>(i) * 3];
                double* r = &rv[static_cast<std::size_t>(i) * 3];
                const double un = nn[0] * u[0] + nn[1] * u[1] + nn[2] * u[2];
                const double tn = nn[0] * tv[0] + nn[1] * tv[1] + nn[2] * tv[2];
                for (int k = 0; k < 3; ++k) r[k] = tv[k] - tn * nn[k];
                if (un < 0)
                    for (int k = 0; k < 3; ++k) u[k] = un * nn[k] + r[k];
            }
            // (The tangential velocity it writes is that tangential part,
            // face by face, once mapped.)
            if (pd.dict.findEntry("tangentialVelocity", false, false)) {
                io::WriteOptions ao = wo;
                ao.binary = false;
                ao.precision = 0;  // (exact: written at the file's precision)
                pd.dict.setText("tangentialVelocity",
                                mp.size > 0 ? entryText(rv, 3, "vector", ao) : listText(rv, 3, "vector", ao));
            }
            pd.dict.setText("value", dictFieldText(v, 3, "vector", wo));
            pd.value = v;
            pd.valueUniform = false;
            pd.hasValue = true;
        }
        if ((pd.type == "cyclicAMI" || pd.type == "cyclicPeriodicAMI") &&
            (mp.type == "cyclicAMI" || mp.type == "cyclicPeriodicAMI") && mp.size > 0 &&
            !pd.dict.findEntry("value", false, false) && !hasProcessorPatches(mesh)) {
            // Without a value the constructor evaluates the coupled patch:
            // w*patchInternal + (1-w)*neighbour, the neighbour side
            // AMI-interpolated (low-weight faces: own cell) and transformed.
            if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
            if (!couplings) couplings = std::make_unique<Couplings>(buildCouplings(mesh, *geo));
            const Couplings& c = *couplings;
            const label g0 = c.patchGhostStart[p];
            if (g0 < 0) io::refuse(tool, path + ": patch " + mp.name + ": " + pd.type + " without a value");
            std::vector<double> v(static_cast<std::size_t>(mp.size) * nc);
            // The AMI weights (face-overlap areas) round differently from
            // OpenFOAM's, so only an all-zero stencil is exact.
            for (label i = 0; i < mp.size; ++i) {
                const label g = g0 + i;
                bool zero = true;
                for (int j = 0; j < nc; ++j) zero = zero && pi[static_cast<std::size_t>(i) * nc + j] == 0;
                for (label k = c.donorOffsets[g]; k < c.donorOffsets[g + 1]; ++k)
                    for (int j = 0; j < nc; ++j)
                        zero = zero && original[static_cast<std::size_t>(c.donorCells[k]) * nc + j] == 0;
                if (!zero)
                    io::refuse(tool, path + ": patch " + mp.name + ": " + pd.type +
                                         " without a value on a nonzero field (OpenFOAM interpolates it from the other "
                                         "side, rounding included)");
            }
            for (label i = 0; i < mp.size; ++i) {
                const label g = g0 + i;
                const label d0 = c.donorOffsets[g], d1 = c.donorOffsets[g + 1];
                const int t = c.ghostTransform[g];
                if (t >= 0 && nc != 1 && nc != 3)
                    io::refuse(tool, path + ": patch " + mp.name + ": transformed " + pd.type + " without a value");
                double s[9] = {};
                for (label k = d0; k < d1; ++k) {
                    const double w = double(c.donorWeights[k]);
                    const double* x = &original[static_cast<std::size_t>(c.donorCells[k]) * nc];
                    for (int j = 0; j < nc; ++j) s[j] = k == d0 ? w * x[j] : s[j] + w * x[j];
                }
                if (t >= 0 && nc == 3) {
                    const Tensor& R = c.transforms[static_cast<std::size_t>(t)];
                    const Vec3 r = transform(R, Vec3(s[0], s[1], s[2]));
                    s[0] = double(r.x);
                    s[1] = double(r.y);
                    s[2] = double(r.z);
                }
                const double w = double(c.weight[g]);
                for (int j = 0; j < nc; ++j)
                    v[static_cast<std::size_t>(i) * nc + j] =
                        w * pi[static_cast<std::size_t>(i) * nc + j] + (1.0 - w) * s[j];
            }
            static const char* names[10] = {"", "scalar", "", "vector", "", "", "symmTensor", "", "", "tensor"};
            pd.dict.setText("value", dictFieldText(v, nc, names[nc], wo));
            pd.value = v;
            pd.valueUniform = false;
            pd.hasValue = true;
        }
        if (pd.type == "cyclicACMI" && mp.type == "cyclicACMI" && mp.size > 0 &&
            !pd.dict.findEntry("value", false, false)) {
            // Without a value the constructor evaluates the coupled patch,
            // blended with the non-overlap patch: exact here only for a
            // field that is zero everywhere.
            for (double x : original)
                if (x != 0)
                    io::refuse(tool, path + ": patch " + mp.name +
                                         ": cyclicACMI without a value on a nonzero field (OpenFOAM interpolates it "
                                         "across the couple)");
            std::vector<double> v(static_cast<std::size_t>(mp.size) * nc, 0.0);
            static const char* names[10] = {"", "scalar", "", "vector", "", "", "symmTensor", "", "", "tensor"};
            pd.dict.setText("value", dictFieldText(v, nc, names[nc], wo));
            pd.value = v;
            pd.valueUniform = false;
            pd.hasValue = true;
        }
    }
}

void rewritePatchesAsRead(io::FieldData& f, const std::vector<double>& original, int nc, const PolyMesh& mesh,
                          const io::WriteOptions& wo, const std::string& path, const char* tool,
                          const std::string& fieldName, const std::vector<const std::vector<label>*>* fvFaces) {
    evaluateUnsetPatchValues(f, original, nc, mesh, wo, path, tool, nullptr, fvFaces);
    std::unique_ptr<MeshGeometry> geo;
    for (std::size_t p = 0; p < f.patches.size(); ++p) {
        io::PatchFieldData& pd = f.patches[p];
        const Patch& mp = mesh.patches[p];
        const std::vector<label>* fv = fvFaces && p < fvFaces->size() ? (*fvFaces)[p] : nullptr;
        std::vector<double> pi;
        const label size = fv ? static_cast<label>(fv->size()) : mp.size;
        for (label i = 0; i < size; ++i) {
            const label o =
                mesh.owner[static_cast<std::size_t>(fv ? (*fv)[static_cast<std::size_t>(i)] : mp.start + i)];
            for (int k = 0; k < nc; ++k) pi.push_back(original[static_cast<std::size_t>(o) * nc + k]);
        }
        if (fv) {
            // A mapped wall: its value must be given (nothing is evaluated).
            if (pd.type == "mixed")
                io::refuse(tool, path + ": patch " + mp.name + ": " + pd.type + " on a non-conformal mapped wall");
        }
        std::vector<double> dc;
        if (pd.type == "mixed" && !fv) {
            if (!geo) geo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
            for (label i = 0; i < mp.size; ++i) {
                const label face = mp.start + i;
                const Vec3 n = geo->faceAreas[face] / mag(geo->faceAreas[face]);
                const Vec3 delta = n * dot(n, geo->faceCentres[face] - geo->cellCentres[mesh.owner[face]]);
                dc.push_back(1.0 / double(mag(delta)));
            }
        }
        writtenForm(pd, pi, nc, size, true, wo, path + ": patch " + mp.name, tool, fieldName,
                    dc.empty() ? nullptr : &dc);
        if (pd.type != "cyclicAMI" && pd.type != "cyclicACMI" && noValuePatchTypes().count(pd.type))
            pd.hasValue = false;
        if (size == 0) emptyPatchEntries(pd, nc, wo);
    }
}

void emptyPatchEntries(io::PatchFieldData& pd, int nc, const io::WriteOptions& wo) {
    static const char* names[10] = {"", "scalar", "", "vector", "", "", "symmTensor", "", "", "tensor"};
    const std::string empty = emptyListText(names[nc], wo.binary);
    std::vector<std::string> keys;
    for (const io::Entry* e : pd.dict.entries())
        if (e->isStream() && !e->stream().empty() &&
            (e->stream()[0].isWord("uniform") || e->stream()[0].isWord("nonuniform")))
            keys.push_back(e->keyword());
    for (const std::string& k : keys) {
        // (valueFraction is a scalar list whatever the field type.)
        if (k == "valueFraction")
            pd.dict.setText(k, emptyListText("scalar", wo.binary));
        else
            pd.dict.setText(k, empty);
    }
    if (pd.hasValue) {
        pd.valueInPlace = true;
        pd.value.clear();
        pd.dict.setText("value", empty);
    }
}

// OpenFOAM 13's object names of a time directory: files with an OpenFOAM
// header, in the order of Foam::readDir's HashSet (capacity 128)
// (Foam::readDir's backup names dropped, ".gz" taken off).
std::vector<std::string> foamHeadedFiles(const fs::path& dir) {
    std::vector<std::string> out;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        std::string name = e.path().filename().string();
        if (!name.empty() && name.back() == '~') continue;
        if (const auto dot = name.rfind('.'); dot != std::string::npos && dot > 0) {
            const std::string ext = name.substr(dot + 1);
            if (ext == "bak" || ext == "BAK" || ext == "old" || ext == "save") continue;
        }
        if (fieldClass(e.path().string()).empty()) continue;
        // (OpenFOAM 13's readDir also takes the variants ".gz" and ".orig"
        // off: p.orig is read as p.)
        for (const char* v : {".gz", ".orig"}) {
            const std::size_t n = std::char_traits<char>::length(v);
            if (name.size() > n && name.compare(name.size() - n, n, v) == 0) {
                name.resize(name.size() - n);
                break;
            }
        }
        out.push_back(name);
    }
    // readDir's names come from a HashSet filled in directory order (taken
    // as sorted); the IOobjectList is then filled in its order.
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    FoamHashOrder dirSet(128);
    for (const std::string& n : out) dirSet.insert(n);
    return dirSet.keys();
}

std::vector<std::string> foamClassFieldOrder(const std::vector<std::string>& objects,
                                             const std::map<std::string, std::string>& files, const std::string& cls) {
    // IOobjectList::lookupClass: a table sized by all the objects, filled
    // in the order of the table of all the objects.
    std::size_t n = 0;
    for (const std::string& o : objects) n += files.count(o) && files.at(o) == cls;
    if (n == 0) return {};
    FoamHashOrder table(objects.size());
    for (const std::string& o : objects)
        if (files.count(o) && files.at(o) == cls) table.insert(o);
    return table.keys();
}

// OpenFOAM's timeSelector: a single value picks the nearest time, ranges
// a:b are inclusive.
std::vector<io::TimeDir> selectTimeRanges(const std::vector<io::TimeDir>& times, const std::string& ranges) {
    std::string r = ranges;
    std::replace(r.begin(), r.end(), ',', ' ');
    std::vector<bool> sel(times.size(), false);
    std::size_t pos = 0;
    while (pos < r.size()) {
        while (pos < r.size() && r[pos] == ' ') ++pos;
        std::size_t end = r.find(' ', pos);
        if (end == std::string::npos) end = r.size();
        if (end > pos) {
            const std::string item = r.substr(pos, end - pos);
            const auto colon = item.find(':');
            if (colon == std::string::npos) {
                const double v = std::stod(item);
                std::size_t best = 0;
                for (std::size_t i = 1; i < times.size(); ++i)
                    if (std::abs(times[i].value - v) < std::abs(times[best].value - v)) best = i;
                if (!times.empty()) sel[best] = true;
            } else {
                const std::string a = item.substr(0, colon), b = item.substr(colon + 1);
                const double lo = a.empty() ? -1e300 : std::stod(a), hi = b.empty() ? 1e300 : std::stod(b);
                for (std::size_t i = 0; i < times.size(); ++i)
                    if (times[i].value >= lo && times[i].value <= hi) sel[i] = true;
            }
        }
        pos = end;
    }
    std::vector<io::TimeDir> out;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (sel[i]) out.push_back(times[i]);
    return out;
}

// Time::readDict: OptimisationSwitches in the controlDict are reported
// entry by entry (simpleObjectRegistry::setValues), and an enabled
// write-now signal says so. Prints nothing without them.
void printTimeDefaults(const std::string& caseDir) {
    if (!io::foundationDialect() || !writeOptionalEntries(caseDir)) return;
    const io::Dictionary cd = io::readDictionary((std::filesystem::path(caseDir) / "system" / "controlDict").string());
    // Time::setControls: startFrom, then adjustTimeStep.
    if (!cd.found("startFrom")) std::cout << "Default: startFrom latestTime in \"system/controlDict\"\n";
    if (!cd.found("adjustTimeStep")) std::cout << "Default: adjustTimeStep false in \"system/controlDict\"\n";
}

void printOptimisationSwitches(const io::ControlDict& control, const char* tool) {
    // DebugSwitches come first. Only switches known to be registered in
    // the cases' libraries are printed (an unregistered one reads
    // "<name> (unregistered)", which depends on what is loaded).
    if (const io::Dictionary* ds = control.dict.findDict("DebugSwitches"); ds && !ds->empty()) {
        static const std::set<std::string> registered = {"overset", "dynamicOversetFvMesh", "cellVolumeWeight",
                                                         "GAMGAgglomeration"};
        std::cout << "Overriding DebugSwitches according to controlDict\n";
        for (const io::Entry* e : ds->entries()) {
            // Compressible turbulence/thermo types live in libraries a
            // utility does not link: unregistered unless controlDict loads
            // libraries.
            // foamyQuadMesh's own classes (libcv2DMesh) are never loaded
            // by the other utilities.
            static const std::set<std::string> mesherOnly = {"shortEdgeFilter2D"};
            if (!e->isDict() && ((e->keyword().rfind("compressible::", 0) == 0 && !control.dict.findEntry("libs")) ||
                                 mesherOnly.count(e->keyword()))) {
                std::cout << "    " << e->keyword() << " (unregistered)\n";
                continue;
            }
            // Lagrangian types live in libraries no utility links.
            // (shortEdgeFilter2D: in foamyQuadMesh's library.)
            static const std::set<std::string> lagrangian = {"particle", "MUCSheterogeneousRate"};
            if (!e->isDict() && !control.dict.findEntry("libs") &&
                (lagrangian.count(e->keyword()) ||
                 (e->keyword() == "shortEdgeFilter2D" && std::string(tool) != "foamyQuadMesh"))) {
                std::cout << "    " << e->keyword() << " (unregistered)\n";
                continue;
            }
            // pointBoundaryMesh is in libOpenFOAM; drivenLinearMotion in
            // meshTools, which blockMesh, topoSet, mergeMeshes and setFields
            // link.
            // MULES: in libfiniteVolume, which these OpenFOAM 13 utilities
            // link (damBreakPorousBaffle merges damBreakLaminar's switch).
            static const std::set<std::string> meshTools = {"blockMesh", "topoSet", "mergeMeshes", "setFields"};
            static const std::set<std::string> finiteVolumeTools = {"createBaffles", "setFields"};
            const bool known = registered.count(e->keyword()) || e->keyword() == "pointBoundaryMesh" ||
                               (e->keyword() == "MULES" && io::foundationDialect() && finiteVolumeTools.count(tool)) ||
                               (e->keyword() == "drivenLinearMotion" && meshTools.count(tool));
            if (e->isDict() || !known)
                io::refuse(tool,
                           "DebugSwitches entry " + e->keyword() + " (whether OpenFOAM registers it is not known)");
            std::string v;
            for (const io::Token& t : e->stream()) v += (v.empty() ? "" : " ") + t.toString();
            std::string k = e->keyword();
            if (k.size() < 15) k.resize(15, ' ');
            std::cout << "    " << k << " " << v << ";\n\n";
        }
    }
    if (const io::Dictionary* is = control.dict.findDict("InfoSwitches"); is && !is->empty())
        io::refuse(tool, "InfoSwitches in the controlDict");
    if (const io::Dictionary* os = control.dict.findDict("OptimisationSwitches"); os && !os->empty()) {
        std::cout << "Overriding OptimisationSwitches according to controlDict\n";
        for (const io::Entry* e : os->entries()) {
            if (e->isDict()) io::refuse(tool, "OptimisationSwitches sub-dictionaries");
            // (localAMIComm: which ranks take part in AMI exchanges; no effect on results.)
            static const std::set<std::string> known = {"writeNowSignal",
                                                        "stopAtWriteNowSignal",
                                                        "fileModificationSkew",
                                                        "fileModificationChecking",
                                                        "commsType",
                                                        "floatTransfer",
                                                        "nProcsSimpleSum",
                                                        "maxThreadFileBufferSize",
                                                        "maxMasterFileBufferSize",
                                                        "fileHandler",
                                                        "localAMIComm",
                                                        "useCombinedWallPatch"};
            if (!known.count(e->keyword())) io::refuse(tool, "OptimisationSwitches entry " + e->keyword());
            std::string v;
            for (const io::Token& t : e->stream()) v += (v.empty() ? "" : " ") + t.toString();
            std::string k = e->keyword();
            if (k.size() < 15) k.resize(15, ' ');
            std::cout << "    " << k << " " << v << ";\n\n";
            if (e->keyword() == "writeNowSignal" && std::stol(v) >= 0)
                std::cout << "sigWriteNow : Enabling writing upon signal " << v << "\n";
            if (e->keyword() == "stopAtWriteNowSignal" && std::stol(v) >= 0)
                std::cout << "sigStopAtWriteNow : Enabling writing and stopping upon signal " << v << "\n";
            if (e->keyword() == "fileHandler" && v != "uncollated") io::refuse(tool, "fileHandler " + v);
        }
    }
    if (const io::Entry* wc = control.dict.findEntry("writeCompression", false, false);
        wc && wc->isStream() && wc->stream().size() == 1 && wc->stream()[0].isWord() && !io::foundationDialect() &&
        io::esiVersion() >= 2412) {
        // IOstreamOption::compressionEnum (v2412): Switch names only.
        static const std::set<std::string> switches = {"false", "true", "no", "yes", "off", "on", "none",
                                                       "any",   "0",    "1",  "f",   "t",   "n",  "y"};
        const std::string w = wc->stream()[0].text;
        if (!switches.count(w))
            std::cout << "--> FOAM Warning : \n    From static Foam::IOstreamOption::compressionType "
                         "Foam::IOstreamOption::compressionEnum(const Foam::word&, compressionType)\n    in file "
                         "db/options/IOstreamOption.C at line 189\n    Unknown compression specifier '"
                      << w << "' using compression off\n";
    }
    if (control.writeCompression && control.writeFormat == "binary" && !io::foundationDialect() &&
        io::esiVersion() >= 2412 && !control.file.empty()) {
        // Time::readDict (v2412) warns and turns compression off, naming the
        // lines of the controlDict's entries (after its FoamFile header).
        const std::string text = io::readFileContents(control.file);
        std::size_t i = 0, line = 1, first = 0, last = 0;
        int depth = 0;
        bool inHeader = false;
        while (i < text.size()) {
            const char c = text[i];
            if (c == '\n') {
                ++line, ++i;
            } else if (std::isspace(static_cast<unsigned char>(c))) {
                ++i;
            } else if (text.compare(i, 2, "//") == 0) {
                while (i < text.size() && text[i] != '\n') ++i;
            } else if (text.compare(i, 2, "/*") == 0) {
                const std::size_t e = text.find("*/", i + 2);
                const std::size_t stop = e == std::string::npos ? text.size() : e + 2;
                line += static_cast<std::size_t>(std::count(text.begin() + static_cast<std::ptrdiff_t>(i),
                                                            text.begin() + static_cast<std::ptrdiff_t>(stop), '\n'));
                i = stop;
            } else {
                std::size_t j = i;
                while (j < text.size() && !std::isspace(static_cast<unsigned char>(text[j])) &&
                       text.compare(j, 2, "//") != 0 && text.compare(j, 2, "/*") != 0)
                    ++j;
                const std::string word = text.substr(i, j - i);
                if (first == 0 && depth == 0 && word == "FoamFile") {
                    inHeader = true;
                } else if (inHeader) {
                    for (char ch : word) depth += ch == '{' ? 1 : ch == '}' ? -1 : 0;
                    if (depth == 0 && word.find('}') != std::string::npos) inHeader = false;
                } else {
                    if (first == 0) first = line;
                    last = line;
                }
                i = j;
            }
        }
        std::cout << "--> FOAM Warning : \n    From virtual void Foam::Time::readDict()\n    in file "
                     "db/Time/TimeIO.C at line 403\n    Reading \"system/controlDict\" at line "
                  << first << " to " << last
                  << "\n    Disabled output compression for non-ascii format (inefficient/ineffective)\n";
    }
    // Time::setMonitoring (v2412), after readDict: a controlDict
    // `profiling` dictionary (unless `active false`) starts profiling.
    if (!io::foundationDialect() && io::esiVersion() >= 2412)
        if (const io::Dictionary* pd = control.dict.findDict("profiling"); pd && pd->getOrDefault<bool>("active", true))
            std::cout << "profiling initialized\n";
}

// The absolute path OpenFOAM names a file by (from $PWD, like its cwd()).
std::string absolutePath(const std::filesystem::path& p) {
    if (p.is_absolute()) return p.lexically_normal().string();
    std::filesystem::path cwd = std::filesystem::current_path();
    if (const char* pwd = std::getenv("PWD")) {
        std::error_code ec;
        if (std::filesystem::equivalent(pwd, cwd, ec)) cwd = pwd;
    }
    return (cwd / p).lexically_normal().string();
}

// IOobject::readHeader on a file of a time directory: true if it starts
// with a FoamFile header; else prints OpenFOAM's warning and returns false.
bool checkHeader(const char* tool, const std::filesystem::path& file, const std::string& location,
                 const std::string& name) {
    const std::string text = io::readFileContents(file.string());
    std::size_t i = 0, line = 1;
    while (i < text.size()) {
        const char c = text[i];
        if (c == '\n') {
            ++line, ++i;
        } else if (std::isspace(static_cast<unsigned char>(c))) {
            ++i;
        } else if (text.compare(i, 2, "//") == 0) {
            while (i < text.size() && text[i] != '\n') ++i;
        } else if (text.compare(i, 2, "/*") == 0) {
            const std::size_t e = text.find("*/", i + 2);
            const std::size_t stop = e == std::string::npos ? text.size() : e + 2;
            line += static_cast<std::size_t>(
                std::count(text.begin() + static_cast<long>(i), text.begin() + static_cast<long>(stop), '\n'));
            i = stop;
        } else {
            break;
        }
    }
    const bool foamFile = text.compare(i, 8, "FoamFile") == 0 &&
                          (i + 8 == text.size() || !(std::isalnum(static_cast<unsigned char>(text[i + 8])) ||
                                                     text[i + 8] == '_' || text[i + 8] == '.'));
    if (foamFile) {
        static const std::regex format(R"(FoamFile\s*\{[^}]*\bformat\s+\w+\s*;)");
        static const std::regex cls(R"(FoamFile\s*\{[^}]*\bclass\s+[A-Za-z0-9_:<>]+\s*;)");
        const std::string head = text.substr(i, 4096);
        if (!std::regex_search(head, format) || !std::regex_search(head, cls))
            io::refuse(tool, file.string() + ": FoamFile header without format or class");
        return true;
    }
    std::cout << "--> FOAM Warning : \n"
                 "    From function bool Foam::IOobject::readHeader(Foam::Istream&)\n"
                 "    in file db/IOobject/IOobjectReadHeader.C at line 118\n"
                 "    Reading \""
              << absolutePath(file) << "\" at line " << line
              << "\n"
                 "    First token could not be read or is not the keyword 'FoamFile'\n\n"
                 "Check header is of the form:\n\n"
                 "/*--------------------------------*- C++ -*----------------------------------*\\\n"
                 "| =========                 |                                                 |\n"
                 "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
                 "|  \\\\    /   O peration     | Version:                                        |\n"
                 "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n"
                 "|    \\\\/     M anipulation  |                                                 |\n"
                 "\\*---------------------------------------------------------------------------*/\n"
                 "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       IOobject;\n"
                 "    location    \""
              << location << "\";\n    object      " << name
              << ";\n}\n"
                 "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
    return false;
}

// fileName::isBackup.
bool isBackup(const std::string& s) {
    if (s.empty()) return false;
    if (s.back() == '~') return true;
    const auto dot = s.rfind('.');
    if (dot == std::string::npos || s.find('/', dot) != std::string::npos) return false;
    const std::string ext = s.substr(dot + 1);
    return ext == "bak" || ext == "BAK" || ext == "old" || ext == "save";
}

bool validFileName(const std::string& s) {
    for (char c : s)
        if (std::isspace(static_cast<unsigned char>(c)) || c == '"' || c == '\'' || c == '\\' || c == '/' || c == ';' ||
            c == '{' || c == '}')
            return false;
    return !s.empty();
}

// IOobjectList of a time directory: the header warnings OpenFOAM prints, in
// directory order.
void warnFilesWithoutHeader(const char* tool, const std::filesystem::path& dir, const std::string& location) {
    std::error_code ec;
    for (const auto& e : std::filesystem::directory_iterator(dir, ec)) {
        std::string n = e.path().filename().string();
        if (!validFileName(n) || isBackup(n) || !e.is_regular_file(ec)) continue;
        if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0) n.resize(n.size() - 3);
        checkHeader(tool, dir / n, location, n);
    }
}

// True when the Function1 entry `key` is constant in time.
static bool isConstantFunction1(const io::Dictionary& d, const std::string& key, int nc, const char* kTool) {
    if (nc == 1) return fv::Function1<scalar>::New(key, d)->isConstant();
    if (nc == 3) return fv::Function1<Vec3>::New(key, d)->isConstant();
    io::refuse(kTool, d.sourceName() + ": uniformValue of a " + std::to_string(nc) + "-component point field");
}

void lumpedPointWrittenForm(io::PatchFieldData& pd, bool owner, const std::string& where, const io::WriteOptions& wo,
                            const char* tool) {
    io::Dictionary od;
    od.setText("type", pd.type);
    if (!io::foundationDialect() && io::esiVersion() >= 2412) {
        if (const io::Entry* ce = pd.dict.findEntry("controllers", false, false)) {
            std::vector<std::string> names;
            if (ce->isStream())
                for (const io::Token& tk : ce->stream())
                    if (tk.isWord()) names.push_back(tk.text);
            if (names.size() > 10) io::refuse(tool, where + ": more than 10 lumpedPointDisplacement controllers");
            if (!names.empty()) {
                std::string txt = std::to_string(names.size()) + "(";
                for (std::size_t i = 0; i < names.size(); ++i) txt += (i ? " " : "") + names[i];
                od.setText("controllers", txt + ")");
            }
        }
        if (owner) {
            std::string dw = "(0 0)";
            if (pd.dict.findEntry("dataWritten", false, false)) {
                const auto v = pd.dict.get<std::vector<double>>("dataWritten");
                if (v.size() != 2) io::refuse(tool, where + ": dataWritten is not two numbers");
                dw = "(";
                io::appendScalar(dw, v[0], wo.precision);
                dw += " ";
                io::appendScalar(dw, v[1], wo.precision);
                dw += ")";
            }
            od.setText("dataWritten", dw);
        }
    }
    if (const io::Entry* ve = pd.dict.findEntry("value", false, false)) {
        if (ve->isStream()) od.set("value", ve->stream());
        pd.valueInPlace = true;
    }
    pd.dict = std::move(od);
}

bool makesLumpedPointMovement(const io::FieldData& f) {
    if (io::foundationDialect() || io::esiVersion() < 2412) return false;
    return std::any_of(f.patches.begin(), f.patches.end(),
                       [](const io::PatchFieldData& pd) { return pd.type == "lumpedPointDisplacement"; });
}

void printLumpedPointMovement(const std::filesystem::path& caseDir, const char* tool) {
    namespace fs = std::filesystem;
    std::error_code ec;
    fs::path file = caseDir / "system" / "lumpedPointMovement";
    if (!fs::is_regular_file(file, ec) && caseDir.filename().string().rfind("processor", 0) == 0)
        file = caseDir.parent_path() / "system" / "lumpedPointMovement";
    if (!fs::is_regular_file(file, ec)) io::refuse(tool, "cannot find file \"" + file.string() + "\"");
    const io::Dictionary d = io::readDictionary(file.string());
    const io::Dictionary* comm = d.findDict("communication");
    if (comm == nullptr) io::refuse(tool, file.string() + ": no communication dictionary");
    std::string dir = comm->get<std::string>("commsDir");
    if (dir.find('$') != std::string::npos || dir.find('~') != std::string::npos ||
        dir.find("..") != std::string::npos || dir.find("//") != std::string::npos)
        io::refuse(tool, file.string() + ": commsDir " + dir + " (only a plain directory name is decoded)");
    while (dir.size() > 1 && dir.back() == '/') dir.pop_back();
    const bool slaveFirst = comm->getOrDefault<bool>("initByExternal", false);
    if (!parallel::master()) return;
    std::cout << "externalFileCoupler: initialize\n    directory: \"" << dir
              << "\"\n    slave-first: " << (slaveFirst ? "true" : "false") << "\n";
}

void pointPatchWrittenForms(io::FieldData& f, const std::string& cls, const PolyMesh& mesh,
                            const std::vector<std::string>& libNames, double t, const io::WriteOptions& wo,
                            const std::string& path, const char* kTool) {
    const int nc = f.nComponents;
    const char* lt = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
    static const std::set<std::string> constraint = {"empty",     "symmetryPlane",  "symmetry",
                                                     "wedge",     "cyclic",         "cyclicSlip",
                                                     "cyclicAMI", "cyclicACMI",     "nonuniformTransformCyclic",
                                                     "processor", "processorCyclic"};
    static const std::set<std::string> plain = {"zeroGradient", "empty", "symmetryPlane", "symmetry",
                                                "wedge",        "slip",  "cyclic",        "processor"};
    setFunction1Time(t);
    std::vector<double> internal = f.internalValues(static_cast<std::size_t>(mesh.nPoints()));
    bool internalChanged = false;
    bool lumpedOwnerWritten = false;  // lumpedPointMovement's owner patch
    for (std::size_t q = 0; q < f.patches.size(); ++q) {
        io::PatchFieldData& pd = f.patches[q];
        const Patch& mp = mesh.patches[q];
        const std::string where = path + ": patch " + mp.name;
        // The patch's points (first use over its faces).
        std::vector<label> pts;
        {
            std::set<label> seen;
            for (label fi = mp.start; fi < mp.start + mp.size; ++fi)
                for (label k = 0; k < mesh.faceSize(fi); ++k)
                    if (seen.insert(mesh.face(fi)[k]).second) pts.push_back(mesh.face(fi)[k]);
        }
        const label nP = mp.type == "empty" ? 0 : static_cast<label>(pts.size());
        const io::Entry* pte = pd.dict.findEntry("patchType", false, false);
        const bool samePatchType =
            pte && pte->isStream() && pte->stream().size() == 1 && pte->stream()[0].text == mp.type;
        io::Dictionary od;
        if (constraint.count(mp.type) && pd.type != mp.type && !samePatchType) {
            // pointPatchField::New: a constraint patch takes its own type.
            pd.type = mp.type;
            od.setText("type", mp.type);
        } else if (plain.count(pd.type) || pd.type == "fixedValue" || pd.type == "calculated") {
            od.setText("type", pd.type);
            if (pte) od.set("patchType", pte->stream());
            // (calculatedPointPatchField holds no values: type only.)
            if (pd.type == "fixedValue") {
                if (!pd.dict.findEntry("value", false, false))
                    io::refuse(kTool, where + ": point patch " + pd.type + " without a value");
                od.setText("value", dictFieldText(io::readPatchEntry(pd.dict, "value", nc, nP), nc, lt, wo));
            }
        } else {
            const LibraryPatchType how = libraryPatchType(cls, pd.type, libNames);
            if (how == LibraryPatchType::unknown)
                io::refuse(kTool, where + ": point patch type " + pd.type +
                                      " with controlDict libs whose patch field types are not known");
            if (how == LibraryPatchType::generic) {
                // genericPointPatchField: type first, the rest as read
                // (nonuniform lists written as Field entries).
                od.setText("type", pd.type);
                for (const io::Entry* e : pd.dict.entries()) {
                    if (e->keyword() == "type") continue;
                    if (e->isStream() && !e->stream().empty() && e->stream()[0].isWord("nonuniform")) {
                        const io::TokenList& tl = e->stream();
                        int enc = 0;
                        if (tl.size() > 1 && tl[1].isCompound()) enc = listComponents(tl[1]);
                        if (enc == 0) io::refuse(kTool, where + ": generic entry " + e->keyword());
                        od.setText(e->keyword(), dictFieldText(io::readPatchEntry(pd.dict, e->keyword(), enc, nP), enc,
                                                               enc == 1   ? "scalar"
                                                               : enc == 3 ? "vector"
                                                               : enc == 6 ? "symmTensor"
                                                                          : "tensor",
                                                               wo));
                    } else {
                        if (e->isDict())
                            od.set(e->keyword(), e->dict());
                        else if (!io::foundationDialect() && io::esiVersion() >= 2412)
                            od.set(e->keyword(), primitiveEntryText(e->stream(), wo));
                        else
                            od.set(e->keyword(), e->stream());
                    }
                }
            } else if (pd.type == "uniformFixedValue") {
                // Constructed from `value` if given, else evaluated (its points
                // of the internal field take f(t)); the mapping on the mesh
                // change evaluates again when uniformValue is constant.
                const std::vector<double> v = evaluateFunction1(pd.dict, "uniformValue", nc, kTool, where);
                std::vector<double> val;
                const bool hasValue = pd.dict.findEntry("value", false, false) != nullptr;
                if (hasValue) val = io::readPatchEntry(pd.dict, "value", nc, nP);
                const bool constant = isConstantFunction1(pd.dict, "uniformValue", nc, kTool);
                if (!hasValue || constant) {
                    val.clear();
                    for (label i = 0; i < nP; ++i) val.insert(val.end(), v.begin(), v.end());
                    for (label i = 0; i < nP; ++i)
                        for (int k = 0; k < nc; ++k)
                            internal[static_cast<std::size_t>(pts[static_cast<std::size_t>(i)]) * nc + k] = v[k];
                    if (nP > 0) internalChanged = true;
                }
                od.setText("type", pd.type);
                if (pte) od.set("patchType", pte->stream());
                od.setText("value", dictFieldText(val, nc, lt, wo));
                writeFunction1(pd.dict, "uniformValue", nc, od, kTool, where, &wo);
            } else if (pd.type == "lumpedPointDisplacement" && nc == 3) {
                if (!pd.dict.findEntry("value", false, false))
                    io::refuse(kTool, where + ": point patch " + pd.type + " without a value");
                io::PatchFieldData lp = pd;
                lp.dict.setText("value", dictFieldText(io::readPatchEntry(pd.dict, "value", nc, nP), nc, lt, wo));
                lumpedPointWrittenForm(lp, !lumpedOwnerWritten, where, wo, kTool);
                lumpedOwnerWritten = true;
                od = lp.dict;
            } else {
                io::refuse(kTool, where + ": point patch field type " + pd.type +
                                      " (a controlDict library defines it; its written form is not decoded)");
            }
        }
        pd.dict = std::move(od);
        pd.hasValue = pd.dict.findEntry("value", false, false) != nullptr;
        pd.value.clear();
        pd.valueInPlace = pd.hasValue;
        pd.typeInPlace = true;
    }
    if (internalChanged) {
        f.internal = std::move(internal);
        f.internalUniform = false;
    }
}

}  // namespace vela::utilities

namespace vela::utilities {

namespace {
using T9 = std::array<double, 9>;
// transform(tt, x) as OpenFOAM writes it (transform.H), op for op.
std::vector<double> transformed(const T9& t, const double* v, int nc) {
    auto a = [&](int i, int j) { return t[static_cast<std::size_t>(3 * i + j)]; };
    if (nc == 1) return {v[0]};
    if (nc == 3) {
        return {a(0, 0) * v[0] + a(0, 1) * v[1] + a(0, 2) * v[2], a(1, 0) * v[0] + a(1, 1) * v[1] + a(1, 2) * v[2],
                a(2, 0) * v[0] + a(2, 1) * v[1] + a(2, 2) * v[2]};
    }
    // Full tensor x (nc 9, row-major) or symmetric (nc 6: xx xy xz yy yz zz).
    auto x = [&](int i, int j) {
        if (nc == 9) return v[3 * i + j];
        static const int k[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
        return v[k[i][j]];
    };
    // Row i of (tt & x) dotted with row j of tt: ((tt_i0 x_0k + tt_i1 x_1k + tt_i2 x_2k) * tt_jk) summed over k.
    auto rr = [&](int i, int k) { return a(i, 0) * x(0, k) + a(i, 1) * x(1, k) + a(i, 2) * x(2, k); };
    auto c = [&](int i, int j) { return rr(i, 0) * a(j, 0) + rr(i, 1) * a(j, 1) + rr(i, 2) * a(j, 2); };
    if (nc == 9) return {c(0, 0), c(0, 1), c(0, 2), c(1, 0), c(1, 1), c(1, 2), c(2, 0), c(2, 1), c(2, 2)};
    return {c(0, 0), c(0, 1), c(0, 2), c(1, 1), c(1, 2), c(2, 2)};
}
// I - 2.0*sqr(n).
T9 mirrorTensor(const PPoint& n) {
    T9 t{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            t[static_cast<std::size_t>(3 * i + j)] = i == j ? 1.0 - 2.0 * (n[i] * n[j]) : -(2.0 * (n[i] * n[j]));
    return t;
}
// gAverage of the patch's face::unitNormal (primitivePatch faceNormals).
PPoint averageUnitNormal(const PolyMesh& mesh, const std::vector<PPoint>& pts, const Patch& mp) {
    PPoint s{0, 0, 0};
    for (label i = 0; i < mp.size; ++i) {
        const label f = mp.start + i;
        const std::vector<label> fv(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        const PPoint n = faceUnitNormal(fv, pts);
        for (int k = 0; k < 3; ++k) s[k] += n[k];
    }
    for (int k = 0; k < 3; ++k) s[k] /= static_cast<double>(mp.size);
    return s;
}
}  // namespace

bool transformConstraintValues(const std::string& t, int nc, const PolyMesh& mesh, const std::vector<PPoint>& pts,
                               const Patch& mp, const std::vector<double>& cells, std::vector<double>& out) {
    out.clear();
    const bool basic = t == "symmetry" || t == "slip";
    if (!basic && t != "symmetryPlane" && t != "wedge") return false;
    if (nc != 1 && nc != 3 && nc != 6 && nc != 9) return false;
    if (mp.size == 0) return true;
    T9 plane{}, wedgeT{};
    if (t == "symmetryPlane") plane = mirrorTensor(averageUnitNormal(mesh, pts, mp));
    if (t == "wedge") {
        const PPoint n = averageUnitNormal(mesh, pts, mp);
        Tensor faceT, cellT;
        fv::wedgeTransforms(Vec3{static_cast<scalar>(n[0]), static_cast<scalar>(n[1]), static_cast<scalar>(n[2])},
                            faceT, cellT);
        wedgeT = {faceT.xx, faceT.xy, faceT.xz, faceT.yx, faceT.yy, faceT.yz, faceT.zx, faceT.zy, faceT.zz};
    }
    for (label i = 0; i < mp.size; ++i) {
        const label f = mp.start + i;
        const double* iF = cells.data() + static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)]) * nc;
        if (t == "wedge") {
            const std::vector<double> r = transformed(wedgeT, iF, nc);
            out.insert(out.end(), r.begin(), r.end());
            continue;
        }
        T9 m = plane;
        if (basic) {
            // nf() = Sf/magSf, magSf = mag(Sf) + VSMALL.
            const std::vector<label> fv(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            PPoint centre, area;
            meshFaceCentreArea(fv, pts, centre, area);
            const double magSf = std::sqrt(area[0] * area[0] + area[1] * area[1] + area[2] * area[2]) + 1e-300;
            m = mirrorTensor(PPoint{area[0] / magSf, area[1] / magSf, area[2] / magSf});
        }
        const std::vector<double> r = transformed(m, iF, nc);
        for (int k = 0; k < nc; ++k) out.push_back((iF[k] + r[static_cast<std::size_t>(k)]) / 2.0);
    }
    return true;
}

}  // namespace vela::utilities

namespace vela::utilities {

bool cyclicPatchValues(const PolyMesh& mesh, const MeshGeometry& g, const std::vector<io::PatchInfo>& infos,
                       std::size_t q, int nc, const std::vector<double>& cells, std::vector<double>& out) {
    out.clear();
    const Patch& mp = mesh.patches[q];
    if (mp.type != "cyclic" || q >= infos.size()) return false;
    const io::Dictionary& d = infos[q].dict;
    const io::Entry* nb = d.findEntry("neighbourPatch", false, false);
    if (!nb || nb->stream().empty()) return false;
    const std::string nbName = nb->stream().front().toString();
    std::size_t r = mesh.patches.size();
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        if (mesh.patches[p].name == nbName) r = p;
    if (r == mesh.patches.size() || mesh.patches[r].size != mp.size) return false;
    const Patch& np = mesh.patches[r];
    if (const io::Entry* t = d.findEntry("transform", false, false))
        if (!t->stream().empty() && t->stream().front().toString() == "rotational") return false;
    auto nf = [&](label f) {
        const Vec3& a = g.faceAreas[static_cast<std::size_t>(f)];
        const double s[3] = {double(a.x), double(a.y), double(a.z)};
        const double m = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) + 1e-300;
        return std::array<double, 3>{s[0] / m, s[1] / m, s[2] / m};
    };
    // Only parallel cyclics (opposite face normals): no forwardT.
    for (label i = 0; i < mp.size; ++i) {
        const auto a = nf(mp.start + i), b = nf(np.start + i);
        const double sx = a[0] + b[0], sy = a[1] + b[1], sz = a[2] + b[2];
        if (sx * sx + sy * sy + sz * sz > 1e-12) return false;
    }
    // coupledFvPatch::delta = Cf - Cn; w = dni/(di + dni) with d = nf & delta.
    auto delta = [&](label f) {
        const Vec3& c = g.faceCentres[static_cast<std::size_t>(f)];
        const Vec3& cn = g.cellCentres[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
        const double dl[3] = {double(c.x) - double(cn.x), double(c.y) - double(cn.y), double(c.z) - double(cn.z)};
        const auto n = nf(f);
        return n[0] * dl[0] + n[1] * dl[1] + n[2] * dl[2];
    };
    for (label i = 0; i < mp.size; ++i) {
        const label f = mp.start + i, fn = np.start + i;
        const double di = delta(f), dni = delta(fn);
        const double w = dni / (di + dni);
        const double* iF = cells.data() + static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)]) * nc;
        const double* pnf = cells.data() + static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(fn)]) * nc;
        for (int k = 0; k < nc; ++k) out.push_back(w * iF[k] + (1.0 - w) * pnf[k]);
    }
    return true;
}

}  // namespace vela::utilities

namespace vela::utilities {

std::vector<double> fixedGradientValues(const PolyMesh& mesh, const MeshGeometry& g, const Patch& mp,
                                        const std::vector<double>& gradient, int nc, const std::vector<double>& cells) {
    std::vector<double> out;
    for (label i = 0; i < mp.size; ++i) {
        const label f = mp.start + i;
        const label c = mesh.owner[static_cast<std::size_t>(f)];
        const Vec3& s = g.faceAreas[static_cast<std::size_t>(f)];
        const double magSf = std::sqrt(s.x * s.x + s.y * s.y + s.z * s.z) + 1e-300;
        const double n[3] = {s.x / magSf, s.y / magSf, s.z / magSf};
        const Vec3& cf = g.faceCentres[static_cast<std::size_t>(f)];
        const Vec3& cn = g.cellCentres[static_cast<std::size_t>(c)];
        const double d[3] = {cf.x - cn.x, cf.y - cn.y, cf.z - cn.z};
        // fvPatch::delta = nf*(nf & (Cf - Cn)); deltaCoeffs = 1/mag(delta).
        const double nd = n[0] * d[0] + n[1] * d[1] + n[2] * d[2];
        const double dv[3] = {n[0] * nd, n[1] * nd, n[2] * nd};
        const double dc = 1.0 / std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
        for (int k = 0; k < nc; ++k)
            out.push_back(cells[static_cast<std::size_t>(c) * nc + k] +
                          gradient[static_cast<std::size_t>(i) * nc + k] / dc);
    }
    return out;
}

std::map<std::string, std::pair<std::string, std::string>> foundationFields(const fs::path& dir) {
    std::map<std::string, std::pair<std::string, std::string>> out;
    std::error_code ec;
    if (!fs::is_directory(dir, ec)) return out;
    const auto files = fieldsIn(dir, true);
    for (const auto& [file, cls] : files) {
        std::string name = file;
        if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) {
            name.resize(name.size() - 5);
            if (files.count(name)) continue;
        }
        out[name] = {file, cls};
    }
    return out;
}

void printFoundationFieldReads(const fs::path& dir, const std::vector<io::PatchInfo>& patches) {
    const auto fields = foundationFields(dir);
    if (fields.empty()) return;
    const std::vector<std::string> objects = foamHeadedFiles(dir);
    std::map<std::string, std::string> classes;
    for (const auto& [name, fc] : fields) classes[name] = fc.second;
    bool first = true;
    for (const char* g : {"vol", "surface", "point"})
        for (const char* t : {"Scalar", "Vector", "SphericalTensor", "SymmTensor", "Tensor"}) {
            const std::string cls = std::string(g) + t + "Field";
            for (const std::string& n : foamClassFieldOrder(objects, classes, cls)) {
                std::cout << "Reading " << cls << " " << n << "\n";
                if (first) patchGroupWarnings(patches);
                first = false;
            }
        }
}

void patchGroupWarnings(const std::vector<io::PatchInfo>& patches) {
    std::set<std::string> groups;
    for (const io::PatchInfo& pi : patches) groups.insert(pi.groups.begin(), pi.groups.end());
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (groups.count(patches[i].name))
            std::cout << (io::foundationVersion() >= 14 ? "--> FOAM Warning: \n" : "--> FOAM Warning : \n")
                      << "    From function const Foam::HashTable<Foam::List<int>, Foam::word>& "
                         "Foam::polyBoundaryMesh::groupPatchIndices() const\n"
                         "    in file meshes/polyMesh/polyBoundaryMesh/polyBoundaryMesh.C at line 506\n"
                         "    Removing patchGroup '"
                      << patches[i].name << "' which clashes with patch " << i << " of the same name.\n";
}

std::string pointBoundaryPatchEntries(const PolyMesh& out, const io::MeshExtras& extras,
                                      const std::vector<std::string>& libs, const char* tool) {
    static const std::set<std::string> same = {"patch",
                                               "wall",
                                               "empty",
                                               "symmetryPlane",
                                               "symmetry",
                                               "wedge",
                                               "cyclic",
                                               "cyclicSlip",
                                               "nonuniformTransformCyclic",
                                               "processor",
                                               "processorCyclic",
                                               "cyclicAMI",
                                               "cyclicACMI",
                                               "mapped",
                                               "mappedWall"};
    bool overset = false;
    for (std::string l : libs) {
        if (l.rfind("lib", 0) == 0) l.erase(0, 3);
        if (l.size() > 3 && l.compare(l.size() - 3, 3, ".so") == 0) l.resize(l.size() - 3);
        overset = overset || l == "overset";
    }
    std::string text;
    for (std::size_t p = 0; p < out.patches.size(); ++p) {
        const Patch& pp = out.patches[p];
        std::string type = pp.type;
        if (type == "overset")
            // (The overset library registers it as a facePointPatch; without
            // it the patch is read as a genericPatch.)
            type = overset ? "patch" : "genericPatch";
        else if (!same.count(type))
            io::refuse(tool, "patch " + pp.name + " of type " + pp.type +
                                 ": its point patch in OpenFOAM v2412's pointMesh/boundary is not known");
        text += "    " + pp.name + "\n    {\n        type            " + type + ";\n";
        const io::PatchInfo& info = extras.patches[p];
        if (const io::Entry* e = info.dict.findEntry("physicalType", false, false))
            if (e->isStream() && !e->stream().empty()) text += "        physicalType    " + e->stream()[0].text + ";\n";
        // (A genericPatch holds the groups its entry gives, without the
        // constraint type.)
        std::vector<std::string> groups = info.groups;
        if (type == "genericPatch") {
            groups.clear();
            if (const io::Entry* e = info.dict.findEntry("inGroups", false, false))
                if (e->isStream())
                    for (const io::Token& t : e->stream())
                        if (t.isStringOrWord()) groups.push_back(t.text);
        }
        if (!groups.empty()) {
            text += "        inGroups        " + std::to_string(groups.size()) + "(";
            for (std::size_t g = 0; g < groups.size(); ++g) text += (g ? " " : "") + groups[g];
            text += ");\n";
        }
        text += "    }\n";
    }
    return text;
}

}  // namespace vela::utilities

namespace vela::utilities {

bool readVolFieldValues(const std::string& path, const PolyMesh& mesh, const std::vector<io::PatchInfo>& infos,
                        const std::vector<std::array<double, 3>>& pts, bool libs, const io::WriteOptions& wo,
                        const io::ParseOptions& po, const char* tool, VolFieldValues& out) {
    const std::string cls = fieldClass(path);
    if (cls != "volScalarField" && cls != "volVectorField") {
        if (cls.rfind("vol", 0) == 0 || cls.rfind("surface", 0) == 0)
            io::refuse(tool, path + ": readFields of a " + cls);
        return false;
    }
    std::vector<label> sizes;
    for (const Patch& p : mesh.patches) sizes.push_back(p.size);
    const io::FieldData f = io::readField(path, &infos, &sizes, -1, po);
    out.cls = cls;
    out.nc = f.nComponents;
    out.dims = f.dimensions.exponents;
    out.cells = f.internalValues(static_cast<std::size_t>(mesh.nCells));
    out.patches.clear();
    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
        const Patch& mp = mesh.patches[q];
        const io::PatchFieldData& pd = f.patches[q];
        const std::string& t = pd.type;
        const std::string where = path + ": patch " + mp.name;
        std::vector<double> v;
        if (mp.type == "empty") {
            if (t != "empty") io::refuse(tool, where + ": patch field type " + t + " on an empty patch");
        } else if (t == "symmetryPlane" || t == "symmetry" || t == "wedge" || t == "slip") {
            if (!transformConstraintValues(t, out.nc, mesh, pts, mp, out.cells, v)) {
                if (out.nc != 1) io::refuse(tool, where + ": " + t + " on a non-scalar field (transformed value)");
                for (label i = 0; i < mp.size; ++i)
                    v.push_back(
                        out.cells[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(mp.start + i)])]);
            }
        } else if (libs && t.rfind("atmBoundaryLayerInlet", 0) == 0) {
            // (initABL false: the value as read; true: the profile)
            if (pd.dict.getOrDefault<bool>("initABL", true) || !pd.hasValue)
                io::refuse(tool, where + ": " + t + " with initABL true");
            v = f.patchValues(q, static_cast<std::size_t>(mp.size));
        } else {
            // (setExprFields and setExprBoundaryFields link genericPatchFields)
            v = patchValueOnRead(f, q, mp, mesh.owner, out.cells, libs, wo, where, tool, true);
        }
        out.patches.push_back(std::move(v));
    }
    return true;
}

}  // namespace vela::utilities
