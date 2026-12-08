// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "field_files.hpp"

#include <algorithm>
#include <regex>
#include <set>

#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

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
        if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
        if (!withOrig && name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) continue;
        const std::string cls = fieldClass((dir / name).string());
        if (kindOf(cls) != FieldKind::other) out[name] = cls;
    }
    return out;
}

int listComponents(const io::Token& t) {
    if (t.isCompound()) return t.compound->nComponents;
    if (!t.isWord()) return 0;
    static const std::map<std::string, int> n = {{"List<scalar>", 1},
                                                 {"List<vector>", 3},
                                                 {"List<symmTensor>", 6},
                                                 {"List<tensor>", 9},
                                                 {"List<sphericalTensor>", 1}};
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

std::string listText(const std::vector<double>& v, int nc, const char* type, const io::WriteOptions& opts) {
    if (v.empty()) return "nonuniform List<" + std::string(type) + "> 0()";
    std::string s = "nonuniform List<" + std::string(type) + "> ";
    std::string list;
    io::appendScalarList(list, v.data(), v.size() / nc, nc, opts);
    if (!list.empty() && list.back() == '\n') list.pop_back();
    return s + list;
}

std::vector<ListEntry> listEntries(const io::Dictionary& d, const char* tool) {
    std::vector<ListEntry> out;
    for (const io::Entry* e : d.entries()) {
        if (e->isDict() || e->keyword() == "value") continue;
        const io::TokenList& t = e->stream();
        if (t.size() < 2 || !t[0].isWord("nonuniform")) continue;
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
    // Default (as decomposePar): the controlDict start time, if it exists.
    for (const auto& t : times)
        if (std::abs(t.value - control.startTime) <= 1e-12 * std::max(1.0, std::abs(control.startTime)))
            out.push_back(t.name);
    return out;
}

}  // namespace vela::utilities
