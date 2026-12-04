// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Function objects named on the command line (-postProcess -func / -funcs),
// as OpenFOAM's "name(arguments)" calls: positional arguments are fields,
// key=value arguments are entries of the function object's dictionary. The
// built-in configurations below were written from OpenFOAM v1912's
// observable behaviour (its output files and fields), not from its
// configuration files.

#include <cctype>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/functionObjects/function_object.hpp"

namespace vela::functionObjects {

namespace {

struct Call {
    std::string name;
    std::vector<std::string> positional;
    std::vector<std::pair<std::string, std::string>> keyed;
};

std::string trim(const std::string& s) {
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

Call parseCall(const std::string& spec) {
    Call c;
    const std::size_t open = spec.find('(');
    c.name = trim(spec.substr(0, open));
    if (c.name.empty()) throw std::runtime_error("-func: no function name in '" + spec + "'");
    if (open == std::string::npos) return c;
    const std::size_t close = spec.rfind(')');
    if (close == std::string::npos || close < open || !trim(spec.substr(close + 1)).empty()) {
        throw std::runtime_error("-func: unbalanced parentheses in '" + spec + "'");
    }
    const std::string body = spec.substr(open + 1, close - open - 1);
    int depth = 0;
    std::string item;
    auto flush = [&]() {
        const std::string t = trim(item);
        item.clear();
        if (t.empty()) return;
        const std::size_t eq = t.find('=');
        if (eq != std::string::npos && t.find('(') > eq) {
            c.keyed.emplace_back(trim(t.substr(0, eq)), trim(t.substr(eq + 1)));
        } else {
            c.positional.push_back(t);
        }
    };
    for (char ch : body) {
        if (ch == '(') ++depth;
        if (ch == ')') --depth;
        if (depth < 0) throw std::runtime_error("-func: unbalanced parentheses in '" + spec + "'");
        if (ch == ',' && depth == 0) {
            flush();
        } else {
            item += ch;
        }
    }
    if (depth != 0) throw std::runtime_error("-func: unbalanced parentheses in '" + spec + "'");
    flush();
    return c;
}

std::string list(const std::vector<std::string>& v) {
    std::string s = "(";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + v[i];
    return s + ")";
}

}  // namespace

std::string funcSpecDictionary(const std::string& spec) {
    const Call c = parseCall(spec);
    std::string entryName;
    for (char ch : spec)
        if (!std::isspace(static_cast<unsigned char>(ch))) entryName += ch;
    const std::vector<std::string>& pos = c.positional;
    auto fieldsOr = [&](const std::vector<std::string>& deflt) { return list(pos.empty() ? deflt : pos); };
    std::string body;
    const std::string& n = c.name;
    static const std::map<std::string, std::string> surfaceOps = {{"patchAverage", "areaAverage"},
                                                                  {"patchIntegrate", "areaIntegrate"}};
    if (n == "mag" || n == "magSqr" || n == "components" || n == "grad" || n == "div" || n == "ddt") {
        if (pos.size() > 1) throw std::runtime_error("-func " + spec + ": " + n + " takes one field");
        body = "type " + n + ";" + (pos.empty() ? "" : " field " + pos[0] + ";");
    } else if (n == "add" || n == "subtract") {
        body = "type " + n + "; fields " + list(pos) + ";";
    } else if (n == "R") {
        body = "type turbulenceFields; fields (R);";
    } else if (n == "staticPressure" || n == "totalPressureIncompressible") {
        const bool total = n != "staticPressure";
        body = std::string("type pressure; mode ") + (total ? "total" : "static") + "; result " +
               (total ? "total(p)" : "static(p)") + "; rho rhoInf; rhoInf 1.2;";
    } else if (n == "totalPressureCompressible") {
        body = "type pressure; mode total; result total(p); rho rho;";
    } else if (n == "flowRatePatch" || n == "flowRateFaceZone") {
        body = std::string("type surfaceFieldValue; regionType ") + (n == "flowRatePatch" ? "patch" : "faceZone") +
               "; operation sum; fields (phi); writeFields false;";
    } else if (surfaceOps.count(n)) {
        body = "type surfaceFieldValue; regionType patch; operation " + surfaceOps.at(n) + "; fields " + list(pos) +
               "; writeFields false;";
    } else if (n == "cellMin" || n == "cellMax") {
        body = std::string("type volFieldValue; regionType all; operation ") + (n == "cellMin" ? "min" : "max") +
               "; fields " + fieldsOr({"U", "p"}) + "; writeFields false;";
    } else if (n == "minMaxMagnitude" || n == "minMaxComponents") {
        body = std::string("type fieldMinMax; mode ") + (n == "minMaxMagnitude" ? "magnitude" : "component") +
               "; fields " + fieldsOr({"U", "p"}) + ";";
    } else {
        // A function object type by name (vorticity, Q, Lambda2, CourantNo,
        // yPlus, ...); a positional argument is its field.
        if (pos.size() > 1) throw std::runtime_error("-func " + spec + ": " + n + " takes at most one field");
        body = "type " + n + ";" + (pos.empty() ? "" : " field " + pos[0] + ";");
    }
    for (const auto& [k, v] : c.keyed) body += " " + k + " " + v + ";";
    return "\"" + entryName + "\" { " + body + " }";
}

}  // namespace vela::functionObjects
