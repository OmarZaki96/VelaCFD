// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/values.hpp"

#include <cmath>
#include <cstdlib>
#include <map>
#include <sstream>

#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"

namespace vela::io {

// ---- TokenStream ---------------------------------------------------------------

const Token& TokenStream::peek() const {
    if (eof()) error("unexpected end of entry");
    return (*toks_)[pos_];
}

const Token& TokenStream::next() {
    if (eof()) error("unexpected end of entry");
    return (*toks_)[pos_++];
}

void TokenStream::expectPunct(char c) {
    const Token& t = next();
    if (!t.isPunct(c)) error(std::string("expected '") + c + "', found '" + t.toString() + "'");
}

void TokenStream::expectEnd() const {
    if (!eof()) error("unexpected trailing tokens: '" + (*toks_)[pos_].toString() + "'");
}

void TokenStream::error(const std::string& msg) const {
    std::ostringstream os;
    os << context_;
    if (!toks_->empty()) {
        const std::size_t i = pos_ < toks_->size() ? pos_ : toks_->size() - 1;
        if ((*toks_)[i].line > 0) os << " (line " << (*toks_)[i].line << ")";
    }
    os << ": " << msg;
    throw ParseError(os.str());
}

// ---- scalar/label/bool/string ---------------------------------------------------

void readValue(TokenStream& ts, double& v) {
    const Token& t = ts.next();
    if (t.isNumber()) {
        v = t.number();
        return;
    }
    if (t.isWord()) {
        // OpenFOAM accepts these spellings for special values.
        if (t.text == "GREAT" || t.text == "great") {
            v = 1e15;
            return;
        }
        if (t.text == "VGREAT" || t.text == "vGreat") {
            v = 1e300;
            return;
        }
        if (t.text == "SMALL" || t.text == "small") {
            v = 1e-15;
            return;
        }
        if (t.text == "VSMALL" || t.text == "vSmall") {
            v = 1e-300;
            return;
        }
        if (t.text == "inf" || t.text == "Inf") {
            v = HUGE_VAL;
            return;
        }
        if (t.text == "-inf" || t.text == "-Inf") {
            v = -HUGE_VAL;
            return;
        }
        if (t.text == "nan" || t.text == "NaN") {
            v = std::nan("");
            return;
        }
    }
    ts.error("expected a number, found '" + t.toString() + "'");
}

void readValue(TokenStream& ts, float& v) {
    double d = 0;
    readValue(ts, d);
    v = static_cast<float>(d);
}

void readValue(TokenStream& ts, std::int64_t& v) {
    const Token& t = ts.next();
    if (t.isLabel()) {
        v = t.labelValue;
        return;
    }
    if (t.isScalar() && std::floor(t.scalarValue) == t.scalarValue) {
        v = static_cast<std::int64_t>(t.scalarValue);
        return;
    }
    // ESI since v2006 also accepts values within 1e-4 of an integer (rounded).
    if (t.isScalar() && esiSince(2006) && std::abs(t.scalarValue - std::round(t.scalarValue)) <= 1e-4) {
        v = static_cast<std::int64_t>(std::round(t.scalarValue));
        return;
    }
    ts.error("expected an integer, found '" + t.toString() + "'");
}

void readValue(TokenStream& ts, std::int32_t& v) {
    std::int64_t w = 0;
    readValue(ts, w);
    if (w > INT32_MAX || w < INT32_MIN) ts.error("integer out of 32-bit range");
    v = static_cast<std::int32_t>(w);
}

bool parseSwitch(const std::string& w, bool& out) {
    if (w == "on" || w == "yes" || w == "true" || w == "y" || w == "t" || w == "any") {
        out = true;
        return true;
    }
    if (w == "off" || w == "no" || w == "false" || w == "n" || w == "f" || w == "none") {
        out = false;
        return true;
    }
    return false;
}

void readValue(TokenStream& ts, bool& v) {
    const Token& t = ts.next();
    if (t.isLabel()) {
        v = t.labelValue != 0;
        return;
    }
    if (t.isStringOrWord() && parseSwitch(t.text, v)) return;
    ts.error("expected a switch (on/off, yes/no, true/false), found '" + t.toString() + "'");
}

void readValue(TokenStream& ts, std::string& v) {
    const Token& t = ts.next();
    if (t.isStringOrWord()) {
        v = t.text;
        return;
    }
    if (t.isNumber()) {  // e.g. a time name used as a word
        v = t.toString();
        return;
    }
    ts.error("expected a word, found '" + t.toString() + "'");
}

void readValue(TokenStream& ts, Vec3& v) {
    ts.expectPunct('(');
    double x = 0, y = 0, z = 0;
    readValue(ts, x);
    readValue(ts, y);
    readValue(ts, z);
    ts.expectPunct(')');
    v = Vec3(static_cast<scalar>(x), static_cast<scalar>(y), static_cast<scalar>(z));
}

void readValue(TokenStream& ts, SymmTensor& v) {
    ts.expectPunct('(');
    double c[6] = {0, 0, 0, 0, 0, 0};
    for (double& x : c) readValue(ts, x);
    ts.expectPunct(')');
    v = SymmTensor(static_cast<scalar>(c[0]), static_cast<scalar>(c[1]), static_cast<scalar>(c[2]),
                   static_cast<scalar>(c[3]), static_cast<scalar>(c[4]), static_cast<scalar>(c[5]));
}

// ---- dimensions -------------------------------------------------------------------

bool DimensionSet::dimensionless() const {
    for (double e : exponents)
        if (e != 0.0) return false;
    return true;
}

std::string DimensionSet::toString() const {
    // OpenFOAM 13 writes a dimensionless set as "[]".
    if (foundationDialect() && dimensionless()) return "[]";
    std::ostringstream os;
    os << '[';
    for (std::size_t i = 0; i < exponents.size(); ++i) {
        if (i) os << ' ';
        os << exponents[i];
    }
    os << ']';
    return os.str();
}

namespace {

// Base-unit exponents of the derived and scaled units that OpenFOAM 14's
// etc/configDict defines (mm, bar, rpm, kcal, ...), with an SI prefix on a
// base or derived unit ("km", "MPa", "um"). The scale does not matter here:
// a dimension set only records the exponents.
bool scaledUnitExponents(const std::string& u, std::array<double, 7>& e) {
    static const std::map<std::string, std::array<double, 7>> units = {
        {"m", {0, 1, 0, 0, 0, 0, 0}},
        {"s", {0, 0, 1, 0, 0, 0, 0}},
        {"g", {1, 0, 0, 0, 0, 0, 0}},
        {"K", {0, 0, 0, 1, 0, 0, 0}},
        {"mol", {0, 0, 0, 0, 1, 0, 0}},
        {"A", {0, 0, 0, 0, 0, 1, 0}},
        {"Cd", {0, 0, 0, 0, 0, 0, 1}},
        {"Hz", {0, 0, -1, 0, 0, 0, 0}},
        {"N", {1, 1, -2, 0, 0, 0, 0}},
        {"Pa", {1, -1, -2, 0, 0, 0, 0}},
        {"J", {1, 2, -2, 0, 0, 0, 0}},
        {"W", {1, 2, -3, 0, 0, 0, 0}},
        {"V", {1, 2, -3, 0, 0, -1, 0}},
        {"C", {0, 0, 1, 0, 0, 1, 0}},
        {"l", {0, 3, 0, 0, 0, 0, 0}},
        {"L", {0, 3, 0, 0, 0, 0, 0}},
        {"bar", {1, -1, -2, 0, 0, 0, 0}},
        {"atm", {1, -1, -2, 0, 0, 0, 0}},
        {"psi", {1, -1, -2, 0, 0, 0, 0}},
        {"cal", {1, 2, -2, 0, 0, 0, 0}},
        {"min", {0, 0, 1, 0, 0, 0, 0}},
        {"hr", {0, 0, 1, 0, 0, 0, 0}},
        {"h", {0, 0, 1, 0, 0, 0, 0}},
        {"day", {0, 0, 1, 0, 0, 0, 0}},
        {"rpm", {0, 0, -1, 0, 0, 0, 0}},
        {"rps", {0, 0, -1, 0, 0, 0, 0}},
        {"cSt", {0, 2, -1, 0, 0, 0, 0}},
        {"cP", {1, -1, -1, 0, 0, 0, 0}},
        {"in", {0, 1, 0, 0, 0, 0, 0}},
        {"ft", {0, 1, 0, 0, 0, 0, 0}},
        {"yd", {0, 1, 0, 0, 0, 0, 0}},
        {"mi", {0, 1, 0, 0, 0, 0, 0}},
        {"lb", {1, 0, 0, 0, 0, 0, 0}},
        {"lbf", {1, 1, -2, 0, 0, 0, 0}},
        {"lbmol", {0, 0, 0, 0, 1, 0, 0}},
        {"R", {0, 0, 0, 1, 0, 0, 0}},
        // OpenFOAM's engine user time (a crank angle degree, in seconds).
        {"CAD", {0, 0, 1, 0, 0, 0, 0}},
    };
    if (const auto it = units.find(u); it != units.end()) {
        e = it->second;
        return true;
    }
    static const std::string prefixes = "kMGcmun";
    if (u.size() > 1 && prefixes.find(u[0]) != std::string::npos) {
        const std::string rest = u.substr(1);
        static const char* prefixable[] = {"m", "s", "g", "mol", "A", "N",  "Pa", "J",
                                           "W", "V", "C", "l",   "L", "Hz", "cal"};
        for (const char* p : prefixable)
            if (rest == p) {
                e = units.at(rest);
                return true;
            }
    }
    return false;
}

// Base-unit exponents [kg m s K mol A cd] of a named unit; false if unknown.
bool unitExponents(const std::string& u, std::array<double, 7>& e) {
    e = {};
    if (u == "kg")
        e[0] = 1;
    else if (u == "m")
        e[1] = 1;
    else if (u == "s")
        e[2] = 1;
    else if (u == "K")
        e[3] = 1;
    else if (u == "mol" || u == "kmol")
        e[4] = 1;
    else if (u == "A")
        e[5] = 1;
    else if (u == "cd")
        e[6] = 1;
    else if (u == "N")
        e = {1, 1, -2, 0, 0, 0, 0};
    else if (u == "Pa")
        e = {1, -1, -2, 0, 0, 0, 0};
    else if (u == "J")
        e = {1, 2, -2, 0, 0, 0, 0};
    else if (u == "W")
        e = {1, 2, -3, 0, 0, 0, 0};
    else if (u == "rad" || u == "sr" || u == "%" || u == "-" || u == "1" || u == "deg" || u == "rot") {
    } else if (scaledUnitExponents(u, e)) {
    } else {
        // OpenFOAM 13's and 14's named dimension sets (OpenFOAM 14:
        // dimensionSet/dimensions.C).
        static const std::map<std::string, std::array<double, 7>> named = {
            {"dimless", {0, 0, 0, 0, 0, 0, 0}},
            {"mass", {1, 0, 0, 0, 0, 0, 0}},
            {"length", {0, 1, 0, 0, 0, 0, 0}},
            {"time", {0, 0, 1, 0, 0, 0, 0}},
            {"temperature", {0, 0, 0, 1, 0, 0, 0}},
            {"moles", {0, 0, 0, 0, 1, 0, 0}},
            {"current", {0, 0, 0, 0, 0, 1, 0}},
            {"luminousIntensity", {0, 0, 0, 0, 0, 0, 1}},
            {"area", {0, 2, 0, 0, 0, 0, 0}},
            {"volume", {0, 3, 0, 0, 0, 0, 0}},
            {"rate", {0, 0, -1, 0, 0, 0, 0}},
            {"velocity", {0, 1, -1, 0, 0, 0, 0}},
            {"momentum", {1, 1, -1, 0, 0, 0, 0}},
            {"acceleration", {0, 1, -2, 0, 0, 0, 0}},
            {"density", {1, -3, 0, 0, 0, 0, 0}},
            {"force", {1, 1, -2, 0, 0, 0, 0}},
            {"energy", {1, 2, -2, 0, 0, 0, 0}},
            {"power", {1, 2, -3, 0, 0, 0, 0}},
            {"pressure", {1, -1, -2, 0, 0, 0, 0}},
            {"kinematicPressure", {0, 2, -2, 0, 0, 0, 0}},
            {"compressibility", {0, -2, 2, 0, 0, 0, 0}},
            {"gasConstant", {0, 2, -2, -1, 0, 0, 0}},
            {"specificHeatCapacity", {0, 2, -2, -1, 0, 0, 0}},
            {"kinematicViscosity", {0, 2, -1, 0, 0, 0, 0}},
            {"dynamicViscosity", {1, -1, -1, 0, 0, 0, 0}},
            {"thermalConductivity", {1, 1, -3, -1, 0, 0, 0}},
            {"volumetricFlux", {0, 3, -1, 0, 0, 0, 0}},
            {"massFlux", {1, 0, -1, 0, 0, 0, 0}},
            // OpenFOAM 14
            {"momentumDensity", {1, -2, -1, 0, 0, 0, 0}},
            {"energyDensity", {1, -1, -2, 0, 0, 0, 0}},
            {"specificEnergy", {0, 2, -2, 0, 0, 0, 0}},
            {"kineticEnergy", {1, 2, -2, 0, 0, 0, 0}},
            {"kineticEnergyDensity", {1, -1, -2, 0, 0, 0, 0}},
            {"powerDensity", {1, -1, -3, 0, 0, 0, 0}},
            {"specificPower", {0, 2, -3, 0, 0, 0, 0}},
            {"entropy", {1, 2, -2, -1, 0, 0, 0}},
            {"specificEntropy", {0, 2, -2, -1, 0, 0, 0}},
            {"heatCapacity", {1, 2, -2, -1, 0, 0, 0}},
            {"kinematicDiffusivity", {0, 2, -1, 0, 0, 0, 0}},
            {"dynamicDiffusivity", {1, -1, -1, 0, 0, 0, 0}},
            {"turbulentKineticEnergy", {0, 2, -2, 0, 0, 0, 0}},
            {"kinematicStress", {0, 2, -2, 0, 0, 0, 0}},
            {"ReynoldsStress", {0, 2, -2, 0, 0, 0, 0}},
            {"turbulentEpsilon", {0, 2, -3, 0, 0, 0, 0}},
            {"turbulentOmega", {0, 0, -1, 0, 0, 0, 0}},
            {"turbulentViscosity", {0, 2, -1, 0, 0, 0, 0}},
            {"volumetricFluxDensity", {0, 1, -1, 0, 0, 0, 0}},
            {"massFluxDensity", {1, -2, -1, 0, 0, 0, 0}},
            {"heatFlux", {1, 2, -3, 0, 0, 0, 0}},
            {"heatFluxDensity", {1, 0, -3, 0, 0, 0, 0}},
            {"charge", {0, 0, 1, 0, 0, 1, 0}},
            {"chargeDensity", {0, -3, 1, 0, 0, 1, 0}},
            {"electricPotential", {1, 2, -3, 0, 0, -1, 0}},
            {"magneticFluxDensity", {1, 0, -2, 0, 0, -1, 0}},
            {"magneticFluxPressure", {1, -1, -2, 0, 0, 0, 0}},
        };
        const auto it = named.find(u);
        if (it == named.end()) return false;
        e = it->second;
    }
    return true;
}

// Parse a unit expression such as "m^2/s", "kg/m^3", "kg m^-1 s^-2".
void parseUnitExpr(const std::string& expr, std::array<double, 7>& total, TokenStream& ts) {
    double sign = 1.0;
    std::size_t i = 0;
    const std::size_t n = expr.size();
    while (i < n) {
        const char c = expr[i];
        if (c == ' ' || c == '*') {
            ++i;
            continue;
        }
        if (c == '/') {
            sign = -1.0;
            ++i;
            continue;
        }
        std::size_t j = i;
        while (j < n && expr[j] != ' ' && expr[j] != '*' && expr[j] != '/' && expr[j] != '^') ++j;
        const std::string unit = expr.substr(i, j - i);
        double power = 1.0;
        if (j < n && expr[j] == '^') {
            std::size_t k = j + 1;
            while (k < n && expr[k] != ' ' && expr[k] != '*' && expr[k] != '/') ++k;
            power = std::strtod(expr.substr(j + 1, k - j - 1).c_str(), nullptr);
            j = k;
        }
        std::array<double, 7> e{};
        if (!unitExponents(unit, e)) ts.error("unknown unit '" + unit + "' in dimensions");
        for (std::size_t d = 0; d < 7; ++d) total[d] += sign * power * e[d];
        sign = 1.0;
        i = j;
    }
}

}  // namespace

DimensionSet readDimensions(TokenStream& ts) {
    ts.expectPunct('[');
    std::vector<double> numbers;
    std::string unitText;
    bool allNumbers = true;
    while (!ts.peek().isPunct(']')) {
        const Token& t = ts.next();
        if (t.isNumber()) {
            numbers.push_back(t.number());
            unitText += t.toString();
            unitText += ' ';
        } else if (t.isWord() || t.isPunct('/') || t.isPunct('*') || t.isPunct('-')) {
            allNumbers = false;
            unitText += t.toString();
            if (!t.isPunct()) unitText += ' ';
        } else {
            ts.error("unexpected '" + t.toString() + "' in dimensions");
        }
    }
    ts.next();  // ']'
    DimensionSet d;
    if (allNumbers) {
        if (numbers.size() != 7 && numbers.size() != 5 && !numbers.empty())
            ts.error("dimensions need 5 or 7 exponents");
        for (std::size_t i = 0; i < numbers.size(); ++i) d.exponents[i] = numbers[i];
    } else {
        parseUnitExpr(unitText, d.exponents, ts);
    }
    return d;
}

void readValue(TokenStream& ts, DimensionSet& v) { v = readDimensions(ts); }

// ---- field values -------------------------------------------------------------------

namespace {

void readTuple(TokenStream& ts, int nComp, std::vector<double>& out) {
    if (nComp == 1) {
        double v = 0;
        readValue(ts, v);
        out.push_back(v);
        return;
    }
    ts.expectPunct('(');
    for (int k = 0; k < nComp; ++k) {
        double v = 0;
        readValue(ts, v);
        out.push_back(v);
    }
    ts.expectPunct(')');
}

}  // namespace

void readValueTuple(TokenStream& ts, int nComp, std::vector<double>& out) { readTuple(ts, nComp, out); }

void readFieldValue(TokenStream& ts, int nComp, bool& uniform, std::vector<double>& values) {
    values.clear();
    const Token& first = ts.peek();
    if (first.isWord("uniform")) {
        ts.next();
        uniform = true;
        readTuple(ts, nComp, values);
        return;
    }
    if (first.isWord("nonuniform")) {
        ts.next();
        uniform = false;
        const Token& t = ts.peek();
        if (t.isCompound()) {
            const CompoundList& c = *ts.next().compound;
            if (c.nComponents != nComp)
                ts.error("field has " + c.typeName + " but " + std::to_string(nComp) + " components were expected");
            if (c.isLabel) {
                values.assign(c.labels.begin(), c.labels.end());
            } else {
                values = c.data;
            }
            return;
        }
        if (t.isWord() && t.text.compare(0, 5, "List<") == 0) ts.next();
        // Generic list: "N(...)", "(...)" or "N{v}"
        long long count = -1;
        if (ts.peek().isLabel()) count = static_cast<long long>(ts.next().labelValue);
        // Binary files write an empty list as the bare size: "nonuniform 0;"
        // (a patch with no faces on this processor after decomposePar).
        if (count == 0 && (ts.eof() || (!ts.peek().isPunct('(') && !ts.peek().isPunct('{')))) return;
        const Token& open = ts.next();
        if (open.isPunct('{') && count >= 0) {
            std::vector<double> one;
            readTuple(ts, nComp, one);
            ts.expectPunct('}');
            for (long long i = 0; i < count; ++i) values.insert(values.end(), one.begin(), one.end());
            return;
        }
        if (!open.isPunct('(')) ts.error("expected a list after 'nonuniform'");
        while (!ts.peek().isPunct(')')) readTuple(ts, nComp, values);
        ts.next();
        if (count >= 0 && static_cast<long long>(values.size()) != count * nComp)
            ts.error("nonuniform list size mismatch");
        return;
    }
    // Bare value, as accepted by some boundary conditions.
    uniform = true;
    readTuple(ts, nComp, values);
}

}  // namespace vela::io
