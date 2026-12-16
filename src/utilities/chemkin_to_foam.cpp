// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela chemkinToFoam`: OpenFOAM v1912's chemkinToFoam. Converts CHEMKIN III
// mechanism, thermodynamics and (OpenFOAM-format) transport files into the
// foamChemistryReader `reactions` and `thermo` files:
//  - the CHEMKIN files are tokenised as OpenFOAM's flex scanner does: in each
//    start state the longest match of the state's rules wins, ties going to
//    the earlier rule; the thermo file is scanned first (its start state
//    carries over to the mechanism file, the line count does not);
//  - A is converted from mol/cm^3 to kmol/m^3 (x 0.001^(sum of forward
//    exponents - 1), third-body and low-pressure rates once more), Ta = E/R
//    in the reaction's units (cal/mole by default);
//  - JANAF coefficients go through OpenFOAM's x R / R round trip, species
//    are listed in OpenFOAM's hash-table order, and the thermo file is the
//    written-and-reread dictionary OpenFOAM produces.
#include "vela/utilities/chemkin_to_foam.hpp"

#include <array>
#include <bitset>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "chemkinToFoam";

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

// ---------------------------------------------------------------------------
// A small regular-expression engine with flex's syntax subset (classes,
// quoted strings, ., (), |, *, +, ?, {n}) that reports the longest match.
// '.' matches anything but a newline; negated classes match newlines too.

struct ReNode {
    enum Kind { Set, Cat, Alt, Star, Plus, Opt, Rep } kind;
    std::bitset<256> set;
    std::vector<std::unique_ptr<ReNode>> kids;
    int n = 0;
};

class ReParser {
public:
    explicit ReParser(std::string s) : s_(std::move(s)) {}
    std::unique_ptr<ReNode> parse() {
        auto r = alt();
        if (i_ != s_.size()) fatal("chemkinToFoam: bad pattern " + s_);
        return r;
    }

private:
    std::unique_ptr<ReNode> alt() {
        auto left = cat();
        while (i_ < s_.size() && s_[i_] == '|') {
            ++i_;
            auto n = std::make_unique<ReNode>();
            n->kind = ReNode::Alt;
            n->kids.push_back(std::move(left));
            n->kids.push_back(cat());
            left = std::move(n);
        }
        return left;
    }
    std::unique_ptr<ReNode> cat() {
        auto n = std::make_unique<ReNode>();
        n->kind = ReNode::Cat;
        while (i_ < s_.size() && s_[i_] != '|' && s_[i_] != ')') n->kids.push_back(postfix());
        return n;
    }
    std::unique_ptr<ReNode> postfix() {
        auto a = atom();
        while (i_ < s_.size()) {
            const char c = s_[i_];
            if (c == '*' || c == '+' || c == '?') {
                ++i_;
                auto n = std::make_unique<ReNode>();
                n->kind = c == '*' ? ReNode::Star : c == '+' ? ReNode::Plus : ReNode::Opt;
                n->kids.push_back(std::move(a));
                a = std::move(n);
            } else if (c == '{') {
                const auto close = s_.find('}', i_);
                auto n = std::make_unique<ReNode>();
                n->kind = ReNode::Rep;
                n->n = std::atoi(s_.substr(i_ + 1, close - i_ - 1).c_str());
                n->kids.push_back(std::move(a));
                a = std::move(n);
                i_ = close + 1;
            } else {
                break;
            }
        }
        return a;
    }
    static unsigned char esc(char c) {
        switch (c) {
            case 't':
                return '\t';
            case 'f':
                return '\f';
            case 'r':
                return '\r';
            case 'n':
                return '\n';
            default:
                return static_cast<unsigned char>(c);
        }
    }
    std::unique_ptr<ReNode> single(std::bitset<256> set) {
        auto n = std::make_unique<ReNode>();
        n->kind = ReNode::Set;
        n->set = set;
        return n;
    }
    std::unique_ptr<ReNode> atom() {
        const char c = s_[i_++];
        if (c == '(') {
            auto r = alt();
            ++i_;  // ')'
            return r;
        }
        if (c == '"') {
            auto n = std::make_unique<ReNode>();
            n->kind = ReNode::Cat;
            while (s_[i_] != '"') {
                std::bitset<256> b;
                b.set(static_cast<unsigned char>(s_[i_++]));
                n->kids.push_back(single(b));
            }
            ++i_;
            return n;
        }
        if (c == '.') {
            std::bitset<256> b;
            b.set();
            b.reset('\n');
            return single(b);
        }
        if (c == '[') {
            std::bitset<256> b;
            bool neg = false;
            if (s_[i_] == '^') neg = true, ++i_;
            bool first = true;
            while (first || s_[i_] != ']') {
                first = false;
                unsigned char lo = static_cast<unsigned char>(s_[i_++]);
                if (lo == '\\') lo = esc(s_[i_++]);
                if (s_[i_] == '-' && s_[i_ + 1] != ']') {
                    ++i_;
                    unsigned char hi = static_cast<unsigned char>(s_[i_++]);
                    if (hi == '\\') hi = esc(s_[i_++]);
                    for (unsigned c2 = lo; c2 <= hi; ++c2) b.set(c2);
                } else {
                    b.set(lo);
                }
            }
            ++i_;
            if (neg) b.flip();
            return single(b);
        }
        std::bitset<256> b;
        b.set(c == '\\' ? esc(s_[i_++]) : static_cast<unsigned char>(c));
        return single(b);
    }
    std::string s_;
    std::size_t i_ = 0;
};

// Thompson NFA.
class Regex {
public:
    explicit Regex(const std::string& pattern) {
        auto ast = ReParser(pattern).parse();
        const Frag f = build(*ast);
        const int accept = add(Match, {});
        patch(f.outs, accept);
        start_ = f.start;
    }
    // Longest match length at `pos`, or -1.
    int longest(const std::string& text, std::size_t pos) const {
        std::vector<int> cur, next;
        std::vector<unsigned> mark(states_.size(), 0);
        unsigned gen = 1;
        int best = -1;
        addState(cur, start_, mark, gen);
        for (std::size_t k = pos;; ++k) {
            for (int s : cur)
                if (states_[static_cast<std::size_t>(s)].kind == Match) best = static_cast<int>(k - pos);
            if (k >= text.size() || cur.empty()) break;
            const unsigned char ch = static_cast<unsigned char>(text[k]);
            next.clear();
            ++gen;
            for (int s : cur) {
                const State& st = states_[static_cast<std::size_t>(s)];
                if (st.kind == Char && st.set.test(ch)) addState(next, st.out, mark, gen);
            }
            cur.swap(next);
        }
        return best;
    }

private:
    enum Kind { Char, Split, Match };
    struct State {
        Kind kind;
        std::bitset<256> set;
        int out = -1, out1 = -1;
    };
    struct Frag {
        int start;
        std::vector<std::pair<int, int>> outs;  // (state, which out)
    };
    int add(Kind k, std::bitset<256> set) {
        states_.push_back({k, set, -1, -1});
        return static_cast<int>(states_.size() - 1);
    }
    void patch(const std::vector<std::pair<int, int>>& outs, int to) {
        for (const auto& [s, w] : outs)
            (w == 0 ? states_[static_cast<std::size_t>(s)].out : states_[static_cast<std::size_t>(s)].out1) = to;
    }
    Frag empty() {
        const int s = add(Split, {});
        // A split with both outs dangling to the same target acts as epsilon.
        return {s, {{s, 0}}};
    }
    Frag build(const ReNode& n) {
        switch (n.kind) {
            case ReNode::Set: {
                const int s = add(Char, n.set);
                return {s, {{s, 0}}};
            }
            case ReNode::Cat: {
                if (n.kids.empty()) return empty();
                Frag f = build(*n.kids[0]);
                for (std::size_t i = 1; i < n.kids.size(); ++i) {
                    Frag g = build(*n.kids[i]);
                    patch(f.outs, g.start);
                    f.outs = g.outs;
                }
                return f;
            }
            case ReNode::Alt: {
                Frag a = build(*n.kids[0]), b = build(*n.kids[1]);
                const int s = add(Split, {});
                states_[static_cast<std::size_t>(s)].out = a.start;
                states_[static_cast<std::size_t>(s)].out1 = b.start;
                a.outs.insert(a.outs.end(), b.outs.begin(), b.outs.end());
                return {s, a.outs};
            }
            case ReNode::Star: {
                Frag a = build(*n.kids[0]);
                const int s = add(Split, {});
                states_[static_cast<std::size_t>(s)].out = a.start;
                patch(a.outs, s);
                return {s, {{s, 1}}};
            }
            case ReNode::Plus: {
                Frag a = build(*n.kids[0]);
                const int s = add(Split, {});
                states_[static_cast<std::size_t>(s)].out = a.start;
                patch(a.outs, s);
                return {a.start, {{s, 1}}};
            }
            case ReNode::Opt: {
                Frag a = build(*n.kids[0]);
                const int s = add(Split, {});
                states_[static_cast<std::size_t>(s)].out = a.start;
                a.outs.push_back({s, 1});
                return {s, a.outs};
            }
            case ReNode::Rep: {
                if (n.n == 0) return empty();
                Frag f = build(*n.kids[0]);
                for (int i = 1; i < n.n; ++i) {
                    Frag g = build(*n.kids[0]);
                    patch(f.outs, g.start);
                    f.outs = g.outs;
                }
                return f;
            }
        }
        return empty();
    }
    void addState(std::vector<int>& list, int s, std::vector<unsigned>& mark, unsigned gen) const {
        if (s < 0 || mark[static_cast<std::size_t>(s)] == gen) return;
        mark[static_cast<std::size_t>(s)] = gen;
        const State& st = states_[static_cast<std::size_t>(s)];
        if (st.kind == Split) {
            addState(list, st.out, mark, gen);
            addState(list, st.out1, mark, gen);
            return;
        }
        list.push_back(s);
    }
    std::vector<State> states_;
    int start_ = 0;
};

// Expands {name} definitions (each wrapped in parentheses, as flex does).
std::string expand(const std::string& p, const std::map<std::string, std::string>& defs) {
    std::string out;
    bool quoted = false, inClass = false;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const char c = p[i];
        if (!inClass && c == '"') quoted = !quoted;
        if (!quoted && c == '[') inClass = true;
        if (inClass && c == ']' && i > 0 && p[i - 1] != '[') inClass = false;
        if (!quoted && !inClass && c == '{' && i + 1 < p.size() &&
            !std::isdigit(static_cast<unsigned char>(p[i + 1]))) {
            const auto close = p.find('}', i);
            const std::string name = p.substr(i + 1, close - i - 1);
            out += "(" + expand(defs.at(name), defs) + ")";
            i = close;
            continue;
        }
        out += c;
    }
    return out;
}

// ---------------------------------------------------------------------------
// Scanner states and rules (in OpenFOAM's rule order).

enum StateId {
    INITIAL,
    readElements,
    readIsotopeMolW,
    readSpecies,
    readThermoAll,
    readThermoSpecieName,
    readThermoDate,
    readThermoFormula,
    readThermoPhase,
    readThermoTemps,
    readThermoFormula2,
    readThermoLineLabel1,
    readThermoCoeff1,
    readThermoLineLabel2,
    readThermoCoeff2,
    readThermoLineLabel3,
    readThermoCoeff3,
    readThermoLineLabel4,
    readReactionsUnits,
    readReactionKeyword,
    readSpecieNamePlus,
    readReactionDelimiter,
    readPDependentSpecie,
    readThirdBodyEfficiency,
    readReactionCoeffs,
    readTdepSpecie,
    readReactionOrderSpecie,
    readReactionOrder,
    readReactionUnit,
    CHEMKINError,
    nStates
};

const char* const kStateNames[] = {"reading CHEMKIN III file",
                                   "reading elements",
                                   "reading isotope molecular weight",
                                   "reading species",
                                   "reading all thermodynamic data temperatures",
                                   "reading thermodynamic specie name",
                                   "reading thermodynamic data date",
                                   "reading thermodynamic data specie formula",
                                   "reading thermodynamic data specie phase",
                                   "reading thermodynamic data temperatures",
                                   "reading thermodynamic data specie formula (supplement)",
                                   "reading thermodynamic data line label 1",
                                   "reading thermodynamic data coefficient set 1",
                                   "reading thermodynamic data line label 2",
                                   "reading thermodynamic data coefficient set 2",
                                   "reading thermodynamic data line label 3",
                                   "reading thermodynamic data coefficient set 3",
                                   "reading thermodynamic data line label 4",
                                   "reading reaction units",
                                   "reading reaction specie/keyword",
                                   "reading reaction specie",
                                   "reading reaction delimiter",
                                   "reading reaction pressure dependent specie",
                                   "reading third-body efficiency",
                                   "reading reaction coeff",
                                   "reading temperature dependent specie name",
                                   "reading reaction order specie name",
                                   "reading reaction order",
                                   "reading reaction unit",
                                   "error"};

enum RuleId {
    rComment,
    rElements,
    rElementName,
    rStartIsotopeMolW,
    rIsotopeMolW,
    rElementsEnd,
    rSpecies,
    rSpecieName,
    rThermo,
    rThermoAll,
    rThermoAllTemps,
    rThermoSpecieName,
    rThermoDate,
    rThermoFormula,
    rThermoPhase,
    rThermoTemps,
    rThermoFormula2,
    rThermoLineLabel1,
    rThermoCoeff1,
    rThermoLineLabel2,
    rThermoCoeff2,
    rThermoLineLabel3,
    rThermoCoeff3,
    rThermoLineLabel4,
    rThermoEnd,
    rReactions,
    rCalPerMol,
    rKcalPerMol,
    rJoulePerMol,
    rKelvins,
    rOtherReactionsUnit,
    rReactionsUnitsNewline,
    rY,
    rReactionKeyword,
    rReactionKeywordSlash,
    rSpecieNamePlus,
    rSpecieDelimiter,
    rIrreversibleDelimiter,
    rReversibleDelimiter,
    rAmpersand,
    rReactionCoeffs,
    rThirdBodyEfficiency,
    rStartPDependentSpecie,
    rPDependentSpecie,
    rReactionCoeff,
    rEndReactionCoeffs,
    rTdepSpecie,
    rReactionOrderSpecie,
    rReactionOrder,
    rCal,
    rKcal,
    rJoule,
    rKjoule,
    rKelvin,
    rOtherReactionUnit,
    rUnitEnd,
    rNewline,
    rAnyChar,
    rErrorRest
};

struct Rule {
    RuleId id;
    std::vector<int> states;  // empty = every state (<*>)
    std::string pattern;
};

class Scanner {
public:
    Scanner() {
        const std::map<std::string, std::string> d = {
            {"one_space", "[ \\t\\f\\r]"},
            {"space", "{one_space}*"},
            {"some_space", "{one_space}+"},
            {"digit", "[0-9]"},
            {"exponent_part", "[eEdD][-+]?{digit}+"},
            {"fractional_constant", "[-+]?(({digit}*\".\"{digit}+)|({digit}+\".\"?))"},
            {"floatNum", "(({fractional_constant}{exponent_part}?)|({digit}+{exponent_part}))"},
            {"elements", "{space}(\"ELEMENTS\"|\"ELEM\"){space}"},
            {"species", "{space}(\"SPECIES\"|\"SPECIE\"|\"SPEC\"){space}"},
            {"thermoAll", "{space}\"THERMO\"{some_space}\"ALL\"{space}"},
            {"thermo", "{space}\"THERMO\"{space}"},
            {"reactions", "{space}(\"REACTIONS\"|\"REAC\"){space}"},
            {"end", "{space}\"END\"{space}"},
            {"elementName", "{space}([A-Z]|([A-Z][A-Z])){space}"},
            {"startIsotopeMolW", "{space}\"/\"{space}"},
            {"isotopeMolW", "{space}{floatNum}{space}\"/\"{space}"},
            {"specieName", "{space}[A-Za-z](([A-Za-z0-9)*+-])|(\"(\"[^+]))*{space}"},
            {"Y", "{space}{floatNum}{space}"},
            {"thermoTemp", ".{10}"},
            {"thermoSpecieName", ".{18}"},
            {"thermoDate", ".{6}"},
            {"thermoFormula", ".{20}"},
            {"thermoPhase", "S|L|G|C"},
            {"thermoLowTemp", ".{10}"},
            {"thermoHighTemp", ".{10}"},
            {"thermoCommonTemp", ".{8}"},
            {"thermoFormula2", ".{5}"},
            {"thermoCoeff", ".{15}"},
            {"thermoLineLabel1", "\" \"1{space}"},
            {"thermoLineLabel2", "\" \"{4}2{space}"},
            {"thermoLineLabel3", "\" \"{4}3{space}"},
            {"thermoLineLabel4", "\" \"{4}4{space}"},
            {"specieDelimiter", "{space}\"+\"{space}"},
            {"reversibleReactionDelimiter", "{space}(\"=\"|\"<=>\"){space}"},
            {"irreversibleReactionDelimiter", "{space}\"=>\"{space}"},
            {"startPDependentSpecie", "{space}\"(\"{space}\"+\"{space}"},
            {"pDependentSpecie", "{specieName}\")\"{space}"},
            {"reactionCoeffs", "{space}{floatNum}{some_space}{floatNum}{some_space}{floatNum}{space}"},
            {"reactionKeyword", "{space}[A-Za-z](([A-Za-z0-9)*-])|(\"(\"[^+]))*{space}"},
            {"reactionKeywordSlash", "{reactionKeyword}\"/\"{space}"},
            {"thirdBodyEfficiency", "{space}{floatNum}{space}\"/\"{space}"},
            {"startReactionCoeffs", "{space}\"/\"{space}"},
            {"endReactionCoeffs", "{space}\"/\"{space}"},
            {"reactionCoeff", "{space}{floatNum}{space}"},
            {"calPerMol", "{space}\"CAL/MOLE\"{space}"},
            {"kcalPerMol", "{space}\"KCAL/MOLE\"{space}"},
            {"joulePerMol", "{space}\"JOULES/MOLE\"{space}"},
            {"kelvins", "{space}\"KELVINS\"{space}"},
            {"otherReactionsUnit", "{space}(\"EVOLTS\"|\"MOLES\"|\"MOLECULES\"){space}"},
            {"cal", "{space}\"CAL\"{space}"},
            {"kcal", "{space}\"KCAL\"{space}"},
            {"joule", "{space}\"JOUL\"{space}"},
            {"kjoule", "{space}\"KJOU\"{space}"},
            {"kelvin", "{space}(\"KELV\"|\"KELVIN\"){space}"},
        };
        const std::vector<Rule> rules = {
            {rComment, {}, "{space}\"!\".*"},
            {rElements, {INITIAL}, "{elements}"},
            {rElementName, {readElements}, "{elementName}"},
            {rStartIsotopeMolW, {readElements}, "{startIsotopeMolW}"},
            {rIsotopeMolW, {readIsotopeMolW}, "{isotopeMolW}"},
            {rElementsEnd, {readElements}, "{end}"},
            {rSpecies, {INITIAL, readElements}, "{species}"},
            {rSpecieName, {readSpecies}, "{specieName}"},
            {rThermo, {INITIAL, readSpecies}, "{thermo}"},
            {rThermoAll, {INITIAL, readSpecies}, "{thermoAll}"},
            {rThermoAllTemps, {readThermoAll}, "{thermoTemp}{thermoTemp}{thermoTemp}"},
            {rThermoSpecieName, {readThermoSpecieName}, "{thermoSpecieName}"},
            {rThermoDate, {readThermoDate}, "{thermoDate}"},
            {rThermoFormula, {readThermoFormula}, "{thermoFormula}"},
            {rThermoPhase, {readThermoPhase}, "{thermoPhase}"},
            {rThermoTemps, {readThermoTemps}, "{thermoLowTemp}{thermoHighTemp}{thermoCommonTemp}"},
            {rThermoFormula2, {readThermoFormula2}, "{thermoFormula2}"},
            {rThermoLineLabel1, {readThermoLineLabel1}, "{thermoLineLabel1}"},
            {rThermoCoeff1, {readThermoCoeff1}, "{thermoCoeff}{thermoCoeff}{thermoCoeff}{thermoCoeff}{thermoCoeff}"},
            {rThermoLineLabel2, {readThermoLineLabel2}, "{thermoLineLabel2}"},
            {rThermoCoeff2, {readThermoCoeff2}, "{thermoCoeff}{thermoCoeff}{thermoCoeff}{thermoCoeff}{thermoCoeff}"},
            {rThermoLineLabel3, {readThermoLineLabel3}, "{thermoLineLabel3}"},
            {rThermoCoeff3, {readThermoCoeff3}, "{thermoCoeff}{thermoCoeff}{thermoCoeff}{thermoCoeff}{thermoCoeff}"},
            {rThermoLineLabel4, {readThermoLineLabel4}, "{thermoLineLabel4}"},
            {rThermoEnd, {readThermoSpecieName}, "{end}"},
            {rReactions, {INITIAL, readThermoSpecieName}, "{reactions}"},
            {rCalPerMol, {readReactionsUnits}, "{calPerMol}"},
            {rKcalPerMol, {readReactionsUnits}, "{kcalPerMol}"},
            {rJoulePerMol, {readReactionsUnits}, "{joulePerMol}"},
            {rKelvins, {readReactionsUnits}, "{kelvins}"},
            {rOtherReactionsUnit, {readReactionsUnits}, "{otherReactionsUnit}"},
            {rReactionsUnitsNewline, {readReactionsUnits}, "\\n"},
            {rY, {readReactionKeyword}, "{Y}"},
            {rReactionKeyword, {readReactionKeyword}, "{reactionKeyword}"},
            {rReactionKeywordSlash, {readReactionKeyword}, "{reactionKeywordSlash}"},
            {rSpecieNamePlus, {readSpecieNamePlus}, "\"+\""},
            {rSpecieDelimiter, {readReactionDelimiter}, "{specieDelimiter}"},
            {rIrreversibleDelimiter, {readReactionDelimiter}, "{irreversibleReactionDelimiter}"},
            {rReversibleDelimiter, {readReactionDelimiter}, "{reversibleReactionDelimiter}"},
            {rAmpersand, {readReactionDelimiter}, "&"},
            {rReactionCoeffs, {readReactionDelimiter}, "{reactionCoeffs}"},
            {rThirdBodyEfficiency, {readThirdBodyEfficiency}, "{thirdBodyEfficiency}"},
            {rStartPDependentSpecie, {readReactionDelimiter}, "{startPDependentSpecie}"},
            {rPDependentSpecie, {readPDependentSpecie}, "{pDependentSpecie}"},
            {rReactionCoeff, {readReactionCoeffs}, "{reactionCoeff}"},
            {rEndReactionCoeffs, {readReactionCoeffs}, "{endReactionCoeffs}"},
            {rTdepSpecie, {readTdepSpecie}, "{specieName}"},
            {rReactionOrderSpecie, {readReactionOrderSpecie}, "{specieName}"},
            {rReactionOrder, {readReactionOrder}, "{reactionCoeff}{endReactionCoeffs}"},
            {rCal, {readReactionUnit}, "{cal}"},
            {rKcal, {readReactionUnit}, "{kcal}"},
            {rJoule, {readReactionUnit}, "{joule}"},
            {rKjoule, {readReactionUnit}, "{kjoule}"},
            {rKelvin, {readReactionUnit}, "{kelvin}"},
            {rOtherReactionUnit, {readReactionUnit}, "{otherReactionsUnit}"},
            {rUnitEnd, {readReactionUnit}, "{endReactionCoeffs}"},
            {rNewline, {}, "\\n"},
            {rAnyChar, {}, "."},
            {rErrorRest, {CHEMKINError}, ".*"},
        };
        // flex: a rule without start conditions is active in INITIAL only
        // (all other states are exclusive); <*> rules everywhere.
        for (const Rule& r : rules) {
            compiled_.push_back({r.id, std::make_unique<Regex>(expand(r.pattern, d))});
            std::vector<bool> active(nStates, r.states.empty());
            for (int s : r.states) active[static_cast<std::size_t>(s)] = true;
            for (int s = 0; s < nStates; ++s)
                if (active[static_cast<std::size_t>(s)])
                    byState_[static_cast<std::size_t>(s)].push_back(compiled_.size() - 1);
        }
    }

    // The rule matching at `pos` in `state` (longest, then earliest) and its
    // length; -1 when nothing matches.
    std::pair<RuleId, int> match(int state, const std::string& text, std::size_t pos) const {
        int best = -1;
        RuleId id = rAnyChar;
        for (std::size_t r : byState_[static_cast<std::size_t>(state)]) {
            const int n = compiled_[r].second->longest(text, pos);
            if (n > best && n > 0) best = n, id = compiled_[r].first;
        }
        return {id, best};
    }

private:
    std::vector<std::pair<RuleId, std::unique_ptr<Regex>>> compiled_;
    std::array<std::vector<std::size_t>, nStates> byState_;
};

// ---------------------------------------------------------------------------

// CHEMKIN-II periodic table (as OpenFOAM's atomicWeights).
const std::map<std::string, double>& atomicWeights() {
    static const std::map<std::string, double> w = {
        {"E", 0},          {"e", 5.45e-4},    {"H", 1.00797},    {"D", 2.01410},    {"T", 3.01604},
        {"He", 4.00260},   {"Li", 6.93900},   {"Be", 9.01220},   {"B", 10.81100},   {"C", 12.01115},
        {"N", 14.00670},   {"O", 15.99940},   {"F", 18.99840},   {"Ne", 20.18300},  {"Na", 22.98980},
        {"Mg", 24.31200},  {"Al", 26.98150},  {"Si", 28.08600},  {"P", 30.97380},   {"S", 32.06400},
        {"Cl", 35.45300},  {"Ar", 39.94800},  {"K", 39.10200},   {"Ca", 40.08000},  {"Sc", 44.95600},
        {"Ti", 47.90000},  {"V", 50.94200},   {"Cr", 51.99600},  {"Mn", 54.93800},  {"Fe", 55.84700},
        {"Co", 58.93320},  {"Ni", 58.71000},  {"Cu", 63.54000},  {"Zn", 65.37000},  {"Ga", 69.72000},
        {"Ge", 72.59000},  {"As", 74.92160},  {"Se", 78.96000},  {"Br", 79.90090},  {"Kr", 83.80000},
        {"Rb", 85.47000},  {"Sr", 87.62000},  {"Y", 88.90500},   {"Zr", 91.22000},  {"Nb", 92.90600},
        {"Mo", 95.94000},  {"Tc", 99.00000},  {"Ru", 101.07000}, {"Rh", 102.90500}, {"Pd", 106.40000},
        {"Ag", 107.87000}, {"Cd", 112.40000}, {"In", 114.82000}, {"Sn", 118.69000}, {"Sb", 121.75000},
        {"Te", 127.60000}, {"I", 126.90440},  {"Xe", 131.30000}, {"Cs", 132.90500}, {"Ba", 137.34000},
        {"La", 138.91000}, {"Ce", 140.12000}, {"Pr", 140.90700}, {"Nd", 144.24000}, {"Pm", 145.00000},
        {"Sm", 150.35000}, {"Eu", 151.96000}, {"Gd", 157.25000}, {"Tb", 158.92400}, {"Dy", 162.50000},
        {"Ho", 164.93000}, {"Er", 167.26000}, {"Tm", 168.93400}, {"Yb", 173.04000}, {"Lu", 174.99700},
        {"Hf", 178.49000}, {"Ta", 180.94800}, {"W", 183.85000},  {"Re", 186.20000}, {"Os", 190.20000},
        {"Ir", 192.20000}, {"Pt", 195.09000}, {"Au", 196.96700}, {"Hg", 200.59000}, {"Tl", 204.37000},
        {"Pb", 207.19000}, {"Bi", 208.98000}, {"Po", 210.00000}, {"At", 210.00000}, {"Rn", 222.00000},
        {"Fr", 223.00000}, {"Ra", 226.00000}, {"Ac", 227.00000}, {"Th", 232.03800}, {"Pa", 231.00000},
        {"U", 238.03000},  {"Np", 237.00000}, {"Pu", 242.00000}, {"Am", 243.00000}, {"Cm", 247.00000},
        {"Bk", 249.00000}, {"Cf", 251.00000}, {"Es", 254.00000}, {"Fm", 253.00000}};
    return w;
}

// Output precision: 10 as chemkinToFoam writes; 17 (exact) when a solver
// reads CHEMKIN files itself and must see OpenFOAM's in-memory values.
thread_local int tPrecision = 10;

std::string num(double v) {
    std::ostringstream os;
    os.precision(tPrecision);
    os << v;
    return os.str();
}

// OpenFOAM word::validate: drops whitespace, quotes, '/', ';', '{', '}'.
std::string validWord(const std::string& s) {
    std::string out;
    for (char c : s)
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' && c != '{' &&
            c != '}')
            out += c;
    return out;
}

// chemkinReader::stringToScalar: spaces dropped, D/d exponents, atof.
double toScalar(std::string s) {
    std::string t;
    for (char c : s) {
        if (c == ' ') continue;
        t += (c == 'D' || c == 'd') ? 'e' : c;
    }
    return std::atof(t.c_str());
}

void correctElementName(std::string& e) {
    if (e.size() == 2)
        e[1] = static_cast<char>(std::tolower(static_cast<unsigned char>(e[1])));
    else if (!e.empty() && e[0] == 'E')
        e = "e";
}

std::string kw(int indent, const std::string& key) {
    std::string s(static_cast<std::size_t>(indent), ' ');
    s += key;
    const int pad = std::max(1, 16 - static_cast<int>(key.size()));
    s += std::string(static_cast<std::size_t>(pad), ' ');
    return s;
}
std::string entry(int indent, const std::string& key, const std::string& value) {
    return kw(indent, key) + value + ";\n";
}
std::string begin(int indent, const std::string& key) {
    const std::string in(static_cast<std::size_t>(indent), ' ');
    return in + key + "\n" + in + "{\n";
}
std::string end(int indent) { return std::string(static_cast<std::size_t>(indent), ' ') + "}\n"; }

enum ReactionType { irreversible, reversible, nonEquilibriumReversible, unknownReactionType };
enum RateType {
    Arrhenius,
    thirdBodyArrhenius,
    unimolecularFallOff,
    chemicallyActivatedBimolecular,
    LandauTeller,
    Janev,
    powerSeries,
    unknownReactionRateType
};
enum FallOffType { Lindemann, Troe, SRI, unknownFallOffFunctionType };
const char* const kReactionTypeNames[] = {"irreversible", "reversible", "nonEquilibriumReversible",
                                          "unknownReactionType"};
const char* const kRateTypeNames[] = {
    "Arrhenius", "thirdBodyArrhenius", "unimolecularFallOff",    "chemicallyActivatedBimolecular", "LandauTeller",
    "Janev",     "powerSeries",        "unknownReactionRateType"};
const char* const kFallOffNames[] = {"Lindemann", "Troe", "SRI", "unknownFallOffFunctionType"};

enum Keyword {
    kThirdBody,
    kLow,
    kHigh,
    kTroe,
    kSri,
    kLT,
    kRLT,
    kJan,
    kFit1,
    kHv,
    kTdep,
    kExci,
    kMome,
    kXsmi,
    kRev,
    kDup,
    kFord,
    kRord,
    kUnits,
    kEnd
};

struct SpecieCoeff {
    int index = 0;
    double stoich = 1, exponent = 1;
};

struct Thermo {
    double W = 0, Tlow = 0, Thigh = 0, Tcommon = 0, As = 0, Ts = 0;
    std::array<double, 7> high{}, low{};        // x R, as OpenFOAM stores them
    std::array<double, 7> rawHigh{}, rawLow{};  // as read
};

using Composition = std::vector<std::pair<std::string, int>>;

class Reader {
public:
    Reader(const io::Dictionary& transport, bool newFormat, double imbalanceTol)
        : transport_(transport), newFormat_(newFormat), imbalanceTol_(imbalanceTol) {
        keywords_ = {{"M", kThirdBody},   {"LOW", kLow},   {"HIGH", kHigh}, {"TROE", kTroe}, {"SRI", kSri},
                     {"LT", kLT},         {"RLT", kRLT},   {"JAN", kJan},   {"FIT1", kFit1}, {"HV", kHv},
                     {"TDEP", kTdep},     {"EXCI", kExci}, {"MOME", kMome}, {"XSMI", kXsmi}, {"REV", kRev},
                     {"DUPLICATE", kDup}, {"DUP", kDup},   {"FORD", kFord}, {"RORD", kRord}, {"UNITS", kUnits},
                     {"END", kEnd}};
    }

    void scan(const std::string& text, bool chemkinFile) {
        // The scanner's locals start afresh for each file (OpenFOAM's lex()
        // is called once per file); its start state and the reader's
        // tables carry over.
        Locals l;
        l.reactionKeywords = chemkinFile;
        std::size_t pos = 0;
        while (pos < text.size()) {
            const auto [rule, len] = scanner().match(state_, text, pos);
            if (len <= 0) fatal("chemkinToFoam: scanner stalled" + line());
            const std::string yy = text.substr(pos, static_cast<std::size_t>(len));
            pos += static_cast<std::size_t>(len);
            if (rule == rAnyChar) {
                // <*>. : the rest of the line is reported.
                const auto nl = text.find('\n', pos);
                const std::string rest = text.substr(pos, nl == std::string::npos ? std::string::npos : nl - pos);
                fatal(std::string("while ") + kStateNames[state_] + " on line " + std::to_string(lineNo_) +
                      "\n    expected " + expects(state_) + " but found '" + yy + rest + "'");
            }
            action(rule, yy, l);
        }
        if (l.finishReaction) addReaction(l);
    }

    const std::vector<std::string>& elementNames() const { return elementNames_; }
    const std::vector<std::string>& species() const { return speciesTable_; }
    const std::string& reactionsText() const { return reactions_; }
    const FoamHashOrder& thermoOrder() const { return thermoOrder_; }
    const std::map<std::string, Thermo>& thermo() const { return thermo_; }
    const std::map<std::string, Composition>& composition() const { return composition_; }
    void resetLine() { lineNo_ = 1; }

private:
    struct Locals {
        double RRreactions = kRRcal, RRreaction = kRRcal, allCommonT = 1000;
        std::string currentElementName, currentSpecieName;
        int currentElementIndex = 0, currentSpecieIndex = 0;
        Composition comp;
        double lowT = 0, highT = 0, commonT = 0;
        std::array<double, 7> high{}, low{};
        SpecieCoeff coeff;
        std::vector<SpecieCoeff> lhs, rhs;
        bool onRhs = false;
        std::array<double, 3> arrhenius{};
        std::vector<double> reactionCoeffs;
        std::vector<double> efficiencies;
        int thirdBodyIndex = -1;
        std::string coeffsName;
        std::map<std::string, std::vector<double>> coeffsTable;
        ReactionType rType = unknownReactionType;
        RateType rrType = Arrhenius;
        FallOffType fofType = unknownFallOffFunctionType;
        std::string pDependentSpecie;
        int lhsThirdBody = 0, rhsThirdBody = 0;
        bool finishReaction = false;
        bool reactionKeywords = false;
    };

    static constexpr double kRRjoule = 8.31451;
    static constexpr double kRRcal = 1.987316;

    static const Scanner& scanner() {
        static const Scanner s;
        return s;
    }

    static std::string expects(int s) {
        static const char* const e[] = {
            "'ELEMENTS' or 'ELEM', 'SPECIES' or 'SPEC', 'THERMO' or 'THERMO ALL', 'REACTIONS'",
            "<elementName>, <isotopeName> / or 'END'",
            "<scalar>/",
            "<specieName> or 'END'",
            "<scalar><scalar><scalar> (3F10.0)",
            "<word> (18A1)",
            "<word> (6A1)",
            "<word><label><word><label><word><label><word><label> (4(2A1,I3))",
            "<char> (A1)",
            "<scalar><scalar><scalar> (E10.0E10.0E8.0)",
            "<word><label> (2A1,I3)",
            "'1' (I1)",
            "<scalar><scalar><scalar><scalar><scalar> (5(E15.0))",
            "'2' (I1)",
            "<scalar><scalar><scalar><scalar><scalar> (5(E15.0))",
            "'3' (I1)",
            "<scalar><scalar><scalar><scalar> (4(E15.0))",
            "'4' (I1)",
            "'CAL/MOLE', 'KCAL/MOLE', 'JOULES/MOLE', 'KELVINS', 'EVOLTS', 'MOLES' or 'MOLECULES'",
            "<word> or <label>",
            "'+'",
            "'+', '=', '<=>', '=>', '(+<word>', '<scalar> <scalar> <scalar>'",
            "<word>')'",
            "<scalar>'/'",
            "<scalar>",
            "<word>",
            "<word>",
            "<scalar>",
            "'MOLE', 'MOLECULE', 'CAL', 'KCAL', 'JOUL', 'KJOU', 'KELV', 'KELVIN', 'EVOL' or 'EVOLTS'",
            ""};
        return e[s];
    }

    std::string line() const { return " on line " + std::to_string(lineNo_); }
    std::string prevLine() const { return " on line " + std::to_string(lineNo_ - 1); }

    int specieIndex(const std::string& name) const {
        auto it = specieIndices_.find(name);
        return it == specieIndices_.end() ? -1 : it->second;
    }

    void setSpeciesTable(Locals& l) {
        speciesTable_ = specieNames_;
        l.efficiencies.assign(specieNames_.size(), 1.0);
    }

    void resetReaction(Locals& l) {
        l.finishReaction = false;
        l.rType = unknownReactionType;
        l.rrType = Arrhenius;
        l.fofType = unknownFallOffFunctionType;
        std::fill(l.efficiencies.begin(), l.efficiencies.end(), 1.0);
        l.pDependentSpecie.clear();
        l.onRhs = false;
    }

    void appendSpecie(Locals& l, int index) {
        if (l.finishReaction) {
            addReaction(l);
            resetReaction(l);
        }
        l.coeff.index = index;
        (l.onRhs ? l.rhs : l.lhs).push_back(l.coeff);
        state_ = readReactionDelimiter;
    }

    void action(RuleId rule, const std::string& yy, Locals& l) {
        switch (rule) {
            case rComment:
                return;
            case rElements:
                state_ = readElements;
                return;
            case rElementName: {
                l.currentElementName = validWord(yy);
                correctElementName(l.currentElementName);
                if (!elementIndices_.count(l.currentElementName)) {
                    elementIndices_[l.currentElementName] = l.currentElementIndex++;
                    elementNames_.push_back(l.currentElementName);
                } else {
                    std::cerr << "Warning: element " << l.currentElementName << " already in table.\n";
                }
                return;
            }
            case rStartIsotopeMolW:
                state_ = readIsotopeMolW;
                return;
            case rIsotopeMolW:
                isotopeWeights_.emplace(l.currentElementName, toScalar(yy));
                state_ = readElements;
                return;
            case rElementsEnd:
                state_ = INITIAL;
                return;
            case rSpecies:
                state_ = readSpecies;
                return;
            case rSpecieName: {
                const std::string name = validWord(yy);
                if (name == "THERMO") {
                    setSpeciesTable(l);
                    state_ = readThermoSpecieName;
                } else if (name == "END") {
                    setSpeciesTable(l);
                    state_ = INITIAL;
                } else if (!specieIndices_.count(name)) {
                    specieNames_.push_back(name);
                    specieIndices_[name] = l.currentSpecieIndex++;
                } else {
                    std::cerr << "Warning: specie " << name << " already in table.\n";
                }
                return;
            }
            case rThermo:
                state_ = readThermoSpecieName;
                return;
            case rThermoAll:
                state_ = readThermoAll;
                return;
            case rThermoAllTemps:
                l.allCommonT = toScalar(yy.substr(10, 10));
                state_ = readThermoSpecieName;
                return;
            case rThermoSpecieName: {
                std::string s = yy;
                if (newFormat_) {
                    for (char& c : s)
                        if (c == ' ') c = '_';
                    const auto e = s.find_last_not_of('_');
                    l.currentSpecieName = s.substr(0, e == std::string::npos ? 0 : e + 1);
                } else {
                    const auto sp = s.find(' ');
                    l.currentSpecieName = sp == std::string::npos ? s : s.substr(0, sp);
                }
                state_ = readThermoDate;
                return;
            }
            case rThermoDate:
                state_ = readThermoFormula;
                return;
            case rThermoFormula: {
                l.comp.clear();
                for (int i = 0; i < 4; ++i) {
                    std::string e = validWord(yy.substr(static_cast<std::size_t>(5 * i), 2));
                    const int n = std::atoi(yy.substr(static_cast<std::size_t>(5 * i + 2), 3).c_str());
                    if (!e.empty() && n) {
                        correctElementName(e);
                        l.comp.emplace_back(e, n);
                    }
                }
                state_ = readThermoPhase;
                return;
            }
            case rThermoPhase:
                state_ = readThermoTemps;
                return;
            case rThermoTemps:
                l.lowT = toScalar(yy.substr(0, 10));
                l.highT = toScalar(yy.substr(10, 10));
                l.commonT = toScalar(yy.substr(20, 8));
                if (l.commonT < 1e-15) l.commonT = l.allCommonT;
                state_ = readThermoFormula2;
                return;
            case rThermoFormula2: {
                std::string e = validWord(yy.substr(0, 2));
                const int n = std::atoi(yy.substr(2, 3).c_str());
                if (!e.empty() && e.find('0') == std::string::npos && n) {
                    correctElementName(e);
                    l.comp.emplace_back(e, n);
                }
                composition_[l.currentSpecieName] = l.comp;
                state_ = readThermoLineLabel1;
                return;
            }
            case rThermoLineLabel1:
                state_ = readThermoCoeff1;
                return;
            case rThermoCoeff1:
                for (int i = 0; i < 5; ++i)
                    l.high[static_cast<std::size_t>(i)] = toScalar(yy.substr(static_cast<std::size_t>(15 * i), 15));
                state_ = readThermoLineLabel2;
                return;
            case rThermoLineLabel2:
                state_ = readThermoCoeff2;
                return;
            case rThermoCoeff2:
                l.high[5] = toScalar(yy.substr(0, 15));
                l.high[6] = toScalar(yy.substr(15, 15));
                l.low[0] = toScalar(yy.substr(30, 15));
                l.low[1] = toScalar(yy.substr(45, 15));
                l.low[2] = toScalar(yy.substr(60, 15));
                state_ = readThermoLineLabel3;
                return;
            case rThermoLineLabel3:
                state_ = readThermoCoeff3;
                return;
            case rThermoCoeff3:
                for (int i = 0; i < 4; ++i)
                    l.low[static_cast<std::size_t>(3 + i)] = toScalar(yy.substr(static_cast<std::size_t>(15 * i), 15));
                state_ = readThermoLineLabel4;
                return;
            case rThermoLineLabel4: {
                Thermo t;
                t.W = molecularWeight(l.comp);
                const double R = thermo::universalGasConstant() / t.W;
                t.Tlow = l.lowT;
                t.Thigh = l.highT;
                t.Tcommon = l.commonT;
                t.rawHigh = l.high;
                t.rawLow = l.low;
                for (std::size_t i = 0; i < 7; ++i) {
                    t.high[i] = l.high[i] * R;
                    t.low[i] = l.low[i] * R;
                }
                const io::Entry* e = transport_.findEntry(l.currentSpecieName);
                if (!e || !e->isDict())
                    fatal("keyword " + l.currentSpecieName + " is undefined in dictionary \"" +
                          transport_.sourceName() + "\"");
                const io::Dictionary& d = e->dict();
                if (!d.found("transport"))
                    fatal("keyword transport is undefined in dictionary \"" + transport_.sourceName() + "/" +
                          l.currentSpecieName + "\"");
                t.As = d.subDict("transport").get<double>("As");
                t.Ts = d.subDict("transport").get<double>("Ts");
                thermoOrder_.erase(l.currentSpecieName);
                thermoOrder_.insert(l.currentSpecieName);
                thermo_[l.currentSpecieName] = t;
                state_ = readThermoSpecieName;
                return;
            }
            case rThermoEnd:
                TlowDefault_ = std::max(TlowDefault_, l.lowT);
                ThighDefault_ = std::min(ThighDefault_, l.highT);
                state_ = INITIAL;
                return;
            case rReactions:
                l.coeff.stoich = l.coeff.exponent = 1.0;
                state_ = readReactionsUnits;
                return;
            case rCalPerMol:
                l.RRreactions = kRRcal;
                return;
            case rKcalPerMol:
                l.RRreactions = kRRcal / 1000.0;
                return;
            case rJoulePerMol:
                l.RRreactions = kRRjoule;
                return;
            case rKelvins:
                l.RRreactions = 1.0;
                return;
            case rOtherReactionsUnit:
                return;
            case rReactionsUnitsNewline:
                ++lineNo_;
                state_ = readReactionKeyword;
                return;
            case rY:
                l.coeff.stoich = std::atof(yy.c_str());
                l.coeff.exponent = l.coeff.stoich;
                return;
            case rReactionKeyword:
                reactionKeyword(yy, l);
                return;
            case rReactionKeywordSlash:
                reactionKeywordSlash(yy, l);
                return;
            case rSpecieNamePlus: {
                l.currentSpecieName += "+";
                const int i = specieIndex(l.currentSpecieName);
                if (i < 0) fatal("unknown specie " + l.currentSpecieName + line());
                appendSpecie(l, i);
                return;
            }
            case rSpecieDelimiter:
                l.coeff.stoich = l.coeff.exponent = 1.0;
                state_ = readReactionKeyword;
                return;
            case rIrreversibleDelimiter:
                l.coeff.stoich = l.coeff.exponent = 1.0;
                l.rType = irreversible;
                l.onRhs = true;
                state_ = readReactionKeyword;
                return;
            case rReversibleDelimiter:
                l.coeff.stoich = l.coeff.exponent = 1.0;
                l.rType = reversible;
                l.onRhs = true;
                state_ = readReactionKeyword;
                return;
            case rAmpersand:
                return;
            case rReactionCoeffs: {
                std::string s = yy;
                for (char& c : s)
                    if (c == 'd' || c == 'D') c = 'e';
                std::istringstream is(s);
                for (std::size_t i = 0; i < 3; ++i) {
                    std::string tok;
                    is >> tok;
                    l.arrhenius[i] = std::strtod(tok.c_str(), nullptr);
                }
                l.finishReaction = true;
                l.coeff.stoich = l.coeff.exponent = 1.0;
                l.RRreaction = l.RRreactions;
                if (l.lhsThirdBody || l.rhsThirdBody) {
                    if (!l.lhsThirdBody || !l.rhsThirdBody)
                        fatal("Third body not present on both sides of reaction" + line());
                    if (l.lhsThirdBody != 1)
                        fatal("More than 1 third body present on l.h.s. side of reaction" + line());
                    if (l.rhsThirdBody != 1)
                        fatal("More than 1 third body present on r.h.s. side of reaction" + line());
                    l.lhsThirdBody = l.rhsThirdBody = 0;
                }
                state_ = readReactionKeyword;
                return;
            }
            case rThirdBodyEfficiency:
                l.efficiencies.at(static_cast<std::size_t>(l.thirdBodyIndex)) = toScalar(yy);
                state_ = readReactionKeyword;
                return;
            case rStartPDependentSpecie:
                state_ = readPDependentSpecie;
                return;
            case rPDependentSpecie: {
                const std::string rhsName = l.pDependentSpecie;
                l.pDependentSpecie = validWord(yy);
                l.pDependentSpecie.pop_back();
                if (l.rrType == thirdBodyArrhenius)
                    fatal("The pressure-dependent third-body '" + l.pDependentSpecie +
                          "' is given in non-pressure-dependent third-body reaction" + line());
                if (!l.onRhs) {
                    ++l.lhsThirdBody;
                } else {
                    if (l.pDependentSpecie != rhsName)
                        fatal("The third-body reactant '" + l.pDependentSpecie +
                              "' is not the same as the third-body product '" + rhsName +
                              "' in pressure-dependent reaction" + line());
                    ++l.rhsThirdBody;
                }
                if (l.pDependentSpecie != "M") {
                    const int i = specieIndex(l.pDependentSpecie);
                    if (i < 0) fatal("unknown third-body specie " + l.pDependentSpecie + line());
                    std::fill(l.efficiencies.begin(), l.efficiencies.end(), 0.0);
                    l.efficiencies.at(static_cast<std::size_t>(i)) = 1.0;
                }
                state_ = readReactionDelimiter;
                return;
            }
            case rReactionCoeff:
                l.reactionCoeffs.push_back(toScalar(yy));
                return;
            case rEndReactionCoeffs:
                l.coeffsTable.emplace(l.coeffsName, l.reactionCoeffs);  // insert: first kept
                l.reactionCoeffs.clear();
                state_ = readReactionKeyword;
                return;
            case rTdepSpecie:
                fatal("Temperature-dependent reaction" + line() + "not yet supported");
            case rReactionOrderSpecie: {
                l.currentSpecieName = validWord(yy);
                const int i = specieIndex(l.currentSpecieName);
                if (i < 0)
                    fatal("unknown specie " + l.currentSpecieName + " given in reaction-order specification" + line());
                l.currentSpecieIndex = i;
                state_ = readReactionOrder;
                return;
            }
            case rReactionOrder: {
                auto& side = l.onRhs ? l.rhs : l.lhs;
                bool found = false;
                for (SpecieCoeff& c : side)
                    if (c.index == l.currentSpecieIndex) {
                        c.exponent = toScalar(yy);
                        found = true;
                        break;
                    }
                if (!found)
                    fatal("Specie " + l.currentSpecieName + line() + " not present in " +
                          (l.onRhs ? "r.h.s." : "l.h.s.") + " of reaction");
                state_ = readReactionKeyword;
                return;
            }
            case rCal:
                l.RRreaction = kRRcal;
                return;
            case rKcal:
                l.RRreaction = kRRcal / 1000.0;
                return;
            case rJoule:
                l.RRreaction = kRRjoule;
                return;
            case rKjoule:
                l.RRreaction = kRRjoule / 1000.0;
                return;
            case rKelvin:
                l.RRreaction = 1.0;
                return;
            case rOtherReactionUnit:
                return;
            case rUnitEnd:
                state_ = readReactionKeyword;
                return;
            case rNewline:
                ++lineNo_;
                return;
            case rAnyChar:
            case rErrorRest:
                return;
        }
    }

    void reactionKeyword(const std::string& yy, Locals& l) {
        const std::string keyword = validWord(yy);
        auto it = l.reactionKeywords ? keywords_.find(keyword) : keywords_.end();
        if (it != keywords_.end()) {
            switch (it->second) {
                case kDup:
                    state_ = readReactionKeyword;
                    return;
                case kThirdBody:
                    if (l.rrType != Arrhenius && l.rrType != thirdBodyArrhenius)
                        fatal(
                            std::string(
                                "Attempt to set reaction rate type to thirdBodyArrhenius when it is already set to ") +
                            kRateTypeNames[l.rrType] + line());
                    if (!l.pDependentSpecie.empty())
                        fatal("A non-pressure dependent third-body appears in the pressure dependent reaction" +
                              line());
                    l.rrType = thirdBodyArrhenius;
                    (l.onRhs ? l.rhsThirdBody : l.lhsThirdBody)++;
                    state_ = readReactionDelimiter;
                    return;
                case kMome:
                    fatal("Plasma momentum-transfer in reaction" + line() + "not yet supported");
                case kXsmi:
                    fatal("Collision cross-section in reaction" + line() + "not yet supported");
                case kEnd:
                    state_ = INITIAL;
                    addReaction(l);
                    resetReaction(l);
                    return;
                default:
                    fatal("keyword " + keyword + " should be followed by parameters" + line());
            }
        }
        l.currentSpecieName = keyword;
        const int i = specieIndex(keyword);
        if (i >= 0)
            appendSpecie(l, i);
        else
            state_ = readSpecieNamePlus;
    }

    void reactionKeywordSlash(const std::string& yy, Locals& l) {
        const std::string keyword = validWord(yy);
        auto it = l.reactionKeywords ? keywords_.find(keyword) : keywords_.end();
        if (it == keywords_.end()) {
            const int i = specieIndex(keyword);
            if (i < 0) fatal("unknown third-body specie " + keyword + line());
            l.thirdBodyIndex = i;
            state_ = readThirdBodyEfficiency;
            return;
        }
        auto needP = [&](const std::string& what) {
            if (l.pDependentSpecie.empty())
                fatal(what + " keyword given for a" +
                      (what == "LOW"
                           ? std::string(
                                 " unimolecular fall-off reaction which does not contain a pressure dependent specie")
                       : what == "HIGH" ? std::string(" chemically activated bimolecular reaction which does not "
                                                      "contain a pressure dependent specie")
                                        : std::string(" reaction which does not contain a pressure dependent specie")) +
                      line());
        };
        auto setRate = [&](RateType r) {
            if (l.rrType != Arrhenius)
                fatal(std::string("Attempt to set reaction rate type to ") + kRateTypeNames[r] +
                      " when it is already set to " + kRateTypeNames[l.rrType] + line());
            l.rrType = r;
        };
        switch (it->second) {
            case kLow:
                needP("LOW");
                if (l.rrType != Arrhenius)
                    fatal(std::string(
                              "Attempt to set reaction rate type to unimolecularFallOff when it is already set to ") +
                          kRateTypeNames[l.rrType] + line());
                l.rrType = unimolecularFallOff;
                if (l.fofType == unknownFallOffFunctionType) l.fofType = Lindemann;
                l.coeffsName = kRateTypeNames[l.rrType];
                break;
            case kHigh:
                needP("HIGH");
                if (l.rrType != Arrhenius)
                    fatal(std::string("Attempt to set reaction rate type to chemicallyActivatedBimolecular when it is "
                                      "already set to ") +
                          kRateTypeNames[l.rrType] + line());
                l.rrType = chemicallyActivatedBimolecular;
                if (l.fofType == unknownFallOffFunctionType) l.fofType = Lindemann;
                l.coeffsName = kRateTypeNames[l.rrType];
                break;
            case kTroe:
            case kSri: {
                const bool troe = it->second == kTroe;
                needP(troe ? "TROE" : "SRI");
                if (l.fofType != unknownFallOffFunctionType && l.fofType != Lindemann)
                    fatal(std::string("Attempt to set fall-off function type to ") + (troe ? "Troe" : "SRI") +
                          " when it is already set to " + kFallOffNames[l.fofType] + line());
                l.fofType = troe ? Troe : SRI;
                l.coeffsName = kFallOffNames[l.fofType];
                break;
            }
            case kLT:
                if (!l.pDependentSpecie.empty())
                    fatal("Landau-Teller reaction rate cannot be used for the pressure-dependent reaction" + line());
                setRate(LandauTeller);
                l.coeffsName = kRateTypeNames[l.rrType];
                break;
            case kRLT:
                if (!l.pDependentSpecie.empty())
                    fatal(
                        "Non-equilibrium Landau-Teller reaction rate cannot be used for the pressure-dependent "
                        "reaction" +
                        line());
                if (l.rType != nonEquilibriumReversible)
                    fatal(
                        "Reverse reaction Arrhenius coefficients not given for reverse LandauTeller reaction. Please "
                        "reorder 'REV' keyword to preceed 'RLT'" +
                        line());
                l.rrType = LandauTeller;
                l.coeffsName = std::string(kReactionTypeNames[l.rType]) + kRateTypeNames[l.rrType];
                break;
            case kJan:
                setRate(Janev);
                l.coeffsName = kRateTypeNames[l.rrType];
                break;
            case kFit1:
                setRate(powerSeries);
                l.coeffsName = kRateTypeNames[l.rrType];
                break;
            case kHv:
                fatal("Radiation activated reaction" + line() + "not yet supported");
            case kExci:
                fatal("Energy loss in reaction" + line() + "not yet supported");
            case kRev:
                l.rType = nonEquilibriumReversible;
                l.coeffsName = kReactionTypeNames[l.rType];
                break;
            case kFord:
                l.onRhs = false;
                state_ = readReactionOrderSpecie;
                return;
            case kRord:
                l.onRhs = true;
                state_ = readReactionOrderSpecie;
                return;
            case kUnits:
                state_ = readReactionUnit;
                return;
            default:
                fatal("unknown reaction keyword " + keyword + line());
        }
        state_ = readReactionCoeffs;
    }

    double molecularWeight(const Composition& comp) const {
        double w = 0;
        for (const auto& [e, n] : comp) {
            auto iso = isotopeWeights_.find(e);
            if (iso != isotopeWeights_.end()) {
                w += n * iso->second;
                continue;
            }
            auto a = atomicWeights().find(e);
            if (a == atomicWeights().end()) fatal("Unknown element " + e + prevLine());
            w += n * a->second;
        }
        return w;
    }

    // ---- reactions -------------------------------------------------------

    struct Rate {
        std::string type;
        std::string text;  // written at the given indent by write()
    };

    std::string arrheniusText(int in, double A, double beta, double Ta) const {
        return entry(in, "A", num(A)) + entry(in, "beta", num(beta)) + entry(in, "Ta", num(Ta));
    }
    std::string efficienciesText(int in, const std::vector<double>& eff) const {
        std::string s = kw(in, "coeffs");
        const std::size_t n = speciesTable_.size();
        if (n <= 1) {
            s += std::to_string(n) + "(";
            for (std::size_t i = 0; i < n; ++i) s += "(" + speciesTable_[i] + " " + num(eff[i]) + ")";
            return s + ");\n";
        }
        s += "\n" + std::to_string(n) + "\n(\n";
        for (std::size_t i = 0; i < n; ++i) s += "(" + speciesTable_[i] + " " + num(eff[i]) + ")\n";
        return s + ")\n;\n";
    }
    static std::string fixedList(const std::vector<double>& v) {
        std::string s = "(";
        for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + num(v[i]);
        return s + ")";
    }

    const std::vector<double>& coeffs(const Locals& l, const std::string& name) const {
        auto it = l.coeffsTable.find(name);
        if (it == l.coeffsTable.end())
            fatal("key " + name + " not found in table of reaction coefficients" + prevLine());
        return it->second;
    }
    void checkCoeffs(const std::vector<double>& c, const std::string& what, std::size_t n) const {
        if (c.size() != n)
            fatal("Wrong number of coefficients for the " + what + " rate expression" + prevLine() + ", should be " +
                  std::to_string(n) + " but " + std::to_string(c.size()) + " supplied.");
    }

    // Rate type name and the entries it writes at indent `in`.
    Rate pressureDependent(const Locals& l, bool fallOff, const std::vector<double>& k0,
                           const std::vector<double>& kInf, double A0, double AInf, double RR, int in) const {
        checkCoeffs(k0, "k0", 3);
        checkCoeffs(kInf, "kInf", 3);
        std::string fName, fText;
        const int fin = fallOff ? in + 4 : in;
        switch (l.fofType) {
            case Lindemann:
                fName = "Lindemann";
                break;
            case Troe: {
                std::vector<double> c = coeffs(l, "Troe");
                if (c.size() != 4 && c.size() != 3)
                    fatal("Wrong number of coefficients for Troe rate expression" + prevLine() +
                          ", should be 3 or 4 but " + std::to_string(c.size()) + " supplied.");
                if (c.size() == 3) c.push_back(1e15);  // GREAT
                fName = "Troe";
                fText = entry(fin, "alpha", num(c[0])) + entry(fin, "Tsss", num(c[1])) + entry(fin, "Ts", num(c[2])) +
                        entry(fin, "Tss", num(c[3]));
                break;
            }
            case SRI: {
                std::vector<double> c = coeffs(l, "SRI");
                if (c.size() != 5 && c.size() != 3)
                    fatal("Wrong number of coefficients for SRI rate expression" + prevLine() +
                          ", should be 3 or 5 but " + std::to_string(c.size()) + " supplied.");
                if (c.size() == 3) c.push_back(1.0), c.push_back(0.0);
                fName = "SRI";
                fText = entry(fin, "a", num(c[0])) + entry(fin, "b", num(c[1])) + entry(fin, "c", num(c[2])) +
                        entry(fin, "d", num(c[3])) + entry(fin, "e", num(c[4]));
                break;
            }
            default:
                fatal(std::string("Fall-off function type ") + kFallOffNames[l.fofType] + prevLine() +
                      " not implemented");
        }
        Rate r;
        if (fallOff) {
            r.type = "Arrhenius" + fName + "FallOff";
            r.text = begin(in, "k0") + arrheniusText(in + 4, A0 * k0[0], k0[1], k0[2] / RR) + end(in) +
                     begin(in, "kInf") + arrheniusText(in + 4, AInf * kInf[0], kInf[1], kInf[2] / RR) + end(in) +
                     begin(in, "F") + fText + end(in) + begin(in, "thirdBodyEfficiencies") +
                     efficienciesText(in + 4, l.efficiencies) + end(in);
        } else {
            r.type = "Arrhenius" + fName + "ChemicallyActivated";
            r.text = arrheniusText(in, A0 * k0[0], k0[1], k0[2] / RR) +
                     arrheniusText(in, AInf * kInf[0], kInf[1], kInf[2] / RR) + fText +
                     efficienciesText(in, l.efficiencies);
        }
        return r;
    }

    void addReaction(Locals& l) {
        const auto& lhs = l.lhs;
        const auto& rhs = l.rhs;
        const double RR = l.RRreaction;
        std::vector<double> nAtoms(elementNames_.size(), 0.0);
        auto atoms = [&](const std::vector<SpecieCoeff>& side, double sign) {
            for (const SpecieCoeff& c : side) {
                const std::string& sp = speciesTable_.at(static_cast<std::size_t>(c.index));
                auto comp = composition_.find(sp);
                if (comp == composition_.end()) fatal("specie " + sp + " has no thermodynamic data (composition)");
                for (const auto& [e, n] : comp->second) {
                    auto ei = elementIndices_.find(e);
                    if (ei == elementIndices_.end())
                        fatal("element " + e + " of specie " + sp + " not in the ELEMENTS list");
                    nAtoms[static_cast<std::size_t>(ei->second)] += sign * c.stoich * n;
                }
            }
        };
        atoms(lhs, 1);
        atoms(rhs, -1);

        const double concFactor = 0.001;
        double sumExp = 0;
        for (const SpecieCoeff& c : lhs) sumExp += c.exponent;
        const double Afactor = std::pow(concFactor, sumExp - 1.0);
        double AfactorRev = Afactor;
        if (l.rType == nonEquilibriumReversible) {
            sumExp = 0;
            for (const SpecieCoeff& c : rhs) sumExp += c.exponent;
            AfactorRev = std::pow(concFactor, sumExp - 1.0);
        }

        const auto& ac = l.arrhenius;
        const int in = 8;
        auto simple = [&](const std::string& rateType, const std::string& text) {
            if (l.rType == irreversible || l.rType == reversible) {
                write(l, kReactionTypeNames[l.rType] + rateType + "Reaction", text);
                return;
            }
            if (l.rType < unknownReactionType)
                fatal(std::string("Reaction type ") + kReactionTypeNames[l.rType] + prevLine() +
                      " not handled by this function");
            fatal("Unknown reaction type " + std::to_string(static_cast<int>(l.rType)) + prevLine());
        };
        auto nonEq = [&](const std::string& rateType, const std::string& fwd, const std::string& rev) {
            write(l, "nonEquilibriumReversible" + rateType + "Reaction",
                  begin(in, "forward") + fwd + end(in) + begin(in, "reverse") + rev + end(in));
        };

        switch (l.rrType) {
            case Arrhenius:
                if (l.rType == nonEquilibriumReversible) {
                    const auto& rev = coeffs(l, "nonEquilibriumReversible");
                    checkCoeffs(rev, "reverse Arrhenius", 3);
                    nonEq("Arrhenius", arrheniusText(in + 4, Afactor * ac[0], ac[1], ac[2] / RR),
                          arrheniusText(in + 4, AfactorRev * rev[0], rev[1], rev[2] / RR));
                } else {
                    simple("Arrhenius", arrheniusText(in, Afactor * ac[0], ac[1], ac[2] / RR));
                }
                break;
            case thirdBodyArrhenius:
                if (l.rType == nonEquilibriumReversible) {
                    const auto& rev = coeffs(l, "nonEquilibriumReversible");
                    checkCoeffs(rev, "reverse Arrhenius", 3);
                    nonEq("thirdBodyArrhenius",
                          arrheniusText(in + 4, Afactor * concFactor * ac[0], ac[1], ac[2] / RR) +
                              efficienciesText(in + 4, l.efficiencies),
                          arrheniusText(in + 4, AfactorRev * concFactor * rev[0], rev[1], rev[2] / RR) +
                              efficienciesText(in + 4, l.efficiencies));
                } else {
                    simple("thirdBodyArrhenius", arrheniusText(in, Afactor * concFactor * ac[0], ac[1], ac[2] / RR) +
                                                     efficienciesText(in, l.efficiencies));
                }
                break;
            case unimolecularFallOff: {
                const std::vector<double> kInf(ac.begin(), ac.end());
                const Rate r = pressureDependent(l, true, coeffs(l, "unimolecularFallOff"), kInf, concFactor * Afactor,
                                                 Afactor, RR, in);
                simple(r.type, r.text);
                break;
            }
            case chemicallyActivatedBimolecular: {
                const std::vector<double> k0(ac.begin(), ac.end());
                const Rate r = pressureDependent(l, false, k0, coeffs(l, "chemicallyActivatedBimolecular"), Afactor,
                                                 Afactor / concFactor, RR, in);
                simple(r.type, r.text);
                break;
            }
            case LandauTeller: {
                const auto& lt = coeffs(l, "LandauTeller");
                checkCoeffs(lt, "Landau-Teller", 2);
                auto text = [&](int i, double A, double beta, double Ta, double B, double C) {
                    return arrheniusText(i, A, beta, Ta) + entry(i, "B", num(B)) + entry(i, "C", num(C));
                };
                if (l.rType == nonEquilibriumReversible) {
                    const auto& rev = coeffs(l, "nonEquilibriumReversible");
                    checkCoeffs(rev, "reverse Arrhenius", 3);
                    const auto& rlt = coeffs(l, "nonEquilibriumReversibleLandauTeller");
                    if (rlt.size() < 2)
                        io::refuse(kTool, "reverse Landau-Teller coefficients" + prevLine() +
                                              " are fewer than 2 (OpenFOAM reads past them)");
                    nonEq("LandauTeller", text(in + 4, Afactor * ac[0], ac[1], ac[2] / RR, lt[0], lt[1]),
                          text(in + 4, AfactorRev * rev[0], rev[1], rev[2] / RR, rlt[0], rlt[1]));
                } else {
                    simple("LandauTeller", text(in, Afactor * ac[0], ac[1], ac[2] / RR, lt[0], lt[1]));
                }
                break;
            }
            case Janev: {
                const auto& b = coeffs(l, "Janev");
                checkCoeffs(b, "Janev", 9);
                const std::string ind(static_cast<std::size_t>(in), ' ');
                simple("Janev", kw(in, "A") + num(Afactor * ac[0]) + "\n" + kw(in, "beta") + num(ac[1]) + "\n" +
                                    kw(in, "Ta") + num(ac[2] / RR) + "\n" + kw(in, "b") + fixedList(b) + "\n");
                break;
            }
            case powerSeries: {
                const auto& c = coeffs(l, "powerSeries");
                checkCoeffs(c, "power-series", 4);
                simple("powerSeries",
                       arrheniusText(in, Afactor * ac[0], ac[1], ac[2] / RR) + entry(in, "coeffs", fixedList(c)));
                break;
            }
            default:
                fatal("Internal error" + prevLine() + ": reaction rate type has not been set");
        }

        for (std::size_t i = 0; i < nAtoms.size(); ++i)
            if (std::abs(nAtoms[i]) > imbalanceTol_)
                fatal("Elemental imbalance of " + num(std::abs(nAtoms[i])) + " in " + elementNames_[i] +
                      " in reaction " + reactionStr(lhs, rhs) + prevLine());

        l.lhs.clear();
        l.rhs.clear();
        l.coeffsTable.clear();
    }

    std::string side(const std::vector<SpecieCoeff>& s) const {
        std::string out;
        for (std::size_t i = 0; i < s.size(); ++i) {
            if (i) out += " + ";
            if (std::abs(s[i].stoich - 1) > 1e-15) out += num(s[i].stoich);
            out += speciesTable_.at(static_cast<std::size_t>(s[i].index));
            if (std::abs(s[i].exponent - s[i].stoich) > 1e-15) out += "^" + num(s[i].exponent);
        }
        return out;
    }
    std::string reactionStr(const std::vector<SpecieCoeff>& lhs, const std::vector<SpecieCoeff>& rhs) const {
        return side(lhs) + " = " + side(rhs);
    }

    void write(const Locals& l, const std::string& type, const std::string& rateText) {
        // The Reaction constructor builds the thermo of the first specie and
        // of both sides: every specie involved needs thermodynamic data.
        auto need = [&](const std::string& sp) {
            if (!thermo_.count(sp)) fatal("key " + sp + " not found in table of thermodynamic data");
        };
        if (speciesTable_.empty()) fatal("no species");
        need(speciesTable_[0]);
        for (const auto& c : l.lhs) need(speciesTable_.at(static_cast<std::size_t>(c.index)));
        for (const auto& c : l.rhs) need(speciesTable_.at(static_cast<std::size_t>(c.index)));
        if (l.rhs.empty()) fatal("reaction" + prevLine() + " has no products");
        const std::string name = "un-named-reaction-" + std::to_string(nReactions_++);
        // OpenFOAM 13's reaction type names drop v1912's "Reaction" suffix
        // and capitalise the rate type (reversibleThirdBodyArrhenius).
        std::string t = type;
        if (foundation_) {
            if (t.size() > 8 && t.compare(t.size() - 8, 8, "Reaction") == 0) t.resize(t.size() - 8);
            for (const char* pre : {"nonEquilibriumReversible", "irreversible", "reversible"}) {
                const std::size_t n = std::char_traits<char>::length(pre);
                if (t.size() > n && t.compare(0, n, pre) == 0) {
                    t[n] = static_cast<char>(std::toupper(static_cast<unsigned char>(t[n])));
                    break;
                }
            }
        }
        reactions_ += begin(4, name) + entry(8, "type", t) +
                      entry(8, "reaction", "\"" + reactionStr(l.lhs, l.rhs) + "\"") + rateText + end(4);
    }

public:
    // OpenFOAM 13 output; its reactions' default temperature range is the
    // last thermo record's (max of Tlow, min of Thigh) at each thermo END.
    bool foundation_ = false;
    double TlowDefault_ = 0, ThighDefault_ = 1e15;

private:
    const io::Dictionary& transport_;
    bool newFormat_;
    double imbalanceTol_;
    int state_ = INITIAL;
    int lineNo_ = 1;
    std::map<std::string, Keyword> keywords_;
    std::map<std::string, int> elementIndices_;
    std::vector<std::string> elementNames_;
    std::map<std::string, double> isotopeWeights_;
    std::vector<std::string> specieNames_;
    std::map<std::string, int> specieIndices_;
    std::vector<std::string> speciesTable_;
    std::map<std::string, Composition> composition_;
    std::map<std::string, Thermo> thermo_;
    FoamHashOrder thermoOrder_;
    std::string reactions_;
    int nReactions_ = 0;
};

// A list of words as OpenFOAM writes it (on one line up to 10 entries).
std::string wordList(const std::vector<std::string>& w) {
    std::string s = std::to_string(w.size());
    if (w.size() <= 10) {
        s += "(";
        for (std::size_t i = 0; i < w.size(); ++i) s += (i ? " " : "") + w[i];
        return s + ")";
    }
    s = "\n" + s + "\n(\n";
    for (const std::string& x : w) s += x + "\n";
    return s + ")\n";
}

// A number as the re-read thermo dictionary writes it again: integers are
// read back as labels (so -0 becomes 0).
std::string reread(double v) {
    std::string s = num(v);
    if (s == "-0") s = "0";
    return s;
}

std::string readFile(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) fatal("file " + path + " not found");
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

}  // namespace

ChemkinConversion convertChemkin(const std::string& chemkinFile, const std::string& thermoFile,
                                 const std::string& transportFile, bool newFormat, double imbalanceTolerance,
                                 bool exact, bool foundation) {
    struct Precision {
        explicit Precision(int p) { tPrecision = p; }
        ~Precision() { tPrecision = 10; }
    } precision(exact ? 17 : 10);
    io::ParseOptions po;
    const io::Dictionary transport = io::readDictionary(transportFile, po);
    Reader reader(transport, newFormat, imbalanceTolerance);
    reader.foundation_ = foundation;
    if (!thermoFile.empty()) {
        reader.scan(readFile(thermoFile), false);
        reader.resetLine();
    }
    reader.scan(readFile(chemkinFile), true);

    std::string reactions, thermo;
    if (foundation) {
        // OpenFOAM 13: the species list heads the thermo file (as a token
        // stream), the reactions file has only the reactions and the
        // default temperature range.
        reactions = "reactions\n{\n" + reader.reactionsText() + "}\n" + entry(0, "Tlow", reread(reader.TlowDefault_)) +
                    entry(0, "Thigh", reread(reader.ThighDefault_)) + "\n";
        thermo = "species         " + std::to_string(reader.species().size()) + " (";
        for (const std::string& n : reader.species()) thermo += " " + n;
        thermo += " );\n\n";
    } else {
        reactions = "elements        " + wordList(reader.elementNames()) + ";\n\n";
        reactions += "species         " + wordList(reader.species()) + ";\n\n";
        reactions += "reactions\n{\n" + reader.reactionsText() + "}\n";
    }

    const auto keys = reader.thermoOrder().keys();
    for (std::size_t k = 0; k < keys.size(); ++k) {
        const std::string& name = keys[k];
        const Thermo& t = reader.thermo().at(name);
        const double R = thermo::universalGasConstant() / t.W;
        auto coeffs = [&](const std::array<double, 7>& c) {
            std::string s = "(";
            for (double x : c) s += " " + (exact ? num(x) : reread(x / R));
            return s + " )";
        };
        if (k) thermo += "\n";
        thermo += name + "\n{\n";
        thermo += "    specie\n    {\n" + entry(8, "molWeight", reread(t.W)) + "    }\n";
        thermo += "    thermodynamics\n    {\n" + entry(8, "Tlow", reread(t.Tlow)) +
                  entry(8, "Thigh", reread(t.Thigh)) + entry(8, "Tcommon", reread(t.Tcommon)) +
                  entry(8, "highCpCoeffs", coeffs(exact ? t.rawHigh : t.high)) +
                  entry(8, "lowCpCoeffs", coeffs(exact ? t.rawLow : t.low)) + "    }\n";
        thermo += "    transport\n    {\n" + entry(8, "As", reread(t.As)) + entry(8, "Ts", reread(t.Ts)) + "    }\n";
        thermo += "    elements\n    {\n";
        std::set<std::string> seen;
        auto comp = reader.composition().find(name);
        if (comp != reader.composition().end())
            for (const auto& [e, n] : comp->second) {
                if (!seen.insert(e).second) {
                    std::cerr << "Warning: attempt to add entry " << e << " which already exists (specie " << name
                              << ")\n";
                    continue;
                }
                thermo += entry(8, e, std::to_string(n));
            }
        thermo += "    }\n}\n";
    }

    return {reactions, thermo};
}

int runChemkinToFoam(const std::vector<std::string>& argv) {
    try {
        std::vector<std::string> files;
        bool newFormat = false;
        for (const std::string& s : argv) {
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela chemkinToFoam [-newFormat] <CHEMKINFile> <CHEMKINThermodynamicsFile>\n"
                             "       <CHEMKINTransport> <FOAMChemistryFile> <FOAMThermodynamicsFile>\n"
                             "Convert CHEMKIN III thermodynamics and reaction data files into OpenFOAM format,\n"
                             "as OpenFOAM's chemkinToFoam does.\n";
                return 0;
            }
            if (s == "-newFormat")
                newFormat = true;
            else if (!s.empty() && s[0] == '-')
                io::refuse(kTool, s + " is not supported");
            else
                files.push_back(s);
        }
        if (files.size() != 5) fatal("Wrong number of arguments, expected 5 found " + std::to_string(files.size()));

        // OpenFOAM 13's chemkinToFoam takes no case options and writes its
        // own layout: recognised from the case it is run in (a controlDict
        // that selects foamRun/foamMultiRun or a solver module).
        bool foundation = false;
        try {
            // (OpenFOAM 13 tutorials may ship only controlDict.orig.)
            const std::string cdf =
                io::fileExists("system/controlDict") ? "system/controlDict" : "system/controlDict.orig";
            if (io::fileExists(cdf)) {
                const io::Dictionary cd = io::readDictionary(cdf);
                const std::string app = cd.getOrDefault<std::string>("application", "");
                foundation = app == "foamRun" || app == "foamMultiRun" ||
                             (app.empty() && (cd.found("solver") || cd.found("regionSolvers")));
            }
        } catch (const std::exception&) {
        }
        const ChemkinConversion out =
            convertChemkin(files[0], files[1], files[2], newFormat, std::sqrt(1.0e-15), false, foundation);
        std::ofstream(files[3], std::ios::binary) << out.reactions;
        std::ofstream(files[4], std::ios::binary) << out.thermo;
        std::cout << "End\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela chemkinToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
