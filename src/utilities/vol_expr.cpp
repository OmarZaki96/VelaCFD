// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Volume-field expressions as OpenFOAM v1912's volumeExpr parser evaluates
// them. Every operation acts on the cell values and on each patch's values
// (as GeometricField operations do); reductions (min(a), sum(a), ...) use
// the cell values only and assign the result to every cell and, for
// scalars, to every patch face. Literals,
// pi(), time() ... are fields with that value on every cell and patch face;
// variables are fields with their cell values and zero patch values;
// pos() is the cell centres with the face centres on the patches, and the
// latter are shared with the mesh (see VolContext::faceCentres).
//
// Refused: tensor types, surface and point fields, sets and zones, rand(),
// weightAverage/weightSum, logical variables and remote variables.
#include "vol_expr.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "vela/core/distributed.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/token.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities::expr {

namespace {

// Reductions over every process of a decomposed run, as OpenFOAM's gSum,
// gMin and gMax (and returnReduce of the counts): sum/average/min/max,
// weightAverage/weightSum and remote variables reduce globally. No-ops in
// serial runs. Every process evaluates the expression, also with no faces.
void globalSum(double* v, int n) {
    if (!dist::active()) return;
    std::vector<scalar> b(static_cast<std::size_t>(n));
    for (int k = 0; k < n; ++k) b[static_cast<std::size_t>(k)] = static_cast<scalar>(v[k]);
    dist::sumHook()(b.data(), n);
    for (int k = 0; k < n; ++k) v[k] = static_cast<double>(b[static_cast<std::size_t>(k)]);
}

void globalMinMax(double* v, int n, bool min) {
    if (!dist::active() || !dist::gatherHook()) return;
    std::vector<scalar> b(v, v + n);
    const std::vector<scalar> all = dist::gatherHook()(b, nullptr);
    for (std::size_t j = 0; j + static_cast<std::size_t>(n) <= all.size(); j += static_cast<std::size_t>(n))
        for (int k = 0; k < n; ++k) {
            const double x = static_cast<double>(all[j + static_cast<std::size_t>(k)]);
            v[k] = min ? std::min(v[k], x) : std::max(v[k], x);
        }
}

}  // namespace

namespace {

constexpr double kVSmall = 1e-300;

std::string trim(const std::string& s) {
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

// stringOps::inplaceRemoveComments, quotes not considered: a // comment
// is removed up to its newline together with the blanks before it on that
// line (blanks are turned into newlines while backtracking), a /* */
// comment is removed entirely.
void removeComments(std::string& s) {
    const std::size_t len = s.size();
    if (len < 2) return;
    std::size_t n = 0;  // write position
    for (std::size_t i = 0; i < len; ++i) {
        char c = s[i];
        s[n++] = c;
        if (c != '/') continue;
        if (++i == len) break;
        c = s[i];
        if (c == '/') {
            s[--n] = '\n';
            while (n && std::isspace(static_cast<unsigned char>(s[n - 1]))) {
                if (s[--n] == '\n') break;
                s[n] = '\n';
            }
            i = s.find('\n', i + 1);
            if (i == std::string::npos) break;
            ++n;
        } else if (c == '*') {
            --n;
            i = s.find("*/", i + 1);
            if (i == std::string::npos) break;
            ++i;
        } else {
            s[n++] = c;
        }
    }
    s.erase(n);
}

const io::Entry* findScoped(const io::Dictionary& dict, const std::string& name) {
    // Literal, recursive: "a.b" is entry b of sub-dictionary a.
    const io::Dictionary* d = &dict;
    std::size_t pos = 0;
    for (;;) {
        const std::size_t dot = name.find('.', pos);
        const std::string part = name.substr(pos, dot == std::string::npos ? std::string::npos : dot - pos);
        const io::Entry* e = d->findEntry(part, pos == 0, false);
        if (!e) return nullptr;
        if (dot == std::string::npos) return e;
        if (!e->isDict()) return nullptr;
        d = &e->dict();
        pos = dot + 1;
    }
}

std::string numberText(double v, int precision) {
    std::string s;
    io::appendScalar(s, v, precision);
    return s;
}

// ITstream::toString: tokens separated by spaces, numbers at the IOstream
// precision. `fixed`: stringOps' $name expansion, which writes floating
// point numbers in fixed notation with `precision` decimals.
std::string streamText(const io::TokenList& t, int precision, bool fixed = false) {
    std::string out;
    for (const io::Token& tok : t) {
        if (!out.empty()) out += ' ';
        if (fixed && tok.type == io::Token::Type::Scalar) {
            char buf[512];
            std::snprintf(buf, sizeof buf, "%.*f", precision, tok.scalarValue);
            out += buf;
        } else {
            out += tok.isNumber() ? numberText(tok.number(), precision) : tok.toString();
        }
    }
    return out;
}

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

}  // namespace

std::string expandExpression(std::string s, const io::Dictionary& dict, const io::Dictionary* parent, int precision,
                             const char* tool) {
    removeComments(s);
    auto lookup = [&](const std::string& name) {
        const io::Entry* e = findScoped(dict, name);
        if (!e && parent) e = findScoped(*parent, name);
        if (!e) fatal(dict.path() + ": No dictionary entry " + name);
        if (e->isDict()) fatal(dict.path() + ": Found dictionary " + name + " instead of entry");
        return e;
    };
    // Step 1: $[name] and $[(type) name].
    for (std::size_t b = 0; (b = s.find('$', b)) != std::string::npos && b + 1 < s.size();) {
        if (b && s[b - 1] == '\\') {
            ++b;
            continue;
        }
        if (s[b + 1] != '[') {
            ++b;
            continue;
        }
        const std::size_t end = s.find(']', b);
        if (end == std::string::npos) fatal("No correct terminating ']' found in " + s);
        std::string cast, name;
        if (b + 2 < s.size() && s[b + 2] == '(') {
            const std::size_t r = s.find(')', b + 2);
            if (r == std::string::npos || r > end) fatal("No closing ')' found in " + s.substr(b, end - b));
            cast = s.substr(b + 3, r - b - 3);
            name = s.substr(r + 1, end - r - 1);
        } else {
            name = s.substr(b + 2, end - b - 2);
        }
        name = trim(name);
        if (name.find('$') != std::string::npos) io::refuse(tool, "$ inside $[...] (" + name + ")");
        const io::Entry* e = lookup(name);
        const io::TokenList& t = e->stream();
        std::string value;
        if (cast.empty()) {
            if (t.size() == 1 && (t[0].isWord() || t[0].isString() || t[0].type == io::Token::Type::Verbatim))
                value = t[0].text;
            else
                value = streamText(t, precision);
        } else if (cast == "vector") {
            std::vector<double> v;
            for (const io::Token& tok : t)
                if (tok.isNumber()) v.push_back(tok.number());
            if (v.size() != 3) fatal(dict.path() + ": " + name + " is not a vector");
            value = "vector(" + numberText(v[0], precision) + "," + numberText(v[1], precision) + "," +
                    numberText(v[2], precision) + ")";
        } else if (cast == "scalar" || cast == "label" || cast == "word" || cast == "direct") {
            if (t.size() == 1 && (t[0].isWord() || t[0].isString()))
                value = t[0].text;
            else
                value = streamText(t, precision);
        } else {
            io::refuse(tool, "$[(" + cast + ") ...] expansion");
        }
        s.replace(b, end - b + 1, value);
        b += value.size();
    }
    // Step 2: $name and ${name}.
    for (std::size_t b = 0; (b = s.find('$', b)) != std::string::npos && b + 1 < s.size();) {
        if (b && s[b - 1] == '\\') {
            ++b;
            continue;
        }
        std::string name;
        std::size_t end;
        if (s[b + 1] == '{') {
            if (b + 2 < s.size() && s[b + 2] == '{') io::refuse(tool, "${{ ... }} in an expression");
            end = s.find('}', b);
            if (end == std::string::npos) fatal("Unterminated ${ in " + s);
            name = s.substr(b + 2, end - b - 2);
            ++end;
        } else {
            end = b + 1;
            while (end < s.size() && (std::isalnum(static_cast<unsigned char>(s[end])) || s[end] == '_' ||
                                      s[end] == '.' || s[end] == ':'))
                ++end;
            name = s.substr(b + 1, end - b - 1);
        }
        if (name.empty()) {
            ++b;
            continue;
        }
        const io::Entry* e = findScoped(dict, name);
        if (!e && parent) e = findScoped(*parent, name);
        if (!e || e->isDict()) io::refuse(tool, "$" + name + " that is not an entry of the expression dictionary");
        const io::TokenList& t = e->stream();
        const std::string value =
            t.size() == 1 && (t[0].isWord() || t[0].isString()) ? t[0].text : streamText(t, precision, true);
        s.replace(b, end - b, value);
        b += value.size();
    }
    return s;
}

std::vector<std::string> variableStrings(const io::Dictionary& dict, const io::Dictionary* parent, int precision,
                                         const char* tool) {
    std::vector<std::string> out;
    const io::Entry* e = dict.findEntry("variables", true, false);
    if (!e) return out;
    if (e->isDict()) fatal(dict.path() + ": Entry 'variables' not a string or list of strings");
    const io::TokenList& t = e->stream();
    std::vector<std::string> items;
    std::size_t i = 0;
    if (!t.empty() && t[0].isLabel()) ++i;
    if (i < t.size() && t[i].isPunct('(')) {
        for (++i; i < t.size() && !t[i].isPunct(')'); ++i) {
            if (!(t[i].isString() || t[i].type == io::Token::Type::Verbatim))
                fatal(dict.path() + ": variables: expected a string, found '" + t[i].toString() + "'");
            items.push_back(t[i].text);
        }
    } else if (t.size() == 1 && (t[0].isString() || t[0].type == io::Token::Type::Verbatim)) {
        items.push_back(t[0].text);
    } else {
        fatal(dict.path() + ": Entry 'variables' not a string or list of strings");
    }
    for (const std::string& item : items) {
        std::size_t pos = 0;
        while (pos <= item.size()) {
            std::size_t semi = item.find(';', pos);
            if (semi == std::string::npos) semi = item.size();
            const std::string v = trim(item.substr(pos, semi - pos));
            pos = semi + 1;
            if (v.empty()) continue;
            if (v[0] == '#') io::refuse(tool, "#name references in variables");
            out.push_back(expandExpression(v, dict, parent, precision, tool));
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// Scanner and parser
// ---------------------------------------------------------------------------

namespace {

enum class Tok { number, ident, method, op, keyword, end };

struct Token {
    Tok type = Tok::end;
    std::string text;  // op / keyword / ident / method name
    double value = 0;
    bool quoted = false;
};

const char* const kKeywords[] = {"pi",     "degToRad",      "radToDeg",
                                 "exp",    "log",           "log10",
                                 "pow",    "sqr",           "sqrt",
                                 "cbrt",   "sin",           "cos",
                                 "tan",    "asin",          "acos",
                                 "atan",   "atan2",         "sinh",
                                 "cosh",   "tanh",          "mag",
                                 "magSqr", "pos",           "neg",
                                 "pos0",   "neg0",          "sign",
                                 "min",    "max",           "average",
                                 "sum",    "weightAverage", "weightSum",
                                 "rand",   "bool",          "vector",
                                 "tensor", "symmTensor",    "sphericalTensor",
                                 "Zero",   "true",          "false",
                                 "time"};

const char* const kFuncIdents[] = {"floor",      "ceil",        "round", "hypot", "point", "face", "cellToPoint",
                                   "cellToFace", "pointToCell", "area",  "vol",   "fpos",  "pts"};
const char* const kPatchFuncIdents[] = {"floor", "ceil",        "round",       "hypot", "point",
                                        "face",  "faceToPoint", "pointToFace", "area",  "pts"};
const char* const kLookBehind[] = {"cellSet", "faceSet", "pointSet", "cellZone", "faceZone", "pointZone"};
const char* const kMethods[] = {"x", "y", "z", "xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz", "ii", "diag", "T"};

template <std::size_t N>
bool inList(const char* const (&list)[N], const std::string& s) {
    for (const char* k : list)
        if (s == k) return true;
    return false;
}

bool isAlpha(char c) { return std::isalpha(static_cast<unsigned char>(c)) != 0; }
bool isDigit(char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; }
bool isAlnum(char c) { return std::isalnum(static_cast<unsigned char>(c)) != 0; }

// Longest-match scanner (the Ragel rules of volumeExprScanner.rl).
std::vector<Token> scan(const std::string& s) {
    std::vector<Token> out;
    std::size_t p = 0;
    auto numberLength = [&](std::size_t i) -> std::size_t {
        // ((digit+ | digit* '.' digit+ | digit+ '.'?) ([Ee][-+]?digit+)?)
        std::size_t j = i, best = 0;
        while (j < s.size() && isDigit(s[j])) ++j;
        const std::size_t intEnd = j;
        if (intEnd > i) best = intEnd;
        if (j < s.size() && s[j] == '.') {
            std::size_t k = j + 1;
            while (k < s.size() && isDigit(s[k])) ++k;
            if (k > j + 1)
                best = k;
            else if (intEnd > i)
                best = j + 1;
        }
        if (best > i && best < s.size() && (s[best] == 'e' || s[best] == 'E')) {
            std::size_t k = best + 1;
            if (k < s.size() && (s[k] == '-' || s[k] == '+')) ++k;
            const std::size_t d = k;
            while (k < s.size() && isDigit(s[k])) ++k;
            if (k > d) best = k;
        }
        return best > i ? best - i : 0;
    };
    while (p < s.size()) {
        const char c = s[p];
        if (std::isspace(static_cast<unsigned char>(c))) {
            ++p;
            continue;
        }
        Token t;
        if (const std::size_t n = numberLength(p)) {
            t.type = Tok::number;
            t.text = s.substr(p, n);
            char* endp = nullptr;
            t.value = std::strtod(t.text.c_str(), &endp);
            if (!endp || *endp) fatal("Error parsing number: " + t.text);
            p += n;
            out.push_back(t);
            continue;
        }
        if (c == '.' && p + 1 < s.size() && isAlpha(s[p + 1])) {
            std::size_t j = p + 1;
            while (j < s.size() && isAlpha(s[j])) ++j;
            t.type = Tok::method;
            t.text = s.substr(p + 1, j - p - 1);
            p = j;
            out.push_back(t);
            continue;
        }
        if (isAlpha(c) || c == '_') {
            std::size_t j = p + 1;
            while (j < s.size() && (isAlnum(s[j]) || s[j] == '.' || s[j] == '_')) ++j;
            std::string w = s.substr(p, j - p);
            if (w == "fn" && j < s.size() && s[j] == ':') {
                // fn:<name> (v2412 Function1 calls)
                std::size_t k = j + 1;
                while (k < s.size() && (isAlnum(s[k]) || s[k] == '_')) ++k;
                if (k == j + 1) fatal("Syntax error at " + s.substr(p));
                t.type = Tok::ident;
                t.text = s.substr(p, k - p);
                p = k;
                out.push_back(t);
                continue;
            }
            if (w == "tensor" && s.compare(j, 3, "::I") == 0) {
                t.type = Tok::keyword;
                t.text = "tensor::I";
                p = j + 3;
            } else {
                t.type = inList(kKeywords, w) ? Tok::keyword : Tok::ident;
                t.text = w;
                p = j;
            }
            out.push_back(t);
            continue;
        }
        if (c == '"' || c == '\'') {
            const std::size_t e = s.find(c, p + 1);
            if (e == std::string::npos || e == p + 1) fatal("Syntax error at " + s.substr(p));
            t.type = Tok::ident;
            t.text = s.substr(p + 1, e - p - 1);
            t.quoted = true;
            p = e + 1;
            out.push_back(t);
            continue;
        }
        static const char* const two[] = {"<=", ">=", "==", "!=", "&&", "||"};
        bool done = false;
        for (const char* o : two)
            if (s.compare(p, 2, o) == 0) {
                t.type = Tok::op;
                t.text = o;
                p += 2;
                done = true;
                break;
            }
        if (!done) {
            if (std::string("!%()*+-,./?:<>&^").find(c) == std::string::npos)
                fatal(std::string("Syntax error: unexpected '") + c + "'");
            t.type = Tok::op;
            t.text = std::string(1, c);
            ++p;
        }
        out.push_back(t);
    }
    out.push_back(Token{});
    return out;
}

}  // namespace

class Parser {
public:
    Parser(VolDriver& d, std::vector<Token> toks) : d_(d), t_(std::move(toks)) {
        const PolyMesh& m = *d_.ctx_.mesh;
        if (d_.ctx_.patch < 0)
            for (const Patch& p : m.patches) sizes_.push_back(p.type == "empty" ? 0 : static_cast<std::size_t>(p.size));
    }

    VolValue run() {
        VolValue v = ternary();
        if (peek().type != Tok::end) fatal("Syntax error near '" + peek().text + "'");
        return v;
    }

private:
    VolDriver& d_;
    std::vector<Token> t_;
    std::size_t p_ = 0;
    std::vector<std::size_t> sizes_;

    const Token& peek() const { return t_[p_]; }
    bool isOp(const char* o) const { return peek().type == Tok::op && peek().text == o; }
    bool acceptOp(const char* o) {
        if (!isOp(o)) return false;
        ++p_;
        return true;
    }
    void expectOp(const char* o) {
        if (!acceptOp(o)) fatal(std::string("Syntax error: expected '") + o + "' near '" + peek().text + "'");
    }
    bool patchMode() const { return d_.ctx_.patch >= 0; }
    const Patch& thePatch() const { return d_.ctx_.mesh->patches[static_cast<std::size_t>(d_.ctx_.patch)]; }
    // Values per cell (volume expressions) or per patch face.
    std::size_t nCells() const {
        if (!patchMode()) return static_cast<std::size_t>(d_.ctx_.mesh->nCells);
        return static_cast<std::size_t>(thePatch().size);  // polyPatch size, also for empty patches
    }
    bool pointMode() const { return patchMode() && d_.ctx_.patchPoints != nullptr; }
    std::size_t nPoints() const { return d_.ctx_.patchPoints ? d_.ctx_.patchPoints->size() : 0; }
    std::size_t nFor(bool point) const { return point ? nPoints() : nCells(); }
    // Face and point values never combine (OpenFOAM's grammar has no rule
    // for it: a syntax error).
    static void sameDomain(const VolValue& a, const VolValue& b, const std::string& what) {
        if (a.point != b.point) fatal("Syntax error: " + what + " of a face and a point field");
    }
    // The fvPatch geometry of an empty patch has no faces, so it does not
    // combine with the polyPatch-sized values.
    void refuseEmptyGeometry(const std::string& f) const {
        if (thePatch().type == "empty") io::refuse(tool(), f + "() on empty patch " + thePatch().name);
    }
    // The patch's first face in geom's numbering.
    std::size_t geomStart() const {
        const VolContext& c = d_.ctx_;
        return static_cast<std::size_t>(c.geomPatchStarts ? (*c.geomPatchStarts)[static_cast<std::size_t>(c.patch)]
                                                          : thePatch().start);
    }
    const Vec3& faceArea(std::size_t i) const {
        needGeometry();
        return d_.ctx_.geom->faceAreas[geomStart() + i];
    }
    // fvPatch::magSf: mag(Sf).
    double magSf(std::size_t i) const {
        const Vec3& a = faceArea(i);
        return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
    }
    const char* tool() const { return d_.ctx_.tool; }
    void needGeometry() const {
        if (!d_.ctx_.geom) io::refuse(tool(), "face geometry (pos(), area(), face()) in point-patch expressions here");
    }

    VolValue make(Kind k, double v0, double v1 = 0, double v2 = 0) const { return makeOn(false, k, v0, v1, v2); }
    VolValue makeOn(bool point, Kind k, double v0, double v1 = 0, double v2 = 0) const {
        VolValue r;
        r.kind = k;
        r.point = point;
        const int nc = r.nc();
        const double c[3] = {v0, v1, v2};
        const std::size_t n = nFor(point);
        r.cells.resize(n * nc);
        for (std::size_t i = 0; i < n; ++i)
            for (int k2 = 0; k2 < nc; ++k2) r.cells[i * nc + k2] = c[k2];
        r.patches.resize(sizes_.size());
        r.known.assign(sizes_.size(), 1);
        for (std::size_t p = 0; p < sizes_.size(); ++p) {
            r.patches[p].resize(sizes_[p] * nc);
            for (std::size_t i = 0; i < sizes_[p]; ++i)
                for (int k2 = 0; k2 < nc; ++k2) r.patches[p][i * nc + k2] = c[k2];
        }
        return r;
    }

    const std::vector<double>& pv(const VolValue& v, std::size_t p) const {
        return v.sliced ? (*d_.ctx_.faceCentres)[p] : v.patches[p];
    }
    // `r` computed in the storage of `reused` (OpenFOAM's tmp reuse): a
    // sliced operand's patch values are overwritten.
    VolValue& inPlace(VolValue& r, const VolValue& reused) const {
        if (reused.sliced) {
            for (std::size_t p = 0; p < sizes_.size(); ++p) (*d_.ctx_.faceCentres)[p] = r.patches[p];
            r.sliced = true;
        }
        return r;
    }

    // Elementwise result of kind `k` from one or two (or three) operands.
    template <class F>
    VolValue map1(Kind k, const VolValue& a, F f) const {
        VolValue r = makeOn(a.point, k, 0);
        const int na = a.nc(), nr = r.nc();
        auto apply = [&](const std::vector<double>& in, std::vector<double>& out, std::size_t n) {
            for (std::size_t i = 0; i < n; ++i) f(&in[i * na], &out[i * nr]);
        };
        apply(a.cells, r.cells, nFor(a.point));
        for (std::size_t p = 0; p < sizes_.size(); ++p) {
            apply(pv(a, p), r.patches[p], sizes_[p]);
            r.known[p] = a.known[p];
        }
        return r;
    }
    template <class F>
    VolValue map2(Kind k, const VolValue& a, const VolValue& b, F f) const {
        sameDomain(a, b, "an operation");
        VolValue r = makeOn(a.point, k, 0);
        const int na = a.nc(), nb = b.nc(), nr = r.nc();
        auto apply = [&](const std::vector<double>& x, const std::vector<double>& y, std::vector<double>& out,
                         std::size_t n) {
            for (std::size_t i = 0; i < n; ++i) f(&x[i * na], &y[i * nb], &out[i * nr]);
        };
        apply(a.cells, b.cells, r.cells, nFor(a.point));
        for (std::size_t p = 0; p < sizes_.size(); ++p) {
            apply(pv(a, p), pv(b, p), r.patches[p], sizes_[p]);
            r.known[p] = a.known[p] && b.known[p];
        }
        return r;
    }

    static std::array<double, 7> scaled(const std::array<double, 7>& d, double p) {
        std::array<double, 7> r;
        for (int i = 0; i < 7; ++i) r[i] = d[i] * p;
        return r;
    }
    static std::array<double, 7> added(const std::array<double, 7>& a, const std::array<double, 7>& b) {
        std::array<double, 7> r;
        for (int i = 0; i < 7; ++i) r[i] = a[i] + b[i];
        return r;
    }
    static bool dimless(const VolValue& v) {
        for (double e : v.dims)
            if (std::fabs(e) > 1e-10) return false;
        return true;
    }
    static bool boolOp(double v) { return 0.5 < std::fabs(v); }
    static const char* kindName(Kind k) {
        return k == Kind::scalar ? "scalar" : k == Kind::vector ? "vector" : "logical";
    }
    [[noreturn]] static void typeError(const std::string& what, const VolValue& a) {
        fatal("Syntax error: " + what + " of a " + kindName(a.kind) + " field");
    }
    [[noreturn]] void typeError(const std::string& what, const VolValue& a, const VolValue& b) const {
        // OpenFOAM's typed LALR grammar shifts a following operator when the
        // operand types allow no reduction ("s + v & p" is s + (v & p)).
        static const char* const ops[] = {
            "||", "&&", "^", "&", "==", "!=", "<", "<=", ">", ">=", "+", "-", "*", "/", "%"};
        if (peek().type == Tok::op)
            for (const char* o : ops)
                if (peek().text == o)
                    io::refuse(tool(), what + " of " + kindName(a.kind) + " and " + kindName(b.kind) +
                                           " fields followed by '" + o + "' (type-driven operator grouping)");
        fatal("Syntax error: " + what + " of " + kindName(a.kind) + " and " + kindName(b.kind) + " fields");
    }
    static void need(const VolValue& a, Kind k, const std::string& what) {
        if (a.kind != k) typeError(what, a);
    }

    // ternary := binary(1) [ '?' ternary ':' ternary ]
    VolValue ternary() {
        VolValue c = binary(1);
        if (!acceptOp("?")) return c;
        VolValue a = ternary();
        expectOp(":");
        VolValue b = ternary();
        if (c.kind != Kind::logical || a.kind != b.kind || a.kind == Kind::logical) typeError("?:", a, b);
        sameDomain(a, b, "?:");
        sameDomain(c, a, "?:");
        VolValue r = a;
        r.sliced = false;
        const int nc = a.nc();
        auto sel = [&](const std::vector<double>& cv, const std::vector<double>& av, const std::vector<double>& bv,
                       std::vector<double>& out, std::size_t n) {
            out.resize(n * nc);
            for (std::size_t i = 0; i < n; ++i)
                for (int k = 0; k < nc; ++k) out[i * nc + k] = boolOp(cv[i]) ? av[i * nc + k] : bv[i * nc + k];
        };
        sel(c.cells, a.cells, b.cells, r.cells, nFor(a.point));
        for (std::size_t p = 0; p < sizes_.size(); ++p) {
            sel(pv(c, p), pv(a, p), pv(b, p), r.patches[p], sizes_[p]);
            r.known[p] = c.known[p] && a.known[p] && b.known[p];
        }
        return inPlace(r, a);
    }

    static int precedence(const Token& t) {
        if (t.type != Tok::op) return 0;
        const std::string& o = t.text;
        if (o == "||") return 1;
        if (o == "&&") return 2;
        if (o == "^") return 3;
        if (o == "&") return 4;
        if (o == "==" || o == "!=") return 5;
        if (o == "<" || o == "<=" || o == ">" || o == ">=") return 6;
        if (o == "+" || o == "-") return 7;
        if (o == "*" || o == "/" || o == "%") return 8;
        return 0;
    }

    VolValue binary(int minPrec) {
        VolValue lhs = unary();
        for (;;) {
            const int prec = precedence(peek());
            if (prec == 0 || prec < minPrec) return lhs;
            const std::string op = peek().text;
            ++p_;
            VolValue rhs = binary(prec + 1);
            lhs = binaryOp(op, lhs, rhs);
        }
    }

    VolValue multiply(const VolValue& a, const VolValue& b) {
        const Kind S = Kind::scalar, V = Kind::vector;
        const std::string op = "*";
        if (a.kind == S && b.kind == S)
            return map2(S, a, b, [](const double* x, const double* y, double* o) { o[0] = x[0] * y[0]; });
        if (a.kind == V && b.kind == S) {
            VolValue r = map2(V, a, b, [](const double* x, const double* y, double* o) {
                for (int k = 0; k < 3; ++k) o[k] = x[k] * y[0];
            });
            return inPlace(r, a);
        }
        if (a.kind == S && b.kind == V) {
            VolValue r = map2(V, a, b, [](const double* x, const double* y, double* o) {
                for (int k = 0; k < 3; ++k) o[k] = x[0] * y[k];
            });
            return inPlace(r, b);
        }
        if (a.kind == V && b.kind == V) io::refuse(tool(), "vector * vector (outer product, a tensor)");
        typeError(op, a, b);
    }

    VolValue binaryOp(const std::string& op, const VolValue& a, const VolValue& b) {
        const Kind S = Kind::scalar, V = Kind::vector, L = Kind::logical;
        if (op == "||" || op == "&&") {
            if (a.kind != L || b.kind != L) typeError(op, a, b);
            const bool isAnd = op == "&&";
            return map2(L, a, b, [isAnd](const double* x, const double* y, double* o) {
                o[0] = isAnd ? (boolOp(*x) && boolOp(*y)) : (boolOp(*x) || boolOp(*y));
            });
        }
        if (op == "==" || op == "!=" || op == "<" || op == "<=" || op == ">" || op == ">=") {
            if (a.kind != S || b.kind != S) typeError(op, a, b);
            return map2(L, a, b, [op](const double* x, const double* y, double* o) {
                bool r;
                if (op == "==")
                    r = std::fabs(*x - *y) <= kVSmall;
                else if (op == "!=")
                    r = std::fabs(*x - *y) > kVSmall;
                else if (op == "<")
                    r = *x < *y;
                else if (op == "<=")
                    r = *x <= *y;
                else if (op == ">")
                    r = *x > *y;
                else
                    r = *x >= *y;
                o[0] = r ? 1.0 : 0.0;
            });
        }
        if (op == "+" || op == "-") {
            if (a.kind != b.kind || a.kind == L) typeError(op, a, b);
            const bool plus = op == "+";
            const int nc = a.nc();
            VolValue r = map2(a.kind, a, b, [plus, nc](const double* x, const double* y, double* o) {
                for (int k = 0; k < nc; ++k) o[k] = plus ? x[k] + y[k] : x[k] - y[k];
            });
            r.dims = a.dims;
            return inPlace(r, a);
        }
        if (op == "*") {
            VolValue r = multiply(a, b);
            r.dims = added(a.dims, b.dims);
            return r;
        }
        if (op == "/") {
            if (b.kind != S || a.kind == L) typeError(op, a, b);
            const int nc = a.nc();
            return map2(a.kind, a, b, [nc](const double* x, const double* y, double* o) {
                const double s = y[0] >= 0 ? y[0] + kVSmall : y[0] - kVSmall;
                for (int k = 0; k < nc; ++k) o[k] = x[k] / s;
            });
        }
        if (op == "%") {
            if (a.kind != S || b.kind != S) typeError(op, a, b);
            return map2(S, a, b, [](const double* x, const double* y, double* o) {
                o[0] = std::fabs(y[0]) < kVSmall ? 0.0 : std::fmod(x[0], y[0]);
            });
        }
        if (op == "&") {
            if (a.kind != V || b.kind != V) typeError(op, a, b);
            VolValue r = map2(S, a, b, [](const double* x, const double* y, double* o) {
                o[0] = x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
            });
            r.dims = added(a.dims, b.dims);
            return r;
        }
        if (op == "^") {
            if (a.kind != V || b.kind != V) typeError(op, a, b);
            VolValue r = map2(V, a, b, [](const double* x, const double* y, double* o) {
                o[0] = x[1] * y[2] - x[2] * y[1];
                o[1] = x[2] * y[0] - x[0] * y[2];
                o[2] = x[0] * y[1] - x[1] * y[0];
            });
            r.dims = added(a.dims, b.dims);
            return inPlace(r, a);
        }
        fatal("Syntax error: operator " + op);
    }

    VolValue unary() {
        if (acceptOp("-")) {
            VolValue a = unary();
            if (a.kind == Kind::logical) typeError("negation", a);
            for (double& v : a.cells) v = -v;
            for (auto& pvals : a.sliced ? *d_.ctx_.faceCentres : a.patches)
                for (double& v : pvals) v = -v;
            return a;
        }
        if (acceptOp("!")) {
            VolValue a = unary();
            need(a, Kind::logical, "!");
            return map1(Kind::logical, a, [](const double* x, double* o) { o[0] = std::fabs(*x) < 0.5 ? 1.0 : 0.0; });
        }
        return postfix();
    }

    VolValue component(const VolValue& a, const std::string& m) {
        int c = m == "x" ? 0 : m == "y" ? 1 : m == "z" ? 2 : -1;
        if (c < 0) {
            if (inList(kMethods, m)) io::refuse(tool(), "tensor method ." + m + "()");
            fatal("Unknown method: " + m);
        }
        if (a.kind != Kind::vector) typeError("." + m + "()", a);
        VolValue r = map1(Kind::scalar, a, [c](const double* x, double* o) { o[0] = x[c]; });
        r.dims = a.dims;
        return r;
    }

    VolValue postfix() {
        VolValue v = primary();
        while (peek().type == Tok::method || isOp(".")) {
            std::string m;
            if (peek().type == Tok::method) {
                m = peek().text;
                ++p_;
            } else {
                ++p_;
                if (peek().type != Tok::ident && peek().type != Tok::keyword) fatal("Syntax error after '.'");
                m = peek().text;
                ++p_;
            }
            expectOp("(");
            expectOp(")");
            v = component(v, m);
        }
        return v;
    }

    std::vector<VolValue> args() {
        std::vector<VolValue> a;
        expectOp("(");
        if (acceptOp(")")) return a;
        for (;;) {
            a.push_back(ternary());
            if (acceptOp(")")) return a;
            expectOp(",");
        }
    }

    VolValue reduce(const std::string& f, const VolValue& a) {
        if (a.kind == Kind::logical) typeError(f, a);
        const int nc = a.nc();
        const std::size_t n = nFor(a.point);
        double r[3] = {0, 0, 0};
        for (int k = 0; k < nc; ++k) {
            if (f == "min" || f == "max") {
                double m = f == "min" ? 1e300 : -1e300;  // pTraits<scalar>::max / min (VGREAT)
                for (std::size_t i = 0; i < n; ++i)
                    m = f == "min" ? std::min(m, a.cells[i * nc + k]) : std::max(m, a.cells[i * nc + k]);
                r[k] = m;
            } else {
                double s = 0;
                for (std::size_t i = 0; i < n; ++i) s += a.cells[i * nc + k];
                r[k] = s;
            }
        }
        if (f == "min" || f == "max") {
            globalMinMax(r, nc, f == "min");
        } else {
            globalSum(r, nc);
        }
        if (f == "average") {
            double count = static_cast<double>(n);
            globalSum(&count, 1);
            if (count == 0) io::refuse(tool(), "average of an empty field");
            for (int k = 0; k < nc; ++k) r[k] = r[k] / count;
        }
        VolValue out = makeOn(a.point, a.kind, r[0], r[1], r[2]);
        out.dims = a.dims;
        // Assigned in the argument's storage: sliced patches ignore it.
        if (a.sliced) {
            out.sliced = true;
            out.known = a.known;
        }
        return out;
    }

    VolValue scalarFunction(const std::string& f, const VolValue& a) {
        need(a, Kind::scalar, f + "()");
        double (*g)(double) = nullptr;
        if (f == "exp")
            g = [](double x) { return std::exp(x); };
        else if (f == "log")
            g = [](double x) { return std::log(x); };
        else if (f == "log10")
            g = [](double x) { return std::log10(x); };
        else if (f == "sqr")
            g = [](double x) { return x * x; };
        else if (f == "sqrt")
            g = [](double x) { return std::sqrt(x); };
        else if (f == "cbrt")
            g = [](double x) { return std::cbrt(x); };
        else if (f == "sin")
            g = [](double x) { return std::sin(x); };
        else if (f == "cos")
            g = [](double x) { return std::cos(x); };
        else if (f == "tan")
            g = [](double x) { return std::tan(x); };
        else if (f == "asin")
            g = [](double x) { return std::asin(x); };
        else if (f == "acos")
            g = [](double x) { return std::acos(x); };
        else if (f == "atan")
            g = [](double x) { return std::atan(x); };
        else if (f == "sinh")
            g = [](double x) { return std::sinh(x); };
        else if (f == "cosh")
            g = [](double x) { return std::cosh(x); };
        else if (f == "tanh")
            g = [](double x) { return std::tanh(x); };
        else if (f == "pos")
            g = [](double x) { return x > 0 ? 1.0 : 0.0; };
        else if (f == "pos0")
            g = [](double x) { return x >= 0 ? 1.0 : 0.0; };
        else if (f == "neg")
            g = [](double x) { return x < 0 ? 1.0 : 0.0; };
        else if (f == "neg0")
            g = [](double x) { return x <= 0 ? 1.0 : 0.0; };
        else if (f == "sign")
            g = [](double x) { return x >= 0 ? 1.0 : -1.0; };
        else if (f == "floor")
            g = [](double x) { return std::floor(x); };
        else if (f == "ceil")
            g = [](double x) { return std::ceil(x); };
        else if (f == "round")
            g = [](double x) { return std::round(x); };
        if (!g) fatal("Syntax error: " + f);
        VolValue r = map1(Kind::scalar, a, [g](const double* x, double* o) { o[0] = g(*x); });
        // floor/ceil/round assign into a new (dimensionless) field; pos,
        // neg, sign are dimensionless; transcendental functions keep them.
        if (f == "sqr")
            r.dims = scaled(a.dims, 2);
        else if (f == "sqrt")
            r.dims = scaled(a.dims, 0.5);
        else if (f == "cbrt")
            r.dims = scaled(a.dims, 1.0 / 3.0);
        else if (f == "exp" || f == "log" || f == "log10" || f == "sin" || f == "cos" || f == "tan" || f == "asin" ||
                 f == "acos" || f == "atan" || f == "sinh" || f == "cosh" || f == "tanh")
            r.dims = a.dims;
        return r;
    }

    // fn:name(x): the expression's Function1 `name` applied to each value.
    VolValue functionCall(const std::string& name) {
        const auto it = d_.ctx_.functions.find(name);
        if (it == d_.ctx_.functions.end()) fatal("No function " + name + " (functions<scalar>)");
        expectOp("(");
        VolValue a = ternary();
        expectOp(")");
        if (a.kind != Kind::scalar) io::refuse(tool(), "fn:" + name + " of a non-scalar argument");
        for (double& x : a.cells) x = it->second(x);
        for (auto& pv : a.patches)
            for (double& x : pv) x = it->second(x);
        a.sliced = false;
        return a;
    }

    VolValue call(const std::string& f) {
        const Kind S = Kind::scalar, V = Kind::vector, L = Kind::logical;
        auto noArgs = [&]() {
            expectOp("(");
            expectOp(")");
        };
        if (f == "pi" || f == "time" || f == "degToRad" || f == "radToDeg") {
            if (f == "degToRad" || f == "radToDeg") {
                std::vector<VolValue> a = args();
                const double k = f == "degToRad" ? 1.0 * M_PI / 180.0 : 1.0 * 180.0 / M_PI;
                if (a.empty()) return make(S, k);
                if (a.size() != 1 || a[0].kind == L) fatal("Syntax error: " + f);
                const int nc = a[0].nc();
                VolValue r = map1(a[0].kind, a[0], [k, nc](const double* x, double* o) {
                    for (int c = 0; c < nc; ++c) o[c] = k * x[c];
                });
                r.dims = a[0].dims;
                return inPlace(r, a[0]);
            }
            noArgs();
            return make(S, f == "pi" ? M_PI : d_.ctx_.time);
        }
        if (f == "Zero") return make(S, 0);
        if (f == "true" || f == "false") return make(L, f == "true" ? 1 : 0);
        if (f == "rand") io::refuse(tool(), "rand()");
        if ((f == "weightAverage" || f == "weightSum") && !patchMode()) io::refuse(tool(), f + "()");
        if (f == "area" || f == "face") {
            noArgs();
            refuseEmptyGeometry(f);
            VolValue r = make(f == "area" ? S : V, 0);
            for (std::size_t i = 0; i < nCells(); ++i) {
                if (f == "area") {
                    r.cells[i] = magSf(i);
                } else {
                    const Vec3& a = faceArea(i);
                    r.cells[i * 3] = a.x, r.cells[i * 3 + 1] = a.y, r.cells[i * 3 + 2] = a.z;
                }
            }
            return r;
        }
        if (f == "tensor" || f == "symmTensor" || f == "sphericalTensor" || f == "tensor::I")
            io::refuse(tool(), "tensor fields (" + f + ")");
        std::vector<VolValue> a = args();
        if (f == "weightAverage" || f == "weightSum") {
            // exprDriver::weightedAverage / weightedSum with magSf weights.
            if (a.size() != 1 || a[0].kind == L) fatal("Syntax error: " + f);
            if (a[0].point) {
                // Point values: the plain gAverage / gSum (no weights).
                const int nc = a[0].nc();
                const std::size_t n = nPoints();
                double w[3] = {0, 0, 0};
                for (std::size_t i = 0; i < n; ++i)
                    for (int k = 0; k < nc; ++k) w[k] += a[0].cells[i * nc + k];
                if (f == "weightAverage")
                    for (int k = 0; k < nc; ++k) w[k] = n ? w[k] / static_cast<double>(n) : 0.0;
                return makeOn(true, a[0].kind, w[0], w[1], w[2]);
            }
            refuseEmptyGeometry(f);
            const int nc = a[0].nc();
            double s = 0, w[3] = {0, 0, 0};
            for (std::size_t i = 0; i < nCells(); ++i) {
                const double m = magSf(i);
                s += m;
                for (int k = 0; k < nc; ++k) w[k] += m * a[0].cells[i * nc + k];
            }
            double red[4] = {w[0], w[1], w[2], s};
            globalSum(red, 4);
            w[0] = red[0], w[1] = red[1], w[2] = red[2], s = red[3];
            if (f == "weightAverage") {
                if (std::fabs(s) < 1e-150) {  // ROOTVSMALL
                    w[0] = w[1] = w[2] = 0;
                } else {
                    for (int k = 0; k < nc; ++k) w[k] = w[k] / s;
                }
            }
            return make(a[0].kind, w[0], w[1], w[2]);
        }
        if (f == "pos" && a.empty() && patchMode()) {
            refuseEmptyGeometry(f);
            needGeometry();
            VolValue r = make(V, 0);
            for (std::size_t i = 0; i < nCells(); ++i) {
                const Vec3& c = d_.ctx_.geom->faceCentres[geomStart() + i];
                r.cells[i * 3] = c.x, r.cells[i * 3 + 1] = c.y, r.cells[i * 3 + 2] = c.z;
            }
            return r;
        }
        if (f == "pos" && a.empty()) {
            const MeshGeometry& g = *d_.ctx_.geom;
            VolValue r = make(V, 0);
            for (std::size_t i = 0; i < nCells(); ++i) {
                const Vec3& c = g.cellCentres[i];
                r.cells[i * 3] = c.x, r.cells[i * 3 + 1] = c.y, r.cells[i * 3 + 2] = c.z;
            }
            r.dims[1] = 1;  // mesh.C(): dimLength
            r.sliced = true;
            return r;
        }
        if (f == "vol" && a.empty()) {
            VolValue r = make(S, 0);
            for (std::size_t i = 0; i < nCells(); ++i) r.cells[i] = d_.ctx_.geom->cellVolumes[i];
            r.known.assign(sizes_.size(), 0);  // uninitialised calculated patches
            r.dims[1] = 3;
            return r;
        }
        if (f == "vector") {
            if (a.size() != 3) fatal("Syntax error: vector() takes three scalars");
            for (const VolValue& x : a) need(x, S, "vector()");
            sameDomain(a[0], a[1], "vector()");
            sameDomain(a[0], a[2], "vector()");
            VolValue r = makeOn(a[0].point, V, 0);
            for (std::size_t i = 0; i < nFor(a[0].point); ++i)
                for (int k = 0; k < 3; ++k) r.cells[i * 3 + k] = a[k].cells[i];
            for (std::size_t p = 0; p < sizes_.size(); ++p) {
                for (std::size_t i = 0; i < sizes_[p]; ++i)
                    for (int k = 0; k < 3; ++k) r.patches[p][i * 3 + k] = pv(a[k], p)[i];
                r.known[p] = a[0].known[p] && a[1].known[p] && a[2].known[p];
            }
            return r;
        }
        if (f == "bool") {
            if (a.size() != 1 || a[0].kind == V) fatal("Syntax error: bool()");
            if (a[0].kind == L) return a[0];
            return map1(L, a[0], [](const double* x, double* o) { o[0] = boolOp(*x) ? 1.0 : 0.0; });
        }
        if (f == "mag" || f == "magSqr") {
            if (a.size() != 1) fatal("Syntax error: " + f);
            const VolValue& x = a[0];
            if (x.kind == L) {
                if (f != "mag") typeError(f, x);
                return map1(S, x, [](const double* v, double* o) { o[0] = boolOp(*v) ? 1.0 : 0.0; });
            }
            const bool sq = f == "magSqr";
            VolValue r =
                x.kind == S
                    ? map1(S, x, [sq](const double* v, double* o) { o[0] = sq ? v[0] * v[0] : std::fabs(v[0]); })
                    : map1(S, x, [sq](const double* v, double* o) {
                          const double m2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
                          o[0] = sq ? m2 : std::sqrt(m2);
                      });
            r.dims = sq ? scaled(x.dims, 2) : x.dims;
            return r;
        }
        if (f == "min" || f == "max") {
            if (a.size() == 1) return reduce(f, a[0]);
            if (a.size() != 2 || a[0].kind != a[1].kind || a[0].kind == L) fatal("Syntax error: " + f);
            const bool mn = f == "min";
            const int nc = a[0].nc();
            VolValue r = map2(a[0].kind, a[0], a[1], [mn, nc](const double* x, const double* y, double* o) {
                for (int k = 0; k < nc; ++k) o[k] = mn ? std::min(x[k], y[k]) : std::max(x[k], y[k]);
            });
            r.dims = a[0].dims;
            return inPlace(r, a[0]);
        }
        if (f == "sum" || f == "average") {
            if (a.size() != 1) fatal("Syntax error: " + f);
            return reduce(f, a[0]);
        }
        if (f == "pow" || f == "atan2" || f == "hypot") {
            if (a.size() != 2) fatal("Syntax error: " + f);
            need(a[0], S, f);
            need(a[1], S, f);
            const int which = f == "pow" ? 0 : f == "atan2" ? 1 : 2;
            if (which == 0 && !dimless(a[0])) fatal("Base field is not dimensionless (pow)");
            if (which == 0 && !dimless(a[1])) fatal("Exponent field is not dimensionless (pow)");
            return map2(S, a[0], a[1], [which](const double* x, const double* y, double* o) {
                o[0] = which == 0 ? std::pow(*x, *y) : which == 1 ? std::atan2(*x, *y) : std::hypot(*x, *y);
            });
        }
        if (a.size() != 1) fatal("Syntax error: " + f);
        return scalarFunction(f, a[0]);
    }

    // pts(): the patch points; point(value): a uniform point field of a
    // number, Zero, pi(), degToRad(), radToDeg() or time() (OpenFOAM's
    // svalue), or point(true|false).
    VolValue pointFunction(const std::string& f) {
        if (f == "pts") {
            expectOp("(");
            expectOp(")");
            VolValue r = makeOn(true, Kind::vector, 0);
            const std::vector<Vec3>& pts = *d_.ctx_.patchPoints;
            for (std::size_t i = 0; i < pts.size(); ++i) {
                r.cells[i * 3] = pts[i].x, r.cells[i * 3 + 1] = pts[i].y, r.cells[i * 3 + 2] = pts[i].z;
            }
            r.dims[1] = 1;
            return r;
        }
        expectOp("(");
        const Token t = peek();
        double v = 0;
        Kind k = Kind::scalar;
        ++p_;
        if (t.type == Tok::number) {
            v = t.value;
        } else if (t.type == Tok::keyword && (t.text == "true" || t.text == "false")) {
            k = Kind::logical;
            v = t.text == "true" ? 1 : 0;
        } else if (t.type == Tok::keyword && t.text == "Zero") {
            v = 0;
        } else if (t.type == Tok::keyword &&
                   (t.text == "pi" || t.text == "degToRad" || t.text == "radToDeg" || t.text == "time")) {
            expectOp("(");
            expectOp(")");
            v = t.text == "pi"         ? M_PI
                : t.text == "degToRad" ? M_PI / 180.0
                : t.text == "radToDeg" ? 180.0 / M_PI
                                       : d_.ctx_.time;
        } else {
            fatal("Syntax error: point() takes a number, Zero, pi(), degToRad(), radToDeg(), time(), true or false");
        }
        expectOp(")");
        return makeOn(true, k, v);
    }

    VolValue variable(const std::string& name) {
        const auto it = d_.variables_.find(name);
        const VolValue& src = it->second;
        VolValue r = makeOn(src.point, src.kind, 0);
        r.cells = src.cells;
        return r;
    }

    // dispatch_ident: functions, variables (a '.x'-style suffix is split
    // off when the full name is not one), else an unknown field.
    bool isVariable(const std::string& name) const {
        const auto it = d_.variables_.find(name);
        if (it == d_.variables_.end()) return false;
        const PolyMesh& m = *d_.ctx_.mesh;
        // A variable sized like the internal faces is taken as a surface field.
        if (!patchMode() && m.nCells == m.nInternalFaces())
            io::refuse(tool(), "variables on a mesh with as many cells as internal faces");
        if (it->second.kind == Kind::logical) io::refuse(tool(), "logical variables (" + name + ")");
        return true;
    }

    VolValue primary() {
        const Token t = peek();
        if (t.type == Tok::number) {
            ++p_;
            return make(Kind::scalar, t.value);
        }
        if (t.type == Tok::op && t.text == "(") {
            ++p_;
            VolValue v = ternary();
            expectOp(")");
            return v;
        }
        if (t.type == Tok::keyword) {
            ++p_;
            return call(t.text);
        }
        if (t.type == Tok::ident) {
            ++p_;
            if (!t.quoted && t.text.compare(0, 3, "fn:") == 0) return functionCall(t.text.substr(3));
            if (!t.quoted) {
                if (patchMode() && (t.text == "internalField" || t.text == "snGrad" || t.text == "neighbourField") &&
                    isOp("(")) {
                    // OpenFOAM's patchExpr: the patchInternalField or the
                    // snGrad of a vol field on this patch.
                    expectOp("(");
                    const Token f = peek();
                    if (f.type != Tok::ident && f.type != Tok::keyword)
                        fatal("Syntax error: expected a field name near '" + f.text + "'");
                    ++p_;
                    expectOp(")");
                    if (t.text == "neighbourField") io::refuse(tool(), "neighbourField() (coupled patches)");
                    if (!d_.ctx_.patchField) io::refuse(tool(), t.text + "()");
                    VolValue v;
                    if (!d_.ctx_.patchField(f.text, t.text == "snGrad", v))
                        fatal("No field '" + f.text + "' for " + t.text + "()");
                    return v;
                }
                if (patchMode() && (t.text == "deltaT" || t.text == "arg") && isOp("(")) {
                    expectOp("(");
                    expectOp(")");
                    if (!d_.ctx_.hasTimeStep) io::refuse(tool(), t.text + "()");
                    return make(Kind::scalar, t.text == "deltaT" ? d_.ctx_.deltaT : d_.ctx_.arg);
                }
                if (pointMode() && (t.text == "pts" || t.text == "point")) return pointFunction(t.text);
                if (patchMode() && (t.text == "faceToPoint" || t.text == "pointToFace"))
                    // v1912 swaps the two interpolations (faceToPoint calls
                    // pointToFaceInterpolate and the reverse), which then
                    // abort on the field size.
                    fatal(t.text +
                          "(): OpenFOAM v1912 aborts here (\"given field does not correspond to patch\": its "
                          "faceToPoint and pointToFace interpolate the wrong way)");
                if (patchMode() && inList(kPatchFuncIdents, t.text)) {
                    if (t.text == "floor" || t.text == "ceil" || t.text == "round" || t.text == "hypot" ||
                        t.text == "area" || t.text == "face")
                        return call(t.text);
                    io::refuse(tool(), t.text + "() (point fields)");
                }
                if (!patchMode() && inList(kFuncIdents, t.text)) {
                    if (t.text == "floor" || t.text == "ceil" || t.text == "round" || t.text == "hypot" ||
                        t.text == "vol")
                        return call(t.text);
                    io::refuse(tool(), t.text + "() (surface and point fields)");
                }
                if (t.text == "cellZone" && !patchMode() && d_.ctx_.cellZone && isOp("(")) {
                    // cellZone(name): true in the zone's cells (OpenFOAM
                    // v2412 volume expressions), false on the patches.
                    expectOp("(");
                    const Token z = peek();
                    if (z.type != Tok::ident) fatal("Syntax error: expected a zone name near '" + z.text + "'");
                    ++p_;
                    expectOp(")");
                    std::vector<label> cells;
                    if (!d_.ctx_.cellZone(z.text, cells)) fatal("No cellZone " + z.text);
                    VolValue r = make(Kind::logical, 0);
                    for (label c : cells) r.cells[static_cast<std::size_t>(c)] = 1;
                    return r;
                }
                if (inList(kLookBehind, t.text)) io::refuse(tool(), t.text + " selections");
            }
            if (isVariable(t.text)) return variable(t.text);
            const std::size_t dot = t.text.rfind('.');
            if (!t.quoted && dot != std::string::npos && inList(kMethods, t.text.substr(dot + 1)) &&
                isVariable(t.text.substr(0, dot))) {
                VolValue v = variable(t.text.substr(0, dot));
                const std::string m = t.text.substr(dot + 1);
                expectOp("(");
                expectOp(")");
                v = component(v, m);
                // Further methods are handled by postfix().
                return v;
            }
            if (d_.ctx_.field) {
                VolValue v;
                if (d_.ctx_.field(t.text, d_.ctx_.patch, v)) return v;
                if (!t.quoted && dot != std::string::npos && inList(kMethods, t.text.substr(dot + 1)) &&
                    d_.ctx_.field(t.text.substr(0, dot), d_.ctx_.patch, v)) {
                    expectOp("(");
                    expectOp(")");
                    return component(v, t.text.substr(dot + 1));
                }
                fatal("Object " + t.text + " does not exist or wrong type in expression");
            }
            // setExprFields does not search files, and setExprBoundaryFields
            // does not find them either: fields are not found.
            fatal("Object " + t.text + " does not exist or wrong type in expression (fields are not read from files)");
        }
        fatal("Syntax error near '" + t.text + "'");
    }
};

VolDriver::VolDriver(VolContext ctx) : ctx_(ctx) {}

// fvExprDriver::evaluateVariableRemote: "[type']name[/region]"; the patch
// driver for a patch name, the volume driver for an empty name, "volume" or
// "internalField". The result is exprResult::getUniform: the plain average
// of the remote values (of the cells for the volume driver), here uniform.
VolValue VolDriver::remoteValue(std::string remote, const std::string& expr) {
    const auto trimWord = [](const std::string& s) {
        std::string w;
        for (char c : s)
            if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' &&
                c != '{' && c != '}')
                w += c;
        return w;
    };
    const std::size_t slash = remote.find('/');
    if (slash != std::string::npos) io::refuse(ctx_.tool, "remote variables of another mesh region (" + remote + ")");
    std::string type = "patch", ident;
    const std::size_t quote = remote.find('\'');
    if (quote != std::string::npos) {
        type = trimWord(remote.substr(0, quote));
        ident = trimWord(remote.substr(quote + 1));
    } else {
        ident = trimWord(remote);
    }
    if (type == "patch" && (ident.empty() || ident == "volume" || ident == "internalField")) type = "internalField";
    VolContext rc = ctx_;
    if (type == "internalField") {
        rc.patch = -1;
    } else if (type == "patch") {
        rc.patch = -1;
        for (std::size_t i = 0; i < ctx_.mesh->patches.size(); ++i)
            if (ctx_.mesh->patches[i].name == ident) rc.patch = static_cast<int>(i);
        if (rc.patch < 0) fatal("No patch " + ident + " for the remote variable");
    } else {
        io::refuse(ctx_.tool, "remote variables of driver type " + type + " (patch and internalField are supported)");
    }
    VolDriver other(rc);
    const VolValue v = other.parse(expr);
    if (v.kind == Kind::logical) io::refuse(ctx_.tool, "logical remote variables");
    const int nc = v.nc();
    const std::size_t n = v.cells.size() / static_cast<std::size_t>(nc);
    // exprDriver::getRemoteResult: the average over every process.
    double red[4] = {0, 0, 0, static_cast<double>(n)};
    for (int k = 0; k < nc; ++k)
        for (std::size_t i = 0; i < n; ++i) red[k] += v.cells[i * nc + k];
    globalSum(red, 4);
    double avg[3] = {0, 0, 0};
    for (int k = 0; k < nc; ++k) avg[k] = red[3] != 0 ? red[k] / red[3] : 0.0;
    // A value of this driver's shape.
    VolValue r;
    r.kind = v.kind;
    const std::size_t nHere = ctx_.patch >= 0 ? static_cast<std::size_t>(ctx_.mesh->patches[ctx_.patch].size)
                                              : static_cast<std::size_t>(ctx_.mesh->nCells);
    r.cells.resize(nHere * nc);
    for (std::size_t i = 0; i < nHere; ++i)
        for (int k = 0; k < nc; ++k) r.cells[i * nc + k] = avg[k];
    if (ctx_.patch < 0) {
        for (const Patch& p : ctx_.mesh->patches) {
            const std::size_t np = p.type == "empty" ? 0 : static_cast<std::size_t>(p.size);
            std::vector<double> pv(np * nc);
            for (std::size_t i = 0; i < np; ++i)
                for (int k = 0; k < nc; ++k) pv[i * nc + k] = avg[k];
            r.patches.push_back(std::move(pv));
        }
        r.known.assign(r.patches.size(), 1);
    }
    return r;
}

VolValue VolDriver::parse(const std::string& text) {
    VolValue v = Parser(*this, scan(text)).run();
    if (v.sliced) {
        v.patches = *ctx_.faceCentres;
        v.sliced = false;
    }
    return v;
}

void VolDriver::addVariables(const std::vector<std::string>& items) {
    for (const std::string& item : items) {
        std::size_t pos = 0;
        while (pos <= item.size()) {
            std::size_t semi = item.find(';', pos);
            if (semi == std::string::npos) semi = item.size();
            const std::string v = trim(item.substr(pos, semi - pos));
            pos = semi + 1;
            if (v.empty()) continue;
            const std::size_t eq = v.find('=');
            if (eq == std::string::npos) fatal("No '=' found in expression " + v);
            std::string lhs = trim(v.substr(0, eq));
            const std::string rhs = trim(v.substr(eq + 1));
            const std::size_t lb = lhs.find('{');
            if (lb != std::string::npos && !ctx_.remoteVariables)
                io::refuse(ctx_.tool, "remote variables (" + lhs + ")");
            if (lb != std::string::npos) {
                const std::size_t rb = lhs.find('}');
                if (rb == std::string::npos || rb < lb) fatal("No closing '}' found in " + lhs);
                if (lb + 1 == rb) fatal("Empty '{}' location in " + lhs);
                std::string remote = lhs.substr(lb + 1, rb - lb - 1);
                std::string name;
                for (char c : lhs.substr(0, lb))
                    if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' &&
                        c != '{' && c != '}')
                        name += c;
                variables_[name] = remoteValue(remote, rhs);
                continue;
            }
            // word::validate: drop characters a word cannot hold.
            std::string name;
            for (char c : lhs)
                if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' &&
                    c != '{' && c != '}')
                    name += c;
            VolValue r = parse(rhs);
            variables_[name] = std::move(r);
        }
    }
}

}  // namespace vela::utilities::expr
