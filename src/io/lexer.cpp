// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/lexer.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstring>
#include <limits>
#include <sstream>

#include "vela/core/case_local.hpp"

namespace vela::io {

namespace {

inline bool isSpace(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v'; }

inline bool isDigit(char c) { return c >= '0' && c <= '9'; }

// Characters that always terminate a word.
inline bool isWordTerminator(char c) {
    return isSpace(c) || c == '"' || c == '\'' || c == ';' || c == '{' || c == '}' || c == '[' || c == ']';
}

inline bool isNumberChar(char c) { return isDigit(c) || c == '.' || c == 'e' || c == 'E' || c == '+' || c == '-'; }

std::string formatScalar(double v) {
    char buf[64];
    auto res = std::to_chars(buf, buf + sizeof(buf), v);
    std::string s(buf, res.ptr);
    // Keep scalars recognisable as floating point on re-read only where
    // OpenFOAM would; plain integers like "1" are fine as OpenFOAM accepts
    // labels wherever scalars are expected.
    return s;
}

bool parseLabel(std::string_view s, std::int64_t& out) {
    if (s.empty()) return false;
    const char* b = s.data();
    const char* e = s.data() + s.size();
    if (*b == '+') ++b;
    if (b == e) return false;
    auto res = std::from_chars(b, e, out);
    return res.ec == std::errc() && res.ptr == e;
}

// OpenFOAM reads ASCII numbers in long double precision and then rounds
// them to double. Where long double is wider than double (x87 80-bit on
// x86-64 Linux), that double rounding gives a result one unit in the last
// place away from the correctly rounded one for about one number in 15000
// (measured with OpenFOAM v1912 on random decimals). The same reading keeps
// mesh points, and so the geometry, identical to OpenFOAM's to the last bit,
// which decides the TVD limiters where a field is flat.
CaseLocal<bool> strtodScalarsValue(false);  // per case (vela ensemble)
bool& strtodScalars() { return strtodScalarsValue.get(); }

bool parseScalarRaw(std::string_view s, double& out) {
    if (s.empty()) return false;
    const char* b = s.data();
    const char* e = s.data() + s.size();
    if (*b == '+') ++b;
    if (b == e) return false;
    double d = 0;
    auto res = std::from_chars(b, e, d, std::chars_format::general);
    const bool range = res.ec == std::errc::result_out_of_range;
    if (!(res.ec == std::errc() || range) || res.ptr != e) return false;
    // OpenFOAM reads a number without '.', 'e' or 'E' as a label: "-0" is
    // the label 0, so the scalar +0.
    if (d == 0 && std::signbit(d) &&
        std::all_of(b + (*b == '-' ? 1 : 0), e, [](char c) { return c >= '0' && c <= '9'; })) {
        out = 0.0;
        return true;
    }
    // OpenFOAM v1912 reads through strtold, rounded again to double (a
    // last-bit difference now and then); OpenFOAM 13 through strtod, the
    // correctly rounded value from_chars gives too.
    if (sizeof(long double) > sizeof(double) && !strtodScalars()) {
        char tmp[128];
        const std::size_t n = static_cast<std::size_t>(e - b);
        if (n < sizeof(tmp)) {
            std::memcpy(tmp, b, n);
            tmp[n] = 0;
            char* end = nullptr;
            const long double ld = std::strtold(tmp, &end);
            if (end == tmp + n) {
                out = static_cast<double>(ld);
                return true;
            }
        }
    }
    if (range) {
        // Denormals / underflow: fall back to strtod semantics.
        std::string tmp(b, e);
        char* end = nullptr;
        out = std::strtod(tmp.c_str(), &end);
        return end == tmp.c_str() + tmp.size();
    }
    out = d;
    return true;
}

// OpenFOAM v1912 and v2412 (ScalarRead) round an ASCII number within
// VSMALL (1e-300) of zero to zero; OpenFOAM 13 keeps strtod's value.
bool parseScalar(std::string_view s, double& out) {
    if (!parseScalarRaw(s, out)) return false;
    if (!strtodScalars() && out >= -1e-300 && out <= 1e-300) out = 0.0;
    return true;
}

}  // namespace

void setStrtodScalars(bool on) { strtodScalars() = on; }

// ---------------------------------------------------------------------------
// Token
// ---------------------------------------------------------------------------

std::string Token::toString() const {
    switch (type) {
        case Type::Punctuation:
            return std::string(1, punct);
        case Type::Word:
            return text;
        case Type::String: {
            std::string s = "\"";
            for (char c : text) {
                if (c == '"') s += '\\';
                s += c;
            }
            s += '"';
            return s;
        }
        case Type::Variable:
            return text.find_first_of("${}") == std::string::npos ? "$" + text : "${" + text + "}";
        case Type::Directive:
            return "#" + text;
        case Type::Verbatim:
            return "#{" + text + "#}";
        case Type::Label:
            return std::to_string(labelValue);
        case Type::Scalar:
            return formatScalar(scalarValue);
        case Type::Compound: {
            if (!compound) return "List<scalar> 0()";
            std::ostringstream os;
            const auto& c = *compound;
            os << c.typeName << ' ' << c.size() << '(';
            const std::size_t n = c.size();
            for (std::size_t i = 0; i < n; ++i) {
                if (i) os << ' ';
                if (c.nComponents > 1) os << '(';
                for (int k = 0; k < c.nComponents; ++k) {
                    if (k) os << ' ';
                    const std::size_t idx = i * static_cast<std::size_t>(c.nComponents) + static_cast<std::size_t>(k);
                    if (c.isLabel)
                        os << c.labels[idx];
                    else
                        os << formatScalar(c.data[idx]);
                }
                if (c.nComponents > 1) os << ')';
            }
            os << ')';
            return os.str();
        }
        case Type::Undefined:
            break;
    }
    return {};
}

std::string toString(const TokenList& tokens) {
    std::string out;
    bool prevOpen = true;
    bool prevLabel = false;
    for (const auto& t : tokens) {
        const bool isClose = t.isPunct(')') || t.isPunct(']');
        const bool sizedOpen = prevLabel && (t.isPunct('(') || t.isPunct('{'));
        if (!prevOpen && !isClose && !sizedOpen) out += ' ';
        out += t.toString();
        prevOpen = t.isPunct('(') || t.isPunct('[');
        prevLabel = t.isLabel();
    }
    return out;
}

// ---------------------------------------------------------------------------
// StreamFormat
// ---------------------------------------------------------------------------

void StreamFormat::applyArch(const std::string& arch) {
    std::size_t start = 0;
    while (start <= arch.size()) {
        std::size_t end = arch.find(';', start);
        if (end == std::string::npos) end = arch.size();
        std::string item = arch.substr(start, end - start);
        if (item == "MSB") {
            throw ParseError("big-endian (MSB) binary data is not supported");
        }
        auto eq = item.find('=');
        if (eq != std::string::npos) {
            const std::string key = item.substr(0, eq);
            const int bits = std::atoi(item.c_str() + eq + 1);
            if (key == "label") {
                if (bits != 32 && bits != 64) throw ParseError("unsupported label size in arch: " + arch);
                labelBytes = bits / 8;
            } else if (key == "scalar") {
                if (bits != 32 && bits != 64) throw ParseError("unsupported scalar size in arch: " + arch);
                scalarBytes = bits / 8;
            }
        }
        start = end + 1;
    }
}

int componentCount(std::string_view t) {
    if (t == "scalar" || t == "label" || t == "bool" || t == "sphericalTensor") return 1;
    if (t == "vector2D") return 2;
    if (t == "vector" || t == "diagTensor" || t == "symmTensor2D") return 3;
    if (t == "tensor2D") return 4;
    if (t == "symmTensor") return 6;
    if (t == "tensor") return 9;
    return 0;
}

// ---------------------------------------------------------------------------
// Lexer
// ---------------------------------------------------------------------------

Lexer::Lexer(std::string content, std::string sourceName) : buf_(std::move(content)), source_(std::move(sourceName)) {}

void Lexer::error(const std::string& msg) const {
    std::ostringstream os;
    os << source_ << ":" << line_ << ": " << msg;
    throw ParseError(os.str());
}

void Lexer::skipWhitespaceAndComments() {
    const std::size_t n = buf_.size();
    while (pos_ < n) {
        const char c = buf_[pos_];
        if (isSpace(c)) {
            if (c == '\n') ++line_;
            ++pos_;
        } else if (c == '/' && pos_ + 1 < n && buf_[pos_ + 1] == '/') {
            pos_ += 2;
            while (pos_ < n && buf_[pos_] != '\n') ++pos_;
        } else if (c == '/' && pos_ + 1 < n && buf_[pos_ + 1] == '*') {
            pos_ += 2;
            while (pos_ + 1 < n && !(buf_[pos_] == '*' && buf_[pos_ + 1] == '/')) {
                if (buf_[pos_] == '\n') ++line_;
                ++pos_;
            }
            if (pos_ + 1 >= n) error("unterminated /* comment");
            pos_ += 2;
        } else {
            break;
        }
    }
}

char Lexer::peekChar() {
    if (!pushback_.empty()) error("internal: raw peek with pending tokens");
    skipWhitespaceAndComments();
    return pos_ < buf_.size() ? buf_[pos_] : 0;
}

std::string Lexer::readRawBraced() {
    if (!pushback_.empty()) error("internal: raw read with pending tokens");
    skipWhitespaceAndComments();
    const std::size_t n = buf_.size();
    if (pos_ >= n || buf_[pos_] != '{') error("expected '{'");
    ++pos_;
    std::string out;
    int depth = 0;
    while (pos_ < n) {
        const char c = buf_[pos_];
        if (c == '/' && pos_ + 1 < n && (buf_[pos_ + 1] == '/' || buf_[pos_ + 1] == '*')) {
            skipWhitespaceAndComments();
            out += ' ';
            continue;
        }
        if (c == '\n') ++line_;
        if (c == '{') ++depth;
        if (c == '}') {
            if (depth == 0) {
                ++pos_;
                return out;
            }
            --depth;
        }
        out += c;
        ++pos_;
    }
    error("missing '}'");
    return out;
}

std::string Lexer::readRestOfLine() {
    if (!pushback_.empty()) error("internal: raw read with pending tokens");
    // Up to the end of the line, or an unbalanced '}' / ';' on it, so that
    // "functions { #includeFunc residuals }" works on one line too.
    const std::size_t n = buf_.size();
    const std::size_t start = pos_;
    int depth = 0;
    while (pos_ < n) {
        const char c = buf_[pos_];
        if (c == '(')
            ++depth;
        else if (c == ')')
            --depth;
        else if (depth <= 0 && (c == '\n' || c == '}' || c == ';'))
            break;
        else if (c == '\n')
            ++line_;
        ++pos_;
    }
    std::string s = buf_.substr(start, pos_ - start);
    if (pos_ < n && buf_[pos_] == ';') ++pos_;
    return s;
}

std::string Lexer::readLine() {
    if (!pushback_.empty()) error("internal: raw read with pending tokens");
    const std::size_t start = pos_;
    while (pos_ < buf_.size() && buf_[pos_] != '\n') ++pos_;
    return buf_.substr(start, pos_ - start);
}

bool Lexer::atEnd() {
    if (!pushback_.empty()) return false;
    skipWhitespaceAndComments();
    return pos_ >= buf_.size();
}

bool Lexer::next(Token& tok) {
    if (!pushback_.empty()) {
        tok = std::move(pushback_.back());
        pushback_.pop_back();
        return true;
    }
    const std::size_t before = pos_;
    skipWhitespaceAndComments();
    const std::size_t n = buf_.size();
    if (pos_ >= n) return false;

    tok = Token{};
    tok.line = line_;
    tok.glued = pos_ == before && before > 0;
    const char c = buf_[pos_];
    const char c1 = pos_ + 1 < n ? buf_[pos_ + 1] : '\0';

    switch (c) {
        case '(':
        case ')':
        case '{':
        case '}':
        case '[':
        case ']':
        case ';':
        case ',':
        case ':':
        case '=':
        case '*':
            tok.type = Token::Type::Punctuation;
            tok.punct = c;
            ++pos_;
            return true;
        case '"':
            lexString(tok);
            return true;
        case '$':
            lexVariable(tok);
            return true;
        case '#':
            lexDirective(tok);
            return true;
        default:
            break;
    }

    if (isDigit(c) || ((c == '-' || c == '+' || c == '.') && (isDigit(c1) || c1 == '.'))) {
        lexNumberOrWord(tok);
        return true;
    }
    if (c == '+' || c == '-' || c == '/') {
        tok.type = Token::Type::Punctuation;
        tok.punct = c;
        ++pos_;
        return true;
    }
    lexWord(tok, pos_);
    if (readCompounds_ && tok.text.size() > 6 && tok.text.compare(0, 5, "List<") == 0 && tok.text.back() == '>') {
        tryReadCompound(tok);
    }
    return true;
}

void Lexer::lexWord(Token& tok, std::size_t start) {
    const std::size_t n = buf_.size();
    std::size_t p = start;
    int depth = 0, sqDepth = 0;
    while (p < n) {
        const char c = buf_[p];
        // '[' inside a word belongs to it, as in OpenFOAM (the thermoData
        // specie H3PO3__[P(OH)3]), and so does the ']' closing it; any other
        // ']' ends the word (dimension sets such as [m^2/s]).
        if (c == '[' && p > start) {
            ++sqDepth;
        } else if (c == ']' && sqDepth > 0) {
            --sqDepth;
        } else if (isWordTerminator(c)) {
            break;
        }
        if (c == '/' && p + 1 < n && (buf_[p + 1] == '/' || buf_[p + 1] == '*')) break;
        if (c == '(') {
            ++depth;
        } else if (c == ')') {
            if (depth == 0) break;
            --depth;
        }
        ++p;
    }
    if (p == start) error(std::string("unexpected character '") + buf_[start] + "'");
    tok.type = Token::Type::Word;
    tok.text.assign(buf_, start, p - start);
    pos_ = p;
}

bool Lexer::lexNumberOrWord(Token& tok) {
    const std::size_t n = buf_.size();
    const std::size_t start = pos_;
    std::size_t p = start;
    while (p < n && isNumberChar(buf_[p])) ++p;
    // If the run continues with other word characters (e.g. "2D", "1st"),
    // it is a word, not a number.
    if (p < n) {
        const char c = buf_[p];
        const bool continuesWord = !isWordTerminator(c) && c != '(' && c != ')' && c != ',' && c != ':' && c != '=' &&
                                   c != '*' && !(c == '/' && p + 1 < n && (buf_[p + 1] == '/' || buf_[p + 1] == '*'));
        if (continuesWord) {
            lexWord(tok, start);
            return true;
        }
    }
    std::string_view s(buf_.data() + start, p - start);
    std::int64_t iv = 0;
    double dv = 0.0;
    pos_ = p;
    const bool looksFloat = s.find_first_of(".eE") != std::string_view::npos;
    if (!looksFloat && parseLabel(s, iv)) {
        tok.type = Token::Type::Label;
        tok.labelValue = iv;
    } else if (parseScalar(s, dv)) {
        tok.type = Token::Type::Scalar;
        tok.scalarValue = dv;
    } else {
        tok.type = Token::Type::Word;
        tok.text.assign(s);
    }
    return true;
}

void Lexer::lexString(Token& tok) {
    const std::size_t n = buf_.size();
    ++pos_;  // opening quote
    tok.type = Token::Type::String;
    std::string& s = tok.text;
    while (pos_ < n) {
        char c = buf_[pos_];
        if (c == '\\' && pos_ + 1 < n) {
            const char d = buf_[pos_ + 1];
            if (d == '"') {
                s += '"';
                pos_ += 2;
                continue;
            }
            if (d == '\n') {  // line continuation
                ++line_;
                pos_ += 2;
                continue;
            }
            s += c;
            ++pos_;
            continue;
        }
        if (c == '"') {
            ++pos_;
            return;
        }
        if (c == '\n') ++line_;
        s += c;
        ++pos_;
    }
    error("unterminated string");
}

void Lexer::lexVariable(Token& tok) {
    const std::size_t n = buf_.size();
    ++pos_;  // '$'
    tok.type = Token::Type::Variable;
    if (pos_ + 1 < n && buf_[pos_] == '{' && buf_[pos_ + 1] == '{') {
        // ${{ expr }}: an inline #eval (OpenFOAM v2012+), handed to the
        // parser as a directive carrying the expression.
        const std::size_t close = buf_.find("}}", pos_ + 2);
        if (close == std::string::npos) error("unterminated ${{ ... }}");
        tok.type = Token::Type::Directive;
        tok.text = kInlineEvalPrefix;
        tok.text.append(buf_, pos_ + 2, close - pos_ - 2);
        line_ += static_cast<int>(std::count(buf_.begin() + static_cast<std::ptrdiff_t>(pos_),
                                             buf_.begin() + static_cast<std::ptrdiff_t>(close), '\n'));
        pos_ = close + 2;
        return;
    }
    if (pos_ < n && buf_[pos_] == '{') {
        // Nested braces ("${_${FOAM_EXECUTABLE}}"): the inner text keeps
        // its own variables, expanded by the parser.
        std::size_t close = pos_ + 1;
        for (int depth = 1; close < n; ++close) {
            if (buf_[close] == '{') ++depth;
            if (buf_[close] == '}' && --depth == 0) break;
        }
        if (close >= n) error("unterminated ${...}");
        tok.text.assign(buf_, pos_ + 1, close - pos_ - 1);
        pos_ = close + 1;
        return;
    }
    Token w;
    lexWord(w, pos_);
    tok.text = std::move(w.text);
}

void Lexer::lexDirective(Token& tok) {
    const std::size_t n = buf_.size();
    ++pos_;  // '#'
    if (pos_ < n && buf_[pos_] == '{') {
        const std::size_t close = buf_.find("#}", pos_ + 1);
        if (close == std::string::npos) error("unterminated #{ ... #} block");
        tok.type = Token::Type::Verbatim;
        tok.text.assign(buf_, pos_ + 1, close - pos_ - 1);
        line_ += static_cast<int>(std::count(tok.text.begin(), tok.text.end(), '\n'));
        pos_ = close + 2;
        return;
    }
    // "# include" is read as "#include" (OpenFOAM reads the word after '#').
    while (pos_ < n && (buf_[pos_] == ' ' || buf_[pos_] == '\t')) ++pos_;
    Token w;
    lexWord(w, pos_);
    tok.type = Token::Type::Directive;
    tok.text = std::move(w.text);
}

bool Lexer::tryReadCompound(Token& tok) {
    const std::string elem = tok.text.substr(5, tok.text.size() - 6);
    if (elem == "pointConstraint" && format_.binary) return readBinaryPointConstraints(tok);
    const int nComp = componentCount(elem);
    if (nComp == 0) return false;

    // Only treat as compound if followed by a size (or an ASCII '(').
    const std::size_t savePos = pos_;
    const int saveLine = line_;
    skipWhitespaceAndComments();
    if (pos_ >= buf_.size() || !(isDigit(buf_[pos_]) || buf_[pos_] == '(')) {
        pos_ = savePos;
        line_ = saveLine;
        return false;
    }

    auto c = std::make_shared<CompoundList>();
    c->typeName = tok.text;
    c->elementType = elem;
    c->nComponents = nComp;
    // An empty list may be written as a bare size, without parentheses
    // ("List<bool> 0;", as OpenFOAM v2412 binary faceZones have).
    if (buf_[pos_] == '0') {
        std::size_t q = pos_ + 1;
        while (q < buf_.size() && (buf_[q] == ' ' || buf_[q] == '\t' || buf_[q] == '\n' || buf_[q] == '\r')) ++q;
        if (q < buf_.size() && !isDigit(buf_[q]) && buf_[q] != '(' && buf_[q] != '{' && buf_[q] != '.' &&
            buf_[q] != 'e' && buf_[q] != 'E') {
            for (std::size_t k = pos_ + 1; k < q; ++k)
                if (buf_[k] == '\n') ++line_;
            pos_ = q;
            c->isLabel = elem == "label" || elem == "bool";
            tok.type = Token::Type::Compound;
            tok.compound = std::move(c);
            return true;
        }
    }
    if (elem == "label") {
        c->isLabel = true;
        c->labels = readLabelList();
    } else if (elem == "bool") {
        c->isLabel = true;
        // bool lists: ASCII uses words/0/1; binary uses one byte per entry.
        std::int64_t count = -1;
        if (buf_[pos_] != '(') count = readListSize();
        const char open = expectOpen();
        auto readOne = [&]() -> std::int64_t {
            if (format_.binary) {
                if (pos_ >= buf_.size()) error("unexpected end of binary bool data");
                return buf_[pos_++] ? 1 : 0;
            }
            Token t;
            if (!next(t)) error("unexpected end of input in List<bool>");
            if (t.isLabel()) return t.labelValue != 0;
            if (t.isWord()) {
                const std::string& w = t.text;
                if (w == "true" || w == "on" || w == "yes" || w == "y" || w == "t") return 1;
                if (w == "false" || w == "off" || w == "no" || w == "n" || w == "f" || w == "none") return 0;
            }
            error("invalid bool value '" + t.toString() + "'");
        };
        if (open == '{') {
            const std::int64_t v = readOne();
            c->labels.assign(static_cast<std::size_t>(count), v);
            expectPunct('}');
        } else if (count >= 0) {
            c->labels.resize(static_cast<std::size_t>(count));
            for (auto& v : c->labels) v = readOne();
            expectPunct(')');
        } else {
            for (;;) {
                skipWhitespaceAndComments();
                if (pos_ < buf_.size() && buf_[pos_] == ')') {
                    ++pos_;
                    break;
                }
                c->labels.push_back(readOne());
            }
        }
    } else {
        c->data = readScalarList(nComp);
    }
    tok.type = Token::Type::Compound;
    tok.compound = std::move(c);
    return true;
}

// A binary List<pointConstraint> (pointMesh/boundary meshPoint patches):
// "N (<bytes>)" of Tuple2<label, vector>, each the label, padding to the
// scalar's alignment, three scalars, padded to the larger alignment. Read
// as a 4-component compound (count, x, y, z).
bool Lexer::readBinaryPointConstraints(Token& tok) {
    const std::size_t savePos = pos_;
    const int saveLine = line_;
    skipWhitespaceAndComments();
    if (pos_ >= buf_.size() || !isDigit(buf_[pos_])) {
        pos_ = savePos;
        line_ = saveLine;
        return false;
    }
    const std::int64_t count = readListSize();
    auto c = std::make_shared<CompoundList>();
    c->typeName = tok.text;
    c->elementType = "pointConstraint";
    c->nComponents = 4;
    if (count > 0) {
        if (expectOpen() != '(') error("binary List<pointConstraint> with a uniform value");
        const auto lb = static_cast<std::size_t>(format_.labelBytes);
        const auto sb = static_cast<std::size_t>(format_.scalarBytes);
        const std::size_t align = std::max(lb, sb);
        const std::size_t off = (lb + sb - 1) / sb * sb;
        const std::size_t size = (off + 3 * sb + align - 1) / align * align;
        if (pos_ + size * static_cast<std::size_t>(count) > buf_.size())
            error("unexpected end of binary pointConstraint data");
        c->data.resize(static_cast<std::size_t>(count) * 4);
        const std::size_t start = pos_;
        for (std::int64_t i = 0; i < count; ++i) {
            pos_ = start + static_cast<std::size_t>(i) * size;
            std::int64_t n = 0;
            readBinaryLabels(&n, 1);
            pos_ = start + static_cast<std::size_t>(i) * size + off;
            double* d = c->data.data() + 4 * i;
            d[0] = static_cast<double>(n);
            readBinaryScalars(d + 1, 3);
        }
        pos_ = start + size * static_cast<std::size_t>(count);
        expectPunct(')');
    }
    tok.type = Token::Type::Compound;
    tok.compound = std::move(c);
    return true;
}

// ---- fast list readers ------------------------------------------------------

std::int64_t Lexer::readListSize() {
    skipWhitespaceAndComments();
    const std::size_t start = pos_;
    while (pos_ < buf_.size() && isDigit(buf_[pos_])) ++pos_;
    std::int64_t n = 0;
    if (pos_ == start || !parseLabel(std::string_view(buf_.data() + start, pos_ - start), n)) {
        error("expected list size");
    }
    return n;
}

char Lexer::expectOpen() {
    skipWhitespaceAndComments();
    if (pos_ >= buf_.size()) error("unexpected end of input, expected '(' or '{'");
    const char c = buf_[pos_];
    if (c != '(' && c != '{') error(std::string("expected '(' or '{', found '") + c + "'");
    ++pos_;
    return c;
}

void Lexer::expectPunct(char c) {
    skipWhitespaceAndComments();
    if (pos_ >= buf_.size() || buf_[pos_] != c) {
        error(std::string("expected '") + c + "'" +
              (pos_ < buf_.size() ? std::string(", found '") + buf_[pos_] + "'" : ""));
    }
    ++pos_;
}

double Lexer::readAsciiScalar() {
    skipWhitespaceAndComments();
    const std::size_t start = pos_;
    const std::size_t n = buf_.size();
    while (pos_ < n) {
        const char c = buf_[pos_];
        if (isSpace(c) || c == '(' || c == ')' || c == '{' || c == '}' || c == ';') break;
        ++pos_;
    }
    double v = 0.0;
    std::string_view s(buf_.data() + start, pos_ - start);
    if (!parseScalar(s, v)) error("expected a number, found '" + std::string(s) + "'");
    return v;
}

std::int64_t Lexer::readAsciiLabel() {
    skipWhitespaceAndComments();
    const std::size_t start = pos_;
    const std::size_t n = buf_.size();
    while (pos_ < n && (isDigit(buf_[pos_]) || buf_[pos_] == '-' || buf_[pos_] == '+')) ++pos_;
    std::int64_t v = 0;
    std::string_view s(buf_.data() + start, pos_ - start);
    if (!parseLabel(s, v)) {
        error("expected an integer, found '" + std::string(buf_.data() + start, std::min<std::size_t>(16, n - start)) +
              "'");
    }
    return v;
}

void Lexer::readBinaryScalars(double* out, std::size_t count) {
    const std::size_t bytes = count * static_cast<std::size_t>(format_.scalarBytes);
    if (pos_ + bytes > buf_.size()) error("unexpected end of binary scalar data");
    const char* src = buf_.data() + pos_;
    if (format_.scalarBytes == 8) {
        std::memcpy(out, src, bytes);
    } else {
        for (std::size_t i = 0; i < count; ++i) {
            float f;
            std::memcpy(&f, src + i * 4, 4);
            out[i] = static_cast<double>(f);
        }
    }
    pos_ += bytes;
}

void Lexer::readBinaryLabels(std::int64_t* out, std::size_t count) {
    const std::size_t bytes = count * static_cast<std::size_t>(format_.labelBytes);
    if (pos_ + bytes > buf_.size()) error("unexpected end of binary label data");
    const char* src = buf_.data() + pos_;
    if (format_.labelBytes == 8) {
        std::memcpy(out, src, bytes);
    } else {
        for (std::size_t i = 0; i < count; ++i) {
            std::int32_t v;
            std::memcpy(&v, src + i * 4, 4);
            out[i] = v;
        }
    }
    pos_ += bytes;
}

std::vector<std::int64_t> Lexer::readLabelList() {
    if (!pushback_.empty()) error("internal: list read with pending tokens");
    std::vector<std::int64_t> out;
    skipWhitespaceAndComments();
    if (pos_ < buf_.size() && buf_[pos_] == '(') {
        if (format_.binary) error("binary list without size");
        ++pos_;
        for (;;) {
            skipWhitespaceAndComments();
            if (pos_ >= buf_.size()) error("unterminated list");
            if (buf_[pos_] == ')') {
                ++pos_;
                break;
            }
            out.push_back(readAsciiLabel());
        }
        return out;
    }
    const std::int64_t count = readListSize();
    // OpenFOAM writes an empty list as its size alone (e.g. the
    // neighbour file of a mesh without internal faces).
    if (count == 0) {
        skipWhitespaceAndComments();
        if (pos_ >= buf_.size() || (buf_[pos_] != '(' && buf_[pos_] != '{')) return {};
    }
    const char open = expectOpen();
    if (open == '{') {
        std::int64_t v = 0;
        if (format_.binary)
            readBinaryLabels(&v, 1);
        else
            v = readAsciiLabel();
        out.assign(static_cast<std::size_t>(count), v);
        expectPunct('}');
        return out;
    }
    out.resize(static_cast<std::size_t>(count));
    if (format_.binary) {
        if (count > 0) readBinaryLabels(out.data(), out.size());
    } else {
        for (auto& v : out) v = readAsciiLabel();
    }
    expectPunct(')');
    return out;
}

std::vector<double> Lexer::readScalarList(int nComp) {
    if (!pushback_.empty()) error("internal: list read with pending tokens");
    const std::size_t nc = static_cast<std::size_t>(nComp);
    std::vector<double> out;

    auto readAsciiElement = [&](double* dst) {
        if (nComp == 1) {
            *dst = readAsciiScalar();
            return;
        }
        expectPunct('(');
        for (std::size_t k = 0; k < nc; ++k) dst[k] = readAsciiScalar();
        expectPunct(')');
    };

    skipWhitespaceAndComments();
    if (pos_ < buf_.size() && buf_[pos_] == '(') {
        if (format_.binary) error("binary list without size");
        ++pos_;
        for (;;) {
            skipWhitespaceAndComments();
            if (pos_ >= buf_.size()) error("unterminated list");
            if (buf_[pos_] == ')') {
                ++pos_;
                break;
            }
            const std::size_t at = out.size();
            out.resize(at + nc);
            readAsciiElement(out.data() + at);
        }
        return out;
    }

    const std::int64_t count = readListSize();
    // OpenFOAM writes an empty list as its size alone (e.g. the
    // neighbour file of a mesh without internal faces).
    if (count == 0) {
        skipWhitespaceAndComments();
        if (pos_ >= buf_.size() || (buf_[pos_] != '(' && buf_[pos_] != '{')) return {};
    }
    const char open = expectOpen();
    if (open == '{') {
        std::vector<double> elem(nc);
        if (format_.binary)
            readBinaryScalars(elem.data(), nc);
        else
            readAsciiElement(elem.data());
        out.resize(static_cast<std::size_t>(count) * nc);
        for (std::size_t i = 0; i < static_cast<std::size_t>(count); ++i)
            std::copy(elem.begin(), elem.end(), out.begin() + static_cast<std::ptrdiff_t>(i * nc));
        expectPunct('}');
        return out;
    }
    out.resize(static_cast<std::size_t>(count) * nc);
    if (format_.binary) {
        if (count > 0) readBinaryScalars(out.data(), out.size());
    } else {
        for (std::size_t i = 0; i < static_cast<std::size_t>(count); ++i) readAsciiElement(out.data() + i * nc);
    }
    expectPunct(')');
    return out;
}

void Lexer::readFaceList(std::vector<std::int64_t>& offsets, std::vector<std::int64_t>& vertices) {
    if (format_.binary) error("binary faceList is not supported (OpenFOAM writes faceCompactList)");
    const std::int64_t count = readListSize();
    offsets.clear();
    vertices.clear();
    // OpenFOAM writes an empty list as its size alone (e.g. the
    // neighbour file of a mesh without internal faces).
    if (count == 0) {
        skipWhitespaceAndComments();
        if (pos_ >= buf_.size() || (buf_[pos_] != '(' && buf_[pos_] != '{')) {
            offsets.push_back(0);
            return;
        }
    }
    expectPunct('(');
    offsets.reserve(static_cast<std::size_t>(count) + 1);
    vertices.reserve(static_cast<std::size_t>(count) * 4);
    offsets.push_back(0);
    for (std::int64_t f = 0; f < count; ++f) {
        const std::int64_t nv = readListSize();
        const char open = expectOpen();
        if (open == '{') {
            const std::int64_t v = readAsciiLabel();
            for (std::int64_t k = 0; k < nv; ++k) vertices.push_back(v);
            expectPunct('}');
        } else {
            for (std::int64_t k = 0; k < nv; ++k) vertices.push_back(readAsciiLabel());
            expectPunct(')');
        }
        offsets.push_back(static_cast<std::int64_t>(vertices.size()));
    }
    expectPunct(')');
}

}  // namespace vela::io
