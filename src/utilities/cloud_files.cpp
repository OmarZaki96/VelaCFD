// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/utilities/cloud_files.hpp"

#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities::cloud {

namespace {

// Components of an IOField element type.
int components(const std::string& type) {
    static const std::map<std::string, int> n = {{"scalar", 1},          {"vector", 3}, {"symmTensor", 6},
                                                 {"tensor", 9},          {"sphericalTensor", 1},
                                                 {"diagTensor", 3}};
    const auto it = n.find(type);
    return it == n.end() ? 0 : it->second;
}

// Element type of a field class: labelField, scalarField, ..., and the
// compact forms (<type>FieldCompactField).
bool elementOf(const std::string& cls, std::string& type, bool& compact) {
    compact = false;
    std::string c = cls;
    const std::string suffix = "FieldCompactField";
    if (c.size() > suffix.size() && c.compare(c.size() - suffix.size(), suffix.size(), suffix) == 0) {
        compact = true;
        type = c.substr(0, c.size() - suffix.size());
        return type == "label" || components(type) > 0;
    }
    // the ASCII form of a compact field: a list of lists (<type>FieldField)
    const std::string nested = "FieldField";
    if (c.size() > nested.size() && c.compare(c.size() - nested.size(), nested.size(), nested) == 0) {
        compact = true;
        type = c.substr(0, c.size() - nested.size());
        return type == "label" || components(type) > 0;
    }
    if (c.size() > 5 && c.compare(c.size() - 5, 5, "Field") == 0) {
        type = c.substr(0, c.size() - 5);
        return type == "label" || components(type) > 0;
    }
    return false;
}

// The element type of a field class (as elementOf), "" if none.
std::string typeOf(const std::string& cls) {
    std::string type;
    bool compact = false;
    return elementOf(cls, type, compact) ? type : std::string();
}

struct Cursor {
    const std::string& t;
    std::size_t i;
    std::string where;
    [[noreturn]] void fail(const std::string& what) const {
        throw std::runtime_error(where + ": " + what + " (at byte " + std::to_string(i) + ")");
    }
    void ws() {
        while (i < t.size()) {
            if (std::isspace(static_cast<unsigned char>(t[i]))) {
                ++i;
            } else if (t.compare(i, 2, "//") == 0) {
                const std::size_t e = t.find('\n', i);
                i = e == std::string::npos ? t.size() : e + 1;
            } else if (t.compare(i, 2, "/*") == 0) {
                const std::size_t e = t.find("*/", i + 2);
                i = e == std::string::npos ? t.size() : e + 2;
            } else {
                break;
            }
        }
    }
    char peek() {
        ws();
        return i < t.size() ? t[i] : '\0';
    }
    void expect(char c) {
        if (peek() != c) fail(std::string("expected '") + c + "'");
        ++i;
    }
    std::string word() {
        ws();
        const std::size_t b = i;
        while (i < t.size() && !std::isspace(static_cast<unsigned char>(t[i])) && t[i] != '(' && t[i] != ')' &&
               t[i] != '{' && t[i] != '}' && t[i] != ';')
            ++i;
        if (b == i) fail("expected a number");
        return t.substr(b, i - b);
    }
    long long label() {
        const std::string w = word();
        std::size_t used = 0;
        const long long v = std::stoll(w, &used);
        if (used != w.size()) fail("bad label '" + w + "'");
        return v;
    }
    double scalar() {
        const std::string w = word();
        // strtod, not std::stod: a subnormal value (OpenFOAM writes e.g.
        // 2e-323) is a valid number, std::stod throws out_of_range on it.
        char* end = nullptr;
        const double v = std::strtod(w.c_str(), &end);
        if (w.empty() || end != w.c_str() + w.size()) fail("bad number '" + w + "'");
        return v;
    }
    const char* raw(std::size_t n) {
        if (i + n > t.size()) fail("binary list runs past the end");
        const char* p = t.data() + i;
        i += n;
        return p;
    }
};

std::string headerValue(const std::string& text, const std::string& key) {
    const std::size_t ff = text.find("FoamFile");
    if (ff == std::string::npos) return {};
    const std::size_t close = text.find('}', ff);
    const std::string h = text.substr(ff, close - ff);
    std::size_t p = 0;
    while ((p = h.find(key, p)) != std::string::npos) {
        const bool before = p == 0 || std::isspace(static_cast<unsigned char>(h[p - 1])) || h[p - 1] == '{';
        const std::size_t a = p + key.size();
        if (before && a < h.size() && std::isspace(static_cast<unsigned char>(h[a]))) {
            std::size_t b = a;
            while (b < h.size() && std::isspace(static_cast<unsigned char>(h[b]))) ++b;
            std::size_t semi = h.find(';', b);
            if (b < h.size() && h[b] == '"') semi = h.find(';', h.find('"', b + 1));
            std::string v = h.substr(b, semi - b);
            while (!v.empty() && std::isspace(static_cast<unsigned char>(v.back()))) v.pop_back();
            if (v.size() >= 2 && v.front() == '"' && v.back() == '"') v = v.substr(1, v.size() - 2);
            return v;
        }
        p = a;
    }
    return {};
}

// Reads `n` elements of (nScalar, nLabel) into f, ASCII or binary.
// Plain lists: scalars of an element in parentheses when more than one;
// cloud lists: "(scalars) labels" (binary: "(" raw ")").
void readElements(Cursor& c, ListFile& f, std::size_t n, bool binary, bool cloudForm) {
    const int ns = f.nScalar, nl = f.nLabel;
    if (binary) {
        if (cloudForm) {
            c.expect('(');
            for (std::size_t e = 0; e < n; ++e) {
                c.expect('(');
                const char* p = c.raw(static_cast<std::size_t>(ns) * 8 + static_cast<std::size_t>(nl) * 4);
                for (int k = 0; k < ns; ++k) {
                    double v;
                    std::memcpy(&v, p + 8 * k, 8);
                    f.s.push_back(v);
                }
                for (int k = 0; k < nl; ++k) {
                    std::int32_t v;
                    std::memcpy(&v, p + 8 * ns + 4 * k, 4);
                    f.l.push_back(v);
                }
                c.expect(')');
            }
            c.expect(')');
            return;
        }
        if (n == 0) {
            // "0()" or nothing
            if (c.peek() == '(') {
                ++c.i;
                c.expect(')');
            }
            return;
        }
        if (c.peek() == '{') {
            // uniform list N{value}
            ++c.i;
            const char* p = c.raw(static_cast<std::size_t>(ns) * 8 + static_cast<std::size_t>(nl) * 4);
            c.expect('}');
            for (std::size_t e = 0; e < n; ++e) {
                for (int k = 0; k < ns; ++k) {
                    double v;
                    std::memcpy(&v, p + 8 * k, 8);
                    f.s.push_back(v);
                }
                for (int k = 0; k < nl; ++k) {
                    std::int32_t v;
                    std::memcpy(&v, p + 8 * ns + 4 * k, 4);
                    f.l.push_back(v);
                }
            }
            return;
        }
        if (c.peek() != '(') c.fail("expected '('");
        ++c.i;  // no whitespace skipping inside the raw block
        const std::size_t sz = static_cast<std::size_t>(ns) * 8 + static_cast<std::size_t>(nl) * 4;
        const char* p = c.raw(n * sz);
        for (std::size_t e = 0; e < n; ++e) {
            for (int k = 0; k < ns; ++k) {
                double v;
                std::memcpy(&v, p + e * sz + 8 * k, 8);
                f.s.push_back(v);
            }
            for (int k = 0; k < nl; ++k) {
                std::int32_t v;
                std::memcpy(&v, p + e * sz + 8 * ns + 4 * k, 4);
                f.l.push_back(v);
            }
        }
        c.expect(')');
        return;
    }
    // ASCII
    auto one = [&]() {
        const bool paren = cloudForm || ns > 1;
        if (paren) c.expect('(');
        for (int k = 0; k < ns; ++k) f.s.push_back(c.scalar());
        if (paren) c.expect(')');
        for (int k = 0; k < nl; ++k) f.l.push_back(c.label());
    };
    if (c.peek() == '{') {
        ++c.i;
        const std::size_t s0 = f.s.size(), l0 = f.l.size();
        one();
        c.expect('}');
        for (std::size_t e = 1; e < n; ++e) {
            for (int k = 0; k < ns; ++k) f.s.push_back(f.s[s0 + k]);
            for (int k = 0; k < nl; ++k) f.l.push_back(f.l[l0 + k]);
        }
        return;
    }
    c.expect('(');
    for (std::size_t e = 0; e < n; ++e) one();
    c.expect(')');
}

std::string scalarText(double v, int precision) {
    std::string s;
    io::appendScalar(s, v, precision);
    return s;
}

void appendRaw(std::string& out, const ListFile& f, std::size_t e) {
    for (int k = 0; k < f.nScalar; ++k) {
        const double v = f.s[e * f.nScalar + k];
        out.append(reinterpret_cast<const char*>(&v), 8);
    }
    for (int k = 0; k < f.nLabel; ++k) {
        const std::int32_t v = static_cast<std::int32_t>(f.l[e * f.nLabel + k]);
        out.append(reinterpret_cast<const char*>(&v), 4);
    }
}

void appendAscii(std::string& out, const ListFile& f, std::size_t e, bool cloudForm, int precision) {
    const bool paren = cloudForm || f.nScalar > 1;
    if (paren) out += '(';
    for (int k = 0; k < f.nScalar; ++k) {
        if (k) out += ' ';
        out += scalarText(f.s[e * f.nScalar + k], precision);
    }
    if (paren) out += ')';
    for (int k = 0; k < f.nLabel; ++k) {
        if (k || f.nScalar) out += ' ';
        out += std::to_string(f.l[e * f.nLabel + k]);
    }
}

std::size_t elements(const ListFile& f) {
    return f.nScalar ? f.s.size() / f.nScalar : f.nLabel ? f.l.size() / f.nLabel : 0;
}

// (v2412 binary: an IOField ends at its ")", an empty one is its size
// alone.)
void writeElements(std::string& out, const ListFile& f, std::size_t first, std::size_t n, bool binary, bool cloudForm,
                   int precision, bool esi2412 = false) {
    out += std::to_string(n);
    if (binary && esi2412 && !cloudForm) {
        if (n == 0) {
            out += "\n";
            return;
        }
        out += "\n(";
        for (std::size_t e = first; e < first + n; ++e) appendRaw(out, f, e);
        out += ")";
        return;
    }
    if (binary) {
        if (cloudForm) {
            out += "\n(\n";
            for (std::size_t e = first; e < first + n; ++e) {
                out += '(';
                appendRaw(out, f, e);
                out += ")\n";
            }
            out += ")\n";
            return;
        }
        out += "\n(";
        for (std::size_t e = first; e < first + n; ++e) appendRaw(out, f, e);
        out += ")\n";
        return;
    }
    out += "\n(\n";
    for (std::size_t e = first; e < first + n; ++e) {
        appendAscii(out, f, e, cloudForm, precision);
        out += '\n';
    }
    out += ")\n";
}

}  // namespace

std::size_t ListFile::size() const {
    if (kind == Kind::compact) return offsets.empty() ? 0 : offsets.size() - 1;
    return elements(*this);
}

bool supported(const std::string& cls, const std::string& object) {
    if (cls.rfind("Cloud<", 0) == 0) return object == "coordinates" || object == "positions";
    std::string type;
    bool compact = false;
    return elementOf(cls, type, compact);
}

std::string fileClass(const std::string& path) { return headerValue(io::readFileContents(path), "class"); }

ListFile readList(const std::string& path) { return readListText(io::readFileContents(path), path); }

ListFile readListText(const std::string& text, const std::string& path) {
    ListFile f;
    f.cls = headerValue(text, "class");
    f.object = headerValue(text, "object");
    const bool binary = headerValue(text, "format") == "binary";
    std::string arch = headerValue(text, "arch");
    if (binary && !arch.empty() && (arch.find("label=32") == std::string::npos || arch.find("scalar=64") == std::string::npos))
        throw std::runtime_error(path + ": binary arch " + arch + " (only label=32;scalar=64)");
    std::string type;
    bool compact = false;
    bool cloudForm = false;
    if (f.cls.rfind("Cloud<", 0) == 0 || f.cls == "IOPosition") {
        cloudForm = true;
        // OpenFOAM 13's positions (IOPosition) are barycentric, as
        // coordinates.
        if (f.object == "coordinates" || f.cls == "IOPosition") {
            f.kind = ListFile::Kind::coordinates;
            f.nScalar = 4;
            f.nLabel = 3;
        } else if (f.object == "positions") {
            f.kind = ListFile::Kind::positions;
            f.nScalar = 3;
            f.nLabel = 1;
        } else {
            throw std::runtime_error(path + ": cloud file " + f.object);
        }
    } else if (elementOf(f.cls, type, compact)) {
        f.kind = compact ? ListFile::Kind::compact : ListFile::Kind::plain;
        if (type == "label")
            f.nLabel = 1;
        else
            f.nScalar = components(type);
    } else {
        throw std::runtime_error(path + ": class " + f.cls + " is not a cloud field VelaCFD can split or join");
    }
    // The data follows the header.
    std::size_t start = text.find("FoamFile");
    start = text.find('}', start) + 1;
    Cursor c{text, start, path};
    const std::string nested = "FieldField";
    if (f.kind == ListFile::Kind::compact && f.cls.size() > nested.size() &&
        f.cls.compare(f.cls.size() - nested.size(), nested.size(), nested) == 0) {
        // OpenFOAM writes a compact field in ASCII as a list of lists:
        // N ( m(...) m{v} ... ).
        const std::size_t n = static_cast<std::size_t>(c.label());
        f.offsets.assign(1, 0);
        if (c.peek() == '{') c.fail("a uniform list of lists");
        c.expect('(');
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t m = static_cast<std::size_t>(c.label());
            if (m == 0) {
                if (c.peek() == '(') {
                    ++c.i;
                    c.expect(')');
                }
            } else {
                readElements(c, f, m, false, false);
            }
            f.offsets.push_back(f.offsets.back() + static_cast<long long>(m));
        }
        c.expect(')');
        return f;
    }
    if (f.kind == ListFile::Kind::compact) {
        // offsets (labels), then the values
        ListFile off;
        off.nLabel = 1;
        const std::size_t no = static_cast<std::size_t>(c.label());
        readElements(c, off, no, binary, false);
        f.offsets = off.l;
        // An empty compact field can be its empty list alone ("0()"): the
        // block OpenFOAM v2412 writes for a processor without particles in
        // a collated file.
        if (no == 0 && c.peek() == '\0') return f;
        const std::size_t nv = static_cast<std::size_t>(c.label());
        readElements(c, f, nv, binary, false);
        if (!f.offsets.empty() && static_cast<std::size_t>(f.offsets.back()) != elements(f))
            throw std::runtime_error(path + ": compact field offsets do not match its values");
        return f;
    }
    const std::size_t n = static_cast<std::size_t>(c.label());
    readElements(c, f, n, binary, cloudForm);
    return f;
}

std::string listText(const ListFile& f, const std::string& location, const io::WriteOptions& o) {
    io::WriteOptions h = o;
    h.compress = false;
    std::string cls = f.cls;
    if (f.kind == ListFile::Kind::compact) {
        // CompactIOField: binary as offsets and values
        // (<type>FieldCompactField), ASCII as a list of lists
        // (<type>FieldField).
        const std::string type = typeOf(f.cls);
        if (!type.empty()) cls = type + (o.binary ? "FieldCompactField" : "FieldField");
    }
    std::string s = io::fileHeader(cls, location, f.object, h);
    const bool cloudForm = f.kind == ListFile::Kind::coordinates || f.kind == ListFile::Kind::positions;
    const bool uniformList = f.uniformForm && !o.binary && f.kind == ListFile::Kind::plain && f.size() > 1 &&
                             std::equal(f.s.begin(), f.s.end() - f.nScalar, f.s.begin() + f.nScalar) &&
                             std::equal(f.l.begin(), f.l.end() - f.nLabel, f.l.begin() + f.nLabel);
    // OpenFOAM 13/14: positions and a uniform list follow the header after
    // one blank line (v1912 two), and a uniform list is followed by one
    // (v1912 two).
    const bool foundation = io::foundationDialect() && (cloudForm || uniformList);
    // v2412's binary cloud files: no blank line before the particles, and
    // IOFields as writeElements says.
    const bool esi = o.binary && !io::foundationDialect() && io::esiVersion() >= 2412;
    // (OpenFOAM 13's IOPosition: no blank line either)
    if (!foundation && !(esi && cloudForm)) s += '\n';
    if (f.kind == ListFile::Kind::compact && !o.binary) {
        const std::size_t n = f.size();
        s += std::to_string(n) + "\n(\n";
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t a = static_cast<std::size_t>(f.offsets[k]), b = static_cast<std::size_t>(f.offsets[k + 1]);
            s += std::to_string(b - a) + "(";
            for (std::size_t e = a; e < b; ++e) {
                if (e > a) s += ' ';
                appendAscii(s, f, e, false, o.precision);
            }
            s += ")\n";
        }
        s += ")\n";
    } else if (f.kind == ListFile::Kind::compact) {
        ListFile off;
        off.nLabel = 1;
        off.l = f.offsets.empty() ? std::vector<long long>{0} : f.offsets;
        writeElements(s, off, 0, off.l.size(), o.binary, false, o.precision, esi);
        if (esi) s += '\n';
        writeElements(s, f, 0, elements(f), o.binary, false, o.precision, esi);
    } else if (uniformList) {
        std::string one;
        appendAscii(one, f, 0, false, o.precision);
        s += std::to_string(f.size()) + "{" + one + "}\n";
        if (foundation) return s + io::fileFooter().substr(1);
    } else if (f.uniformForm && !o.binary && f.kind == ListFile::Kind::plain && f.size() <= 10) {
        // (UList's ASCII form: up to 10 contiguous elements on one line,
        // without the blank line and the newline the long form has)
        if (!s.empty() && s.back() == '\n') s.pop_back();
        s += std::to_string(f.size()) + "(";
        for (std::size_t k = 0; k < f.size(); ++k) {
            if (k) s += ' ';
            appendAscii(s, f, k, false, o.precision);
        }
        s += ")";
    } else {
        writeElements(s, f, 0, elements(f), o.binary, cloudForm, o.precision, esi);
    }
    s += io::fileFooter();
    return s;
}

void writeList(const std::string& path, const ListFile& f, const std::string& location, const io::WriteOptions& o) {
    io::writeFileContents(path, listText(f, location, o), o.compress);
}

ListFile emptyLike(const ListFile& f) {
    ListFile e;
    e.kind = f.kind;
    e.cls = f.cls;
    e.object = f.object;
    e.nScalar = f.nScalar;
    e.nLabel = f.nLabel;
    if (f.kind == ListFile::Kind::compact) e.offsets = {0};
    return e;
}

void appendElement(ListFile& to, const ListFile& from, std::size_t i) {
    auto copy = [&](std::size_t e) {
        for (int k = 0; k < from.nScalar; ++k) to.s.push_back(from.s[e * from.nScalar + k]);
        for (int k = 0; k < from.nLabel; ++k) to.l.push_back(from.l[e * from.nLabel + k]);
    };
    if (from.kind == ListFile::Kind::compact) {
        if (to.offsets.empty()) to.offsets = {0};
        const long long a = from.offsets[i], b = from.offsets[i + 1];
        for (long long e = a; e < b; ++e) copy(static_cast<std::size_t>(e));
        to.offsets.push_back(to.offsets.back() + (b - a));
        return;
    }
    copy(i);
}

}  // namespace vela::utilities::cloud
