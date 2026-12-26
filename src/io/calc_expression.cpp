// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/calc_expression.hpp"

#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace vela::io {

namespace {

// A value of the expression: an integer, a scalar, a vector or a tensor
// (row-major xx xy xz yx ...).
struct CalcValue {
    enum class Kind { integer, scalar, vector, tensor } kind = Kind::scalar;
    long long i = 0;
    std::array<double, 9> v{};

    static CalcValue integer(long long n) {
        CalcValue r;
        r.kind = Kind::integer;
        r.i = n;
        r.v[0] = static_cast<double>(n);
        return r;
    }
    static CalcValue scalar(double s) {
        CalcValue r;
        r.kind = Kind::scalar;
        r.v[0] = s;
        return r;
    }
    static CalcValue vector(double x, double y, double z) {
        CalcValue r;
        r.kind = Kind::vector;
        r.v = {x, y, z, 0, 0, 0, 0, 0, 0};
        return r;
    }
    bool isNumber() const { return kind == Kind::integer || kind == Kind::scalar; }
    double s() const { return kind == Kind::integer ? static_cast<double>(i) : v[0]; }
    int size() const { return kind == Kind::vector ? 3 : kind == Kind::tensor ? 9 : 1; }
};

class CalcParser {
public:
    explicit CalcParser(const std::string& s) : s_(s) {}

    CalcValue parse() {
        CalcValue v = sum();
        skip();
        if (p_ != s_.size()) fail("unexpected '" + std::string(1, s_[p_]) + "'");
        return v;
    }

private:
    const std::string& s_;
    std::size_t p_ = 0;
    using K = CalcValue::Kind;

    [[noreturn]] void fail(const std::string& why) const {
        throw std::runtime_error("#calc: " + why + " in \"" + s_ + "\"");
    }
    void skip() {
        while (p_ < s_.size() && std::isspace(static_cast<unsigned char>(s_[p_]))) ++p_;
    }
    bool accept(char c) {
        skip();
        if (p_ < s_.size() && s_[p_] == c) {
            ++p_;
            return true;
        }
        return false;
    }
    void expect(char c) {
        if (!accept(c)) fail(std::string("expected '") + c + "'");
    }

    CalcValue add(const CalcValue& a, const CalcValue& b, double sign) {
        if (a.kind == K::integer && b.kind == K::integer) return CalcValue::integer(sign > 0 ? a.i + b.i : a.i - b.i);
        if (a.isNumber() && b.isNumber()) return CalcValue::scalar(a.s() + sign * b.s());
        if (a.kind != b.kind) fail("adding values of different types");
        CalcValue r = a;
        for (int k = 0; k < a.size(); ++k) r.v[k] = a.v[k] + sign * b.v[k];
        return r;
    }
    CalcValue scale(const CalcValue& a, double f) {
        CalcValue r = a;
        if (r.kind == K::integer) return CalcValue::scalar(a.s() * f);
        for (int k = 0; k < a.size(); ++k) r.v[k] *= f;
        return r;
    }
    CalcValue mul(const CalcValue& a, const CalcValue& b) {
        if (a.kind == K::integer && b.kind == K::integer) return CalcValue::integer(a.i * b.i);
        if (a.isNumber()) return scale(b, a.s());
        if (b.isNumber()) return scale(a, b.s());
        if (a.kind == K::tensor && b.kind == K::tensor) return dot(a, b);
        fail("'*' between a vector and a non-scalar (use & for inner products)");
    }
    CalcValue dot(const CalcValue& a, const CalcValue& b) {
        if (a.kind == K::vector && b.kind == K::vector)
            return CalcValue::scalar(a.v[0] * b.v[0] + a.v[1] * b.v[1] + a.v[2] * b.v[2]);
        if (a.kind == K::tensor && b.kind == K::vector) {
            CalcValue r = CalcValue::vector(0, 0, 0);
            for (int i = 0; i < 3; ++i)
                r.v[i] = a.v[3 * i] * b.v[0] + a.v[3 * i + 1] * b.v[1] + a.v[3 * i + 2] * b.v[2];
            return r;
        }
        if (a.kind == K::vector && b.kind == K::tensor) {
            CalcValue r = CalcValue::vector(0, 0, 0);
            for (int j = 0; j < 3; ++j) r.v[j] = a.v[0] * b.v[j] + a.v[1] * b.v[3 + j] + a.v[2] * b.v[6 + j];
            return r;
        }
        if (a.kind == K::tensor && b.kind == K::tensor) {
            CalcValue r;
            r.kind = K::tensor;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    r.v[3 * i + j] = a.v[3 * i] * b.v[j] + a.v[3 * i + 1] * b.v[3 + j] + a.v[3 * i + 2] * b.v[6 + j];
            return r;
        }
        fail("'&' needs vectors or tensors");
    }

    CalcValue sum() {
        CalcValue v = product();
        for (;;) {
            if (accept('+'))
                v = add(v, product(), 1);
            else if (accept('-'))
                v = add(v, product(), -1);
            else
                return v;
        }
    }
    CalcValue product() {
        CalcValue v = unary();
        for (;;) {
            if (accept('*')) {
                v = mul(v, unary());
            } else if (accept('/')) {
                const CalcValue d = unary();
                if (!d.isNumber()) fail("division by a non-scalar");
                if (v.kind == K::integer && d.kind == K::integer) {
                    if (d.i == 0) fail("integer division by zero");
                    v = CalcValue::integer(v.i / d.i);
                } else {
                    v = scale(v, 1.0 / d.s());
                }
            } else if (accept('&')) {
                v = dot(v, unary());
            } else {
                return v;
            }
        }
    }
    CalcValue unary() {
        if (accept('-')) {
            const CalcValue a = unary();
            return a.kind == K::integer ? CalcValue::integer(-a.i) : scale(a, -1);
        }
        if (accept('+')) return unary();
        return primary();
    }
    std::vector<CalcValue> args() {
        std::vector<CalcValue> a;
        if (accept(')')) return a;
        for (;;) {
            a.push_back(sum());
            if (accept(')')) return a;
            expect(',');
        }
    }
    double num(const CalcValue& a, const std::string& f) {
        if (!a.isNumber()) fail(f + " needs a scalar");
        return a.s();
    }
    CalcValue rotation(char axis, double w) {
        const double s = std::sin(w), c = std::cos(w);
        CalcValue r;
        r.kind = K::tensor;
        if (axis == 'x') r.v = {1, 0, 0, 0, c, -s, 0, s, c};
        if (axis == 'y') r.v = {c, 0, s, 0, 1, 0, -s, 0, c};
        if (axis == 'z') r.v = {c, -s, 0, s, c, 0, 0, 0, 1};
        return r;
    }
    CalcValue call(const std::string& f, const std::vector<CalcValue>& a) {
        const auto n = [&](std::size_t k) {
            if (a.size() != k) fail(f + " takes " + std::to_string(k) + " argument(s)");
        };
        using CV = CalcValue;
        if (f == "vector") {
            n(3);
            return CV::vector(num(a[0], f), num(a[1], f), num(a[2], f));
        }
        if (f == "scalar") {
            n(1);
            return CV::scalar(num(a[0], f));
        }
        // C++'s int(...) cast in OpenFOAM 14's #calc code: truncation, as label.
        if (f == "label" || f == "int") {
            n(1);
            return CV::integer(static_cast<long long>(num(a[0], f)));
        }
        if (f == "Rx" || f == "Ry" || f == "Rz") {
            n(1);
            return rotation(static_cast<char>(std::tolower(static_cast<unsigned char>(f[1]))), num(a[0], f));
        }
        if (f == "transform") {
            n(2);
            if (a[0].kind != K::tensor) fail("transform needs a tensor first");
            return dot(a[0], a[1]);
        }
        if (f == "cmptProduct" || f == "cmptSqr" || f == "cmptMag") {
            n(1);
            if (a[0].kind != K::vector && a[0].kind != K::tensor) return f == "cmptSqr" ? mul(a[0], a[0]) : a[0];
            if (f == "cmptProduct") {
                double p = 1;
                for (int k = 0; k < a[0].size(); ++k) p *= a[0].v[k];
                return CV::scalar(p);
            }
            CV r = a[0];
            for (int k = 0; k < r.size(); ++k) r.v[k] = f == "cmptSqr" ? r.v[k] * r.v[k] : std::fabs(r.v[k]);
            return r;
        }
        if (f == "mag" || f == "magSqr") {
            n(1);
            double m2 = 0;
            for (int k = 0; k < a[0].size(); ++k)
                m2 += a[0].kind == K::integer ? a[0].s() * a[0].s() : a[0].v[k] * a[0].v[k];
            return CV::scalar(f == "mag" ? std::sqrt(m2) : m2);
        }
        if (f == "sqr") {
            n(1);
            return mul(a[0], a[0]);
        }
        if (f == "pow" || f == "atan2" || f == "min" || f == "max") {
            n(2);
            const double x = num(a[0], f), y = num(a[1], f);
            if (f == "min" || f == "max") {
                if (a[0].kind == K::integer && a[1].kind == K::integer)
                    return CV::integer(f == "min" ? std::min(a[0].i, a[1].i) : std::max(a[0].i, a[1].i));
                return CV::scalar(f == "min" ? std::min(x, y) : std::max(x, y));
            }
            return CV::scalar(f == "pow" ? std::pow(x, y) : std::atan2(x, y));
        }
        n(1);
        const double x = num(a[0], f);
        if (f == "sqrt") return CV::scalar(std::sqrt(x));
        if (f == "sin") return CV::scalar(std::sin(x));
        if (f == "cos") return CV::scalar(std::cos(x));
        if (f == "tan") return CV::scalar(std::tan(x));
        if (f == "asin") return CV::scalar(std::asin(x));
        if (f == "acos") return CV::scalar(std::acos(x));
        if (f == "atan") return CV::scalar(std::atan(x));
        if (f == "exp") return CV::scalar(std::exp(x));
        if (f == "log") return CV::scalar(std::log(x));
        if (f == "log10") return CV::scalar(std::log10(x));
        if (f == "ceil") return CV::scalar(std::ceil(x));
        if (f == "floor") return CV::scalar(std::floor(x));
        if (f == "round") return CV::scalar(std::round(x));
        if (f == "degToRad") return CV::scalar(x * M_PI / 180.0);
        if (f == "radToDeg") return CV::scalar(x * 180.0 / M_PI);
        if (f == "abs" || f == "fabs")
            return a[0].kind == K::integer ? CV::integer(std::llabs(a[0].i)) : CV::scalar(std::fabs(x));
        fail("unknown function " + f);
    }
    // A primary value with its component accessors: `$<vector>{c}.x()`
    // (OpenFOAM 14's #calc: vector x/y/z, tensor xx..zz).
    CalcValue primary() {
        CalcValue v = primaryValue();
        for (;;) {
            skip();
            if (p_ + 1 >= s_.size() || s_[p_] != '.' || !std::isalpha(static_cast<unsigned char>(s_[p_ + 1]))) break;
            ++p_;
            std::string id;
            while (p_ < s_.size() && std::isalpha(static_cast<unsigned char>(s_[p_]))) id += s_[p_++];
            expect('(');
            expect(')');
            static const char* const kNames[] = {"xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"};
            int k = -1;
            if (v.kind == K::vector && id.size() == 1 && id[0] >= 'x' && id[0] <= 'z') k = id[0] - 'x';
            if (v.kind == K::tensor)
                for (int j = 0; j < 9; ++j)
                    if (id == kNames[j]) k = j;
            if (k < 0) fail("no component " + id + "() of this value");
            v = CalcValue::scalar(v.v[static_cast<std::size_t>(k)]);
        }
        return v;
    }
    CalcValue primaryValue() {
        skip();
        if (p_ >= s_.size()) fail("unexpected end");
        const char c = s_[p_];
        if (c == '(') {
            ++p_;
            // "(x y z)": a vector written by a substituted $variable.
            const std::size_t save = p_;
            std::vector<double> items;
            for (;;) {
                skip();
                if (p_ < s_.size() && s_[p_] == ')') break;
                char* end = nullptr;
                const double d = std::strtod(s_.c_str() + p_, &end);
                if (end == s_.c_str() + p_) {
                    items.clear();
                    break;
                }
                items.push_back(d);
                p_ = static_cast<std::size_t>(end - s_.c_str());
            }
            if ((items.size() == 3 || items.size() == 9) && accept(')')) {
                CalcValue r;
                r.kind = items.size() == 3 ? K::vector : K::tensor;
                for (std::size_t k = 0; k < items.size(); ++k) r.v[k] = items[k];
                return r;
            }
            p_ = save;
            CalcValue v = sum();
            expect(')');
            return v;
        }
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '.') {
            const std::size_t start = p_;
            char* end = nullptr;
            const double d = std::strtod(s_.c_str() + p_, &end);
            p_ = static_cast<std::size_t>(end - s_.c_str());
            const std::string lit = s_.substr(start, p_ - start);
            if (lit.find_first_of(".eE") == std::string::npos) return CalcValue::integer(std::atoll(lit.c_str()));
            return CalcValue::scalar(d);
        }
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            std::string id;
            while (p_ < s_.size() &&
                   (std::isalnum(static_cast<unsigned char>(s_[p_])) || s_[p_] == '_' || s_[p_] == ':'))
                id += s_[p_++];
            // Foam::constant::mathematical::pi and the like.
            const std::size_t colon = id.rfind("::");
            const std::string base = colon == std::string::npos ? id : id.substr(colon + 2);
            if (accept('(')) return call(base, args());
            if (base == "pi") return CalcValue::scalar(M_PI);
            if (base == "twoPi") return CalcValue::scalar(2 * M_PI);
            if (base == "piByTwo") return CalcValue::scalar(0.5 * M_PI);
            fail("unknown name " + id);
        }
        fail("unexpected '" + std::string(1, c) + "'");
    }
};

std::string writeNumber(double x, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, x);
    return buf;
}

}  // namespace

std::string evaluateCalc(const std::string& text, int precision) {
    const CalcValue v = CalcParser(text).parse();
    switch (v.kind) {
        case CalcValue::Kind::integer:
            return std::to_string(v.i);
        case CalcValue::Kind::scalar:
            return writeNumber(v.v[0], precision);
        default: {
            std::string out = "(";
            for (int k = 0; k < v.size(); ++k) out += (k ? " " : "") + writeNumber(v.v[k], precision);
            return out + ")";
        }
    }
}

}  // namespace vela::io
