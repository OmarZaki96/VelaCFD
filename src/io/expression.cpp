// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/expression.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

namespace vela::io {

namespace {

// A scalar or a vector (OpenFOAM's #eval expressions build vectors with
// vector(x, y, z)).
struct Val {
    bool vec = false;
    double x[3] = {0, 0, 0};
    Val() = default;
    Val(double s) { x[0] = s; }  // NOLINT(google-explicit-constructor)
    static Val vector(double a, double b, double c) {
        Val v;
        v.vec = true;
        v.x[0] = a, v.x[1] = b, v.x[2] = c;
        return v;
    }
};

class ExprParser {
public:
    explicit ExprParser(const std::string& s, const double* arg = nullptr) : s_(s), arg_(arg) {}

    Val parse() {
        const Val v = ternary();
        skip();
        if (p_ != s_.size()) fail("unexpected '" + std::string(1, s_[p_]) + "'");
        return v;
    }

private:
    const std::string& s_;
    const double* arg_;  // arg() and time() (Function1 expressions), or none
    std::size_t p_ = 0;

    [[noreturn]] void fail(const std::string& why) const {
        throw std::runtime_error("#eval: " + why + " in \"" + s_ + "\"");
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

    // Two-character operator `op` at the current position.
    bool accept2(const char* op) {
        skip();
        if (p_ + 1 < s_.size() && s_[p_] == op[0] && s_[p_ + 1] == op[1]) {
            p_ += 2;
            return true;
        }
        return false;
    }
    bool peek2(const char* op) {
        skip();
        return p_ + 1 < s_.size() && s_[p_] == op[0] && s_[p_ + 1] == op[1];
    }
    // OpenFOAM's expression grammar (C precedence): logical values are 1
    // and 0.
    Val ternary() {
        const Val c = logicalOr();
        if (!accept('?')) return c;
        const Val a = ternary();
        expect(':');
        const Val b = ternary();
        return scalarOf(c, "?:") != 0 ? a : b;
    }
    Val logicalOr() {
        Val v = logicalAnd();
        while (accept2("||")) {
            const Val b = logicalAnd();
            v = (scalarOf(v, "||") != 0 || scalarOf(b, "||") != 0) ? 1.0 : 0.0;
        }
        return v;
    }
    Val logicalAnd() {
        Val v = equality();
        while (accept2("&&")) {
            const Val b = equality();
            v = (scalarOf(v, "&&") != 0 && scalarOf(b, "&&") != 0) ? 1.0 : 0.0;
        }
        return v;
    }
    Val equality() {
        Val v = relation();
        for (;;) {
            if (accept2("==")) {
                v = scalarOf(v, "==") == scalarOf(relation(), "==") ? 1.0 : 0.0;
            } else if (accept2("!=")) {
                v = scalarOf(v, "!=") != scalarOf(relation(), "!=") ? 1.0 : 0.0;
            } else {
                return v;
            }
        }
    }
    Val relation() {
        Val v = sum();
        for (;;) {
            if (accept2("<=")) {
                v = scalarOf(v, "<=") <= scalarOf(sum(), "<=") ? 1.0 : 0.0;
            } else if (accept2(">=")) {
                v = scalarOf(v, ">=") >= scalarOf(sum(), ">=") ? 1.0 : 0.0;
            } else if (accept('<')) {
                v = scalarOf(v, "<") < scalarOf(sum(), "<") ? 1.0 : 0.0;
            } else if (accept('>')) {
                v = scalarOf(v, ">") > scalarOf(sum(), ">") ? 1.0 : 0.0;
            } else {
                return v;
            }
        }
    }

    Val add(const Val& a, const Val& b, double sign) {
        if (a.vec != b.vec) fail("adding a scalar and a vector");
        Val r = a;
        for (int k = 0; k < (a.vec ? 3 : 1); ++k) r.x[k] = a.x[k] + sign * b.x[k];
        return r;
    }
    Val mul(const Val& a, const Val& b) {
        if (a.vec && b.vec) fail("product of two vectors (use & for the dot product)");
        if (a.vec) return Val::vector(a.x[0] * b.x[0], a.x[1] * b.x[0], a.x[2] * b.x[0]);
        if (b.vec) return Val::vector(a.x[0] * b.x[0], a.x[0] * b.x[1], a.x[0] * b.x[2]);
        return a.x[0] * b.x[0];
    }
    double scalarOf(const Val& v, const char* what) {
        if (v.vec) fail(std::string("vector operand of ") + what);
        return v.x[0];
    }
    Val sum() {
        Val v = product();
        for (;;) {
            if (accept('+'))
                v = add(v, product(), 1);
            else if (accept('-'))
                v = add(v, product(), -1);
            else
                return v;
        }
    }
    Val product() {
        Val v = unary();
        for (;;) {
            if (accept('*')) {
                v = mul(v, unary());
            } else if (accept('/')) {
                const double d = scalarOf(unary(), "/");
                for (int k = 0; k < (v.vec ? 3 : 1); ++k) v.x[k] /= d;
            } else if (accept('%')) {
                v = std::fmod(scalarOf(v, "%"), scalarOf(unary(), "%"));
            } else if (!peek2("&&") && accept('&')) {
                const Val b = unary();
                if (!v.vec || !b.vec) fail("& needs two vectors");
                v = v.x[0] * b.x[0] + v.x[1] * b.x[1] + v.x[2] * b.x[2];
            } else {
                return v;
            }
        }
    }
    Val unary() {
        if (accept('-')) return mul(-1.0, unary());
        if (accept('+')) return unary();
        if (!peek2("!=") && accept('!')) return scalarOf(unary(), "!") == 0 ? 1.0 : 0.0;
        return power();
    }
    Val power() {
        const Val b = primary();
        if (accept('^')) {
            const Val e = unary();
            if (b.vec && e.vec)
                return Val::vector(b.x[1] * e.x[2] - b.x[2] * e.x[1], b.x[2] * e.x[0] - b.x[0] * e.x[2],
                                   b.x[0] * e.x[1] - b.x[1] * e.x[0]);
            return std::pow(scalarOf(b, "^"), scalarOf(e, "^"));
        }
        return b;
    }
    std::vector<Val> args() {
        std::vector<Val> a;
        expect('(');
        if (accept(')')) return a;
        do a.push_back(ternary());
        while (accept(','));
        expect(')');
        return a;
    }
    Val primary() {
        skip();
        if (p_ >= s_.size()) fail("unexpected end");
        const char c = s_[p_];
        if (c == '(') {
            ++p_;
            const Val v = ternary();
            expect(')');
            return v;
        }
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '.') {
            const char* b = s_.c_str() + p_;
            char* e = nullptr;
            const double v = std::strtod(b, &e);
            if (e == b) fail("bad number");
            p_ += static_cast<std::size_t>(e - b);
            return v;
        }
        if (std::isalpha(static_cast<unsigned char>(c)) || c == '_') {
            const std::size_t b = p_;
            while (p_ < s_.size() && (std::isalnum(static_cast<unsigned char>(s_[p_])) || s_[p_] == '_')) ++p_;
            return call(s_.substr(b, p_ - b));
        }
        fail("unexpected '" + std::string(1, c) + "'");
    }
    Val call(const std::string& f) {
        const std::vector<Val> va = args();
        auto need = [&](std::size_t n) {
            if (va.size() != n) fail(f + "() takes " + std::to_string(n) + " argument(s)");
        };
        if (f == "vector") {
            need(3);
            return Val::vector(scalarOf(va[0], "vector()"), scalarOf(va[1], "vector()"), scalarOf(va[2], "vector()"));
        }
        if ((f == "mag" || f == "magSqr") && va.size() == 1 && va[0].vec) {
            const double m2 = va[0].x[0] * va[0].x[0] + va[0].x[1] * va[0].x[1] + va[0].x[2] * va[0].x[2];
            return f == "mag" ? std::sqrt(m2) : m2;
        }
        std::vector<double> a;
        for (const Val& v : va) a.push_back(scalarOf(v, (f + "()").c_str()));
        const double pi = 3.14159265358979323846;
        if (f == "pi") return need(0), pi;
        if (arg_ && (f == "arg" || f == "time")) return need(0), *arg_;
        if (f == "sin") return need(1), std::sin(a[0]);
        if (f == "cos") return need(1), std::cos(a[0]);
        if (f == "tan") return need(1), std::tan(a[0]);
        if (f == "asin") return need(1), std::asin(a[0]);
        if (f == "acos") return need(1), std::acos(a[0]);
        if (f == "atan") return need(1), std::atan(a[0]);
        if (f == "atan2") return need(2), std::atan2(a[0], a[1]);
        if (f == "sinh") return need(1), std::sinh(a[0]);
        if (f == "cosh") return need(1), std::cosh(a[0]);
        if (f == "tanh") return need(1), std::tanh(a[0]);
        if (f == "sqrt") return need(1), std::sqrt(a[0]);
        if (f == "cbrt") return need(1), std::cbrt(a[0]);
        if (f == "exp") return need(1), std::exp(a[0]);
        if (f == "log") return need(1), std::log(a[0]);
        if (f == "log10") return need(1), std::log10(a[0]);
        if (f == "pow") return need(2), std::pow(a[0], a[1]);
        if (f == "hypot") return need(2), std::hypot(a[0], a[1]);
        if (f == "mag" || f == "abs") return need(1), std::abs(a[0]);
        if (f == "sign") return need(1), (a[0] >= 0 ? 1.0 : -1.0);
        if (f == "floor") return need(1), std::floor(a[0]);
        if (f == "ceil") return need(1), std::ceil(a[0]);
        if (f == "round") return need(1), std::round(a[0]);
        if (f == "min") return need(2), std::min(a[0], a[1]);
        if (f == "max") return need(2), std::max(a[0], a[1]);
        if (f == "degToRad") return need(1), a[0] * (pi / 180.0);
        if (f == "radToDeg") return need(1), a[0] * (180.0 / pi);
        fail("unknown function " + f + "()");
    }
};

}  // namespace

double evaluateExpression(const std::string& text) {
    const Val v = ExprParser(text).parse();
    if (v.vec) throw std::runtime_error("#eval: vector result where a scalar is expected in \"" + text + "\"");
    return v.x[0];
}

std::vector<double> evaluateExpressionValue(const std::string& text) {
    const Val v = ExprParser(text).parse();
    return v.vec ? std::vector<double>{v.x[0], v.x[1], v.x[2]} : std::vector<double>{v.x[0]};
}

std::vector<double> evaluateExpressionValue(const std::string& text, double arg) {
    const Val v = ExprParser(text, &arg).parse();
    return v.vec ? std::vector<double>{v.x[0], v.x[1], v.x[2]} : std::vector<double>{v.x[0]};
}

}  // namespace vela::io
