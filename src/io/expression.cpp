// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/expression.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace vela::io {

namespace {

class ExprParser {
public:
    explicit ExprParser(const std::string& s) : s_(s) {}

    double parse() {
        const double v = sum();
        skip();
        if (p_ != s_.size()) fail("unexpected '" + std::string(1, s_[p_]) + "'");
        return v;
    }

private:
    const std::string& s_;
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

    double sum() {
        double v = product();
        for (;;) {
            if (accept('+'))
                v += product();
            else if (accept('-'))
                v -= product();
            else
                return v;
        }
    }
    double product() {
        double v = unary();
        for (;;) {
            if (accept('*'))
                v *= unary();
            else if (accept('/'))
                v /= unary();
            else if (accept('%'))
                v = std::fmod(v, unary());
            else
                return v;
        }
    }
    double unary() {
        if (accept('-')) return -unary();
        if (accept('+')) return unary();
        return power();
    }
    double power() {
        const double b = primary();
        if (accept('^')) return std::pow(b, unary());
        return b;
    }
    std::vector<double> args() {
        std::vector<double> a;
        expect('(');
        if (accept(')')) return a;
        do a.push_back(sum());
        while (accept(','));
        expect(')');
        return a;
    }
    double primary() {
        skip();
        if (p_ >= s_.size()) fail("unexpected end");
        const char c = s_[p_];
        if (c == '(') {
            ++p_;
            const double v = sum();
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
    double call(const std::string& f) {
        const std::vector<double> a = args();
        auto need = [&](std::size_t n) {
            if (a.size() != n) fail(f + "() takes " + std::to_string(n) + " argument(s)");
        };
        const double pi = 3.14159265358979323846;
        if (f == "pi") return need(0), pi;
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

double evaluateExpression(const std::string& text) { return ExprParser(text).parse(); }

}  // namespace vela::io
