// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// The interpolation functions of OpenFOAM v2412's adjoint topology
// optimisation (topOInterpolationFunction): the projection of the
// regularised design field and the Brinkman sink of topOSource. Each maps
// [0, 1] onto [0, 1] with a sharpness b (a Function1 of time):
//   linear              f = x
//   tanh                f = (tanh(b eta) + tanh(b (x - eta))) / (tanh(b eta) + tanh(b (1 - eta)))
//   sinh                f = 1 - sinh(b (1 - x)) / sinh(b)
//   SIMP                f = x^b
//   exp                 f = exp(-b (1 - x)) - (1 - x) exp(-b)
//   BorrvallPetersson   f = x / (1 + b (1 - x))
//   invBP               f = x (b + 1) / (b x + 1)
// The value uses b at time 1 when the time is 0; the derivative uses the
// time as it is (v2412 does the same).

#pragma once

#include <cmath>
#include <memory>
#include <string>

#include "vela/core/tensor.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

class TopOInterpolationFunction {
public:
    enum class Kind { Linear, Tanh, Sinh, Simp, Exp, BorrvallPetersson, InvBP };

    // Reads `function` (and b, eta) from dict; `where` names the owner in a refusal.
    static TopOInterpolationFunction read(const io::Dictionary& dict, const std::string& where) {
        TopOInterpolationFunction r;
        const std::string fn = dict.get<std::string>("function");
        r.name_ = fn;
        if (fn == "linear") {
            r.kind_ = Kind::Linear;
            return r;
        }
        if (fn == "tanh")
            r.kind_ = Kind::Tanh;
        else if (fn == "sinh")
            r.kind_ = Kind::Sinh;
        else if (fn == "SIMP")
            r.kind_ = Kind::Simp;
        else if (fn == "exp")
            r.kind_ = Kind::Exp;
        else if (fn == "BorrvallPetersson")
            r.kind_ = Kind::BorrvallPetersson;
        else if (fn == "invBP")
            r.kind_ = Kind::InvBP;
        else
            io::refuse("topOInterpolationFunction " + fn, where + ": topOInterpolationFunction " + fn);
        r.b_ = std::shared_ptr<Function1<scalar>>(Function1<scalar>::New("b", dict));
        if (r.kind_ == Kind::Tanh) r.eta_ = dict.getOrDefault<scalar>("eta", scalar(0.5));
        return r;
    }

    const std::string& name() const { return name_; }
    bool isLinear() const { return kind_ == Kind::Linear; }

    // b for value(): time 0 is taken as 1.
    scalar bValue(double time) const { return b_ ? b_->value(time == 0 ? 1.0 : time) : scalar(0); }
    // b for derivative(): the time as it is.
    scalar bDerivative(double time) const { return b_ ? b_->value(time) : scalar(0); }

    scalar value(scalar x, scalar b) const {
        using std::exp;
        using std::pow;
        using std::sinh;
        using std::tanh;
        switch (kind_) {
            case Kind::Linear:
                return x;
            case Kind::Tanh:
                return (tanh(b * eta_) + tanh(b * (x - eta_))) / (tanh(b * eta_) + tanh(b * (scalar(1) - eta_)));
            case Kind::Sinh:
                return scalar(1) - sinh(b * (scalar(1) - x)) / sinh(b);
            case Kind::Simp:
                return pow(x, b);
            case Kind::Exp:
                return exp(-b * (scalar(1) - x)) - (scalar(1) - x) * exp(-b);
            case Kind::BorrvallPetersson:
                return x / (scalar(1) + b * (scalar(1) - x));
            case Kind::InvBP:
                return x * (b + 1) / (b * x + 1);
        }
        return x;
    }

    scalar derivative(scalar x, scalar b) const {
        using std::cosh;
        using std::exp;
        using std::pow;
        using std::sinh;
        using std::tanh;
        switch (kind_) {
            case Kind::Linear:
                return scalar(1);
            case Kind::Tanh: {
                const scalar th = tanh(b * (x - eta_));
                return b * (scalar(1) - th * th) / (tanh(b * eta_) + tanh(b * (scalar(1) - eta_)));
            }
            case Kind::Sinh:
                return b * cosh(b * (scalar(1) - x)) / sinh(b);
            case Kind::Simp:
                return b * pow(x, b - scalar(1));
            case Kind::Exp:
                return b * exp(-b * (scalar(1) - x)) + exp(-b);
            case Kind::BorrvallPetersson: {
                const scalar d = scalar(1) + b * (scalar(1) - x);
                return (b + scalar(1)) / (d * d);
            }
            case Kind::InvBP: {
                const scalar d = scalar(1) + b * x;
                return (b + scalar(1)) / (d * d);
            }
        }
        return scalar(1);
    }

private:
    Kind kind_ = Kind::Linear;
    std::string name_ = "linear";
    std::shared_ptr<Function1<scalar>> b_;
    scalar eta_ = scalar(0.5);
};

}  // namespace vela::fv
