// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/function1.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "coded/coded_library.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/expression.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"

namespace vela::fv {

namespace {

constexpr double pi = 3.14159265358979323846;

[[noreturn]] void fail(const io::Dictionary& d, const std::string& key, const std::string& msg) {
    throw std::runtime_error(d.path() + "/" + key + ": " + msg);
}

double& argumentUnit() {
    static thread_local double seconds = 1;
    return seconds;
}

// --- value reading --------------------------------------------------------
void readOne(io::TokenStream& ts, scalar& v) {
    double x = 0;
    io::readValue(ts, x);
    v = static_cast<scalar>(x);
}
void readOne(io::TokenStream& ts, Vec3& v) { io::readValue(ts, v); }

template <class T>
T scaleBy(const T& a, scalar s) {
    return a * s;
}

// Component-wise power for polynomial terms.
scalar powCmpt(double x, const scalar& e) { return static_cast<scalar>(std::pow(x, e)); }
Vec3 powCmpt(double x, const Vec3& e) {
    return {static_cast<scalar>(std::pow(x, e.x)), static_cast<scalar>(std::pow(x, e.y)),
            static_cast<scalar>(std::pow(x, e.z))};
}
scalar mulCmpt(const scalar& a, const scalar& b) { return a * b; }
Vec3 mulCmpt(const Vec3& a, const Vec3& b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }

template <class T>
T zero() {
    return FieldTraits<T>::uniform(0);
}

// --- types -----------------------------------------------------------------
template <class T>
class ConstantF : public Function1<T> {
public:
    ConstantF(T v, std::string name) : v_(v), name_(std::move(name)) {}
    T value(double) const override { return v_; }
    std::string type() const override { return name_; }
    bool isConstant() const override { return true; }
    bool integrable() const override { return true; }
    T integrate(double x1, double x2) const override { return v_ * static_cast<scalar>(x2 - x1); }

private:
    T v_;
    std::string name_;
};

template <class T>
class TableF : public Function1<T> {
public:
    enum class Bounds { clamp, error, warn, repeat };
    TableF(std::vector<std::pair<double, T>> pts, Bounds b, bool step, std::string ctx)
        : pts_(std::move(pts)), bounds_(b), step_(step), ctx_(std::move(ctx)), foundation_(io::foundationDialect()) {
        if (pts_.empty()) throw std::runtime_error(ctx_ + ": table has no entries");
        for (std::size_t i = 1; i < pts_.size(); ++i) {
            if (!(pts_[i].first > pts_[i - 1].first))
                throw std::runtime_error(ctx_ + ": table x values must increase strictly");
        }
    }
    std::string type() const override { return "table"; }
    bool isConstant() const override { return pts_.size() == 1; }
    T value(double x) const override {
        const double x0 = pts_.front().first, x1 = pts_.back().first;
        if (pts_.size() == 1) return pts_[0].second;
        if (x < x0 || x > x1) {
            switch (bounds_) {
                case Bounds::error:
                    throw std::runtime_error(ctx_ + ": " + std::to_string(x) + " is outside the table range");
                case Bounds::repeat: {
                    const double span = x1 - x0;
                    if (foundation_) {
                        // OpenFOAM 13 Table: shifted by whole periods.
                        x -= std::floor((x - x0) / span) * span;
                    } else {
                        x = x0 + std::fmod(x - x0, span);
                        if (x < x0) x += span;
                    }
                    break;
                }
                case Bounds::clamp:
                case Bounds::warn:
                    return x < x0 ? pts_.front().second : pts_.back().second;
            }
        }
        // First point with abscissa > x.
        auto it = std::upper_bound(pts_.begin(), pts_.end(), x,
                                   [](double v, const std::pair<double, T>& p) { return v < p.first; });
        if (it == pts_.end()) return pts_.back().second;
        if (it == pts_.begin()) return pts_.front().second;
        const auto& hi = *it;
        const auto& lo = *(it - 1);
        if (step_) return lo.second;
        // OpenFOAM's linearInterpolationWeights: v1912 w0 = (x1 - x)/(x1 -
        // x0), w1 = 1 - w0; OpenFOAM 13 w1 = (x - x0)/(x1 - x0), w0 = 1 - w1;
        // value w0 y0 + w1 y1.
        scalar w0, w1;
        if (foundation_) {
            w1 = static_cast<scalar>((x - lo.first) / (hi.first - lo.first));
            w0 = scalar(1.0) - w1;
        } else {
            w0 = static_cast<scalar>((hi.first - x) / (hi.first - lo.first));
            w1 = scalar(1.0) - w0;
        }
        T v = w0 * lo.second;
        v = v + w1 * hi.second;
        return v;
    }
    bool linearTable(std::vector<double>& x, std::vector<T>& y) const override {
        if (step_ || bounds_ == Bounds::error || bounds_ == Bounds::repeat) return false;
        x.clear();
        y.clear();
        for (const auto& p : pts_) {
            x.push_back(p.first);
            y.push_back(p.second);
        }
        return true;
    }

    bool integrable() const override { return !step_; }
    // The integral of the linear interpolation; v1912 refuses limits
    // outside the table whatever outOfBounds says.
    T integrate(double a, double b) const override {
        const double x0 = pts_.front().first, x1 = pts_.back().first;
        if (a < x0 || a > x1 || b < x0 || b > x1)
            throw std::runtime_error(ctx_ + ": integrating outside the table " + std::to_string(x0) + ".." +
                                     std::to_string(x1) + " (from " + std::to_string(a) + " to " + std::to_string(b) +
                                     ") is not possible (OpenFOAM v1912 stops too)");
        if (b < a) return integrate(b, a) * scalar(-1);
        T s = zero<T>();
        for (std::size_t i = 0; i + 1 < pts_.size(); ++i) {
            const double lo = std::max(a, pts_[i].first), hi = std::min(b, pts_[i + 1].first);
            if (!(hi > lo)) continue;
            s = s + (value(lo) + value(hi)) * static_cast<scalar>(0.5 * (hi - lo));
        }
        return s;
    }

private:
    std::vector<std::pair<double, T>> pts_;
    Bounds bounds_;
    bool step_;
    std::string ctx_;
    bool foundation_ = false;  // OpenFOAM 13 weights and repeat
};

template <class T>
class PolynomialF : public Function1<T> {
public:
    explicit PolynomialF(std::vector<std::pair<T, T>> terms) : terms_(std::move(terms)) {}
    std::string type() const override { return "polynomial"; }
    T value(double x) const override {
        T s = zero<T>();
        for (const auto& [c, e] : terms_) s = s + mulCmpt(c, powCmpt(x, e));
        return s;
    }
    bool integrable() const override { return true; }
    // sum c (x2^(e+1) - x1^(e+1))/(e+1), c log(x2/x1) for e = -1 (per component).
    T integrate(double x1, double x2) const override {
        T s = zero<T>();
        for (const auto& [c, e] : terms_) {
            T t = zero<T>();
            for (int d = 0; d < FieldTraits<T>::nComponents; ++d) {
                using Tr = FieldTraits<T>;
                const double ed = static_cast<double>(Tr::cmpt(e, d));
                const double v = std::abs(ed + 1) < 1e-15 ? std::log(x2 / x1)
                                                          : (std::pow(x2, ed + 1) - std::pow(x1, ed + 1)) / (ed + 1);
                Tr::setCmpt(t, d, Tr::cmpt(c, d) * static_cast<scalar>(v));
            }
            s = s + t;
        }
        return s;
    }

private:
    std::vector<std::pair<T, T>> terms_;
};

// amplitude(t) * wave(frequency (t - t0)) * scale(t) + level(t). v2412
// adds `cosine` and `period` (instead of frequency), its cycle counted as
// (t - t0) frequency or (t - t0)/(period + VSMALL).
template <class T>
class WaveF : public Function1<T> {
public:
    enum class Kind { sine, square, cosine };
    WaveF(Kind kind, std::unique_ptr<Function1<scalar>> amplitude, std::unique_ptr<Function1<scalar>> frequency,
          std::unique_ptr<Function1<scalar>> period, double t0, double markSpace, std::unique_ptr<Function1<T>> scale,
          std::unique_ptr<Function1<T>> level)
        : kind_(kind),
          amplitude_(std::move(amplitude)),
          frequency_(std::move(frequency)),
          period_(std::move(period)),
          t0_(t0),
          markSpace_(markSpace),
          scale_(std::move(scale)),
          level_(std::move(level)) {}
    std::string type() const override {
        return kind_ == Kind::square ? "square" : kind_ == Kind::cosine ? "cosine" : "sine";
    }
    T value(double t) const override {
        double w;
        if (period_ || kind_ == Kind::cosine) {
            const double cycle = period_ ? (t - t0_) / (period_->value(t) + 1e-300) : (t - t0_) * frequency_->value(t);
            if (kind_ == Kind::square)
                w = cycle - std::floor(cycle) < markSpace_ / (1 + markSpace_) ? 1.0 : -1.0;
            else
                w = kind_ == Kind::cosine ? std::cos(2 * pi * cycle) : std::sin(2 * pi * cycle);
        } else {
            const double f = frequency_->value(t);
            if (kind_ == Kind::square) {
                const double cycles = f * (t - t0_);
                const double phase = cycles - std::floor(cycles);
                w = phase < markSpace_ / (1 + markSpace_) ? 1.0 : -1.0;
            } else {
                w = std::sin(2 * pi * f * (t - t0_));
            }
        }
        const scalar a = amplitude_->value(t) * static_cast<scalar>(w);
        return mulCmpt(scale_->value(t), FieldTraits<T>::uniform(a)) + level_->value(t);
    }
    // OpenFOAM v2606 integrates sine as cosValue(x2) - cosValue(x1) and
    // cosine as sinValue(x1) - sinValue(x2): the other wave form at the two
    // ends (amplitude scale wave + level), without the 1/(2 pi frequency)
    // factor or the level's integral. Earlier ESI releases and v1912 have
    // no integral for them.
    bool integrable() const override {
        return kind_ != Kind::square && !io::foundationDialect() && io::esiVersion() >= 2606;
    }
    T integrate(double x1, double x2) const override {
        const auto other = [&](double t) {
            const double cycle =
                frequency_ ? (t - t0_) * frequency_->value(t) : (t - t0_) / (period_->value(t) + 1e-300);
            const double w = kind_ == Kind::cosine ? std::sin(2 * pi * cycle) : std::cos(2 * pi * cycle);
            const scalar a = static_cast<scalar>(w) * amplitude_->value(t);
            return mulCmpt(scale_->value(t), FieldTraits<T>::uniform(a)) + level_->value(t);
        };
        return kind_ == Kind::cosine ? other(x1) - other(x2) : other(x2) - other(x1);
    }

private:
    Kind kind_;
    // frequency or period: Function1s of time
    std::unique_ptr<Function1<scalar>> amplitude_, frequency_, period_;
    double t0_, markSpace_;
    std::unique_ptr<Function1<T>> scale_, level_;
};

// OpenFOAM 13 sine and square: amplitude(t) wave(frequency (t - start)) +
// level(t), amplitude and level Function1s of the entry's type, frequency a
// number.
template <class T>
class FoundationWaveF : public Function1<T> {
public:
    FoundationWaveF(bool square, std::unique_ptr<Function1<T>> amplitude, double frequency, double start,
                    double markSpace, std::unique_ptr<Function1<T>> level)
        : square_(square),
          amplitude_(std::move(amplitude)),
          frequency_(frequency),
          start_(start),
          markSpace_(markSpace),
          level_(std::move(level)) {}
    std::string type() const override { return square_ ? "square" : "sine"; }
    T value(double t) const override {
        double w;
        if (square_) {
            const double markFraction = markSpace_ / (1 + markSpace_);
            const double phi = frequency_ * (t - start_);
            w = phi - std::floor(phi) < markFraction ? 1.0 : -1.0;
        } else {
            w = std::sin(2 * pi * frequency_ * (t - start_));
        }
        return scaleBy(amplitude_->value(t), static_cast<scalar>(w)) + level_->value(t);
    }
    bool integrable() const override { return !square_ && amplitude_->isConstant() && level_->integrable(); }
    T integrate(double x1, double x2) const override {
        const double phi1 = 2 * pi * frequency_ * (x1 - start_), phi2 = 2 * pi * frequency_ * (x2 - start_);
        return scaleBy(amplitude_->value(0),
                       static_cast<scalar>(-(std::cos(phi2) - std::cos(phi1)) / (2 * pi * frequency_))) +
               level_->integrate(x1, x2);
    }

private:
    bool square_;
    std::unique_ptr<Function1<T>> amplitude_;
    double frequency_, start_, markSpace_;
    std::unique_ptr<Function1<T>> level_;
};

// scale: a scalar Function1 times a Function1 of the entry's type (OpenFOAM
// Function1Types::Scale, keywords scale and value).
template <class T>
class ScaleF : public Function1<T> {
public:
    ScaleF(std::unique_ptr<Function1<scalar>> scale, std::unique_ptr<Function1<T>> value,
           std::unique_ptr<Function1<scalar>> xScale = nullptr)
        : scale_(std::move(scale)), value_(std::move(value)), xScale_(std::move(xScale)) {}
    std::string type() const override { return "scale"; }
    // OpenFOAM 13: both functions at xScale(x)*x.
    T value(double t) const override {
        const double x = xScale_ ? xScale_->value(t) * t : t;
        return scaleBy(value_->value(x), scale_->value(x));
    }
    bool isConstant() const override { return scale_->isConstant() && value_->isConstant(); }
    // OpenFOAM 13 Scale::integral (no x-scaling here): with the scale or the
    // value constant (v1912's Scale has no integral).
    bool integrable() const override {
        return io::foundationDialect() && !xScale_ &&
               ((scale_->isConstant() && value_->integrable()) || (value_->isConstant() && scale_->integrable()));
    }
    T integrate(double x1, double x2) const override {
        if (scale_->isConstant() && value_->integrable()) return scaleBy(value_->integrate(x1, x2), scale_->value(0));
        if (value_->isConstant() && scale_->integrable()) return scaleBy(value_->value(0), scale_->integrate(x1, x2));
        return Function1<T>::integrate(x1, x2);
    }

private:
    std::unique_ptr<Function1<scalar>> scale_;
    std::unique_ptr<Function1<T>> value_;
    std::unique_ptr<Function1<scalar>> xScale_;
};

// OpenFOAM 13 repeat: value(x - start - n period), n = floor((x - start)/period).
template <class T>
class RepeatF : public Function1<T> {
public:
    RepeatF(double period, double start, std::unique_ptr<Function1<T>> value)
        : period_(period), start_(start), value_(std::move(value)) {}
    std::string type() const override { return "repeat"; }
    T value(double x) const override {
        const double n = std::floor((x - start_) / period_);
        return value_->value(x - start_ - n * period_);
    }

private:
    double period_, start_;
    std::unique_ptr<Function1<T>> value_;
};

// OpenFOAM's crankConnectingRodMotion: the piston's distance below top
// dead centre at crank angle x (degrees, whatever the argument units).
template <class T>
class CrankConRodF : public Function1<T> {
public:
    CrankConRodF(double conRodLength, double stroke) : L_(conRodLength), S_(stroke) {}
    std::string type() const override { return "crankConnectingRodMotion"; }
    T value(double x) const override {
        const double a = x * pi / 180.0, h = S_ * std::sin(a) / 2;
        return FieldTraits<T>::uniform(
            static_cast<scalar>((L_ + S_ / 2) - (S_ * std::cos(a) / 2 + std::sqrt(L_ * L_ - h * h))));
    }

private:
    double L_, S_;
};

// OpenFOAM 13 squarePulse.
template <class T>
class SquarePulseF : public Function1<T> {
public:
    SquarePulseF(double start, double duration) : start_(start), duration_(duration) {}
    std::string type() const override { return "squarePulse"; }
    T value(double t) const override {
        return FieldTraits<T>::uniform(start_ < t && t < start_ + duration_ ? scalar(1) : scalar(0));
    }

private:
    double start_, duration_;
};

// OpenFOAM v2412 expression: a field expression of arg() and time() (both
// the argument).
template <class T>
class ExpressionF : public Function1<T> {
public:
    ExpressionF(std::string text, std::string where) : text_(std::move(text)), where_(std::move(where)) {}
    std::string type() const override { return "expression"; }
    T value(double t) const override {
        const std::vector<double> v = io::evaluateExpressionValue(text_, t);
        if constexpr (std::is_same_v<T, Vec3>) {
            if (v.size() != 3) throw std::runtime_error(where_ + ": the expression is not a vector");
            return Vec3{static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])};
        } else {
            if (v.size() != 1) throw std::runtime_error(where_ + ": the expression is not a scalar");
            return static_cast<scalar>(v[0]);
        }
    }

private:
    std::string text_, where_;
};

// OpenFOAM v2412 step: 1 on the closed interval [start, start + duration],
// else 0.
template <class T>
class StepF : public Function1<T> {
public:
    StepF(double start, double duration) : start_(start), duration_(duration) {}
    std::string type() const override { return "step"; }
    T value(double t) const override {
        return FieldTraits<T>::uniform(t < start_ || t > start_ + duration_ ? scalar(0) : scalar(1));
    }

private:
    double start_, duration_;
};

// Scalar ramps from 0 (t <= start) to 1 (t >= start + duration). For a
// vector entry the ramp value is applied to all components.
template <class T>
class RampF : public Function1<T> {
public:
    enum class Shape { linear, quadratic, halfCosine, quarterSine, quarterCosine, step };
    RampF(Shape s, double start, double duration, std::string name, double interval = 0)
        : shape_(s), start_(start), duration_(duration), name_(std::move(name)), interval_(interval) {}
    std::string type() const override { return name_; }
    T value(double t) const override {
        if (shape_ == Shape::step) {
            // OpenFOAM v2412 stepRamp (adjoint library): steps of
            // `interval`, floor(duration/interval) of them (at least 1).
            const double steps = std::max(std::floor(duration_ / interval_), 1.0);
            const double r = std::max(std::min((std::floor((t - start_) / interval_) + 1) / steps, 1.0), 0.0);
            return FieldTraits<T>::uniform(static_cast<scalar>(r));
        }
        const double x = std::clamp((t - start_) / duration_, 0.0, 1.0);
        double r = x;
        switch (shape_) {
            case Shape::linear:
                break;
            case Shape::quadratic:
                r = x * x;
                break;
            case Shape::halfCosine:
                r = 0.5 * (1 - std::cos(pi * x));
                break;
            case Shape::quarterSine:
                r = std::sin(0.5 * pi * x);
                break;
            case Shape::quarterCosine:
                r = 1 - std::cos(0.5 * pi * x);
                break;
            case Shape::step:
                break;
        }
        return FieldTraits<T>::uniform(static_cast<scalar>(r));
    }

private:
    Shape shape_;
    double start_, duration_;
    std::string name_;
    double interval_;
};

// "(x y)" pairs: "((0 1) (1 2))", optionally with a leading count.
// A file name of a Function1 entry: $FOAM_CASE/, <case>/, <constant>/ and
// <system>/ expand; a relative name is relative to the case (OpenFOAM's
// working directory): the directory above constant/ or system/ (also for the
// dictionaries of a region, constant/<region>/...), else two levels above the
// dictionary the entry is in; a processor directory's files are the
// complete case's.
std::string caseFile(std::string file, const io::Dictionary& owner) {
    std::string src = owner.sourceName();
    std::size_t top = std::string::npos;
    for (const char* d : {"/constant/", "/system/"}) {
        const std::size_t k = src.rfind(d);
        if (k != std::string::npos && (top == std::string::npos || k > top)) top = k;
    }
    // A field of a solver rebuilt on a new mesh, read from the snapshot of
    // its fields: relative to the case.
    const io::CaseOverlay* overlay = io::caseOverlay();
    if (overlay && !overlay->fieldDir.empty() && src.rfind(overlay->fieldDir + "/", 0) == 0) {
        src = io::notices().caseDir().empty() ? std::string(".") : io::notices().caseDir();
    } else if (src.rfind("constant/", 0) == 0 || src.rfind("system/", 0) == 0) {
        src = ".";
    } else if (top != std::string::npos) {
        src = src.substr(0, top);
    } else {
        for (int up = 0; up < 2; ++up) {
            const std::size_t k = src.find_last_of('/');
            src = k == std::string::npos ? std::string(".") : src.substr(0, k);
        }
        // A foamMultiRun region's field file (<case>/<time>/<region>/<field>)
        // is one level deeper.
        if (const std::size_t k = src.find_last_of('/'); !std::filesystem::exists(src + "/constant") &&
                                                         k != std::string::npos &&
                                                         std::filesystem::exists(src.substr(0, k) + "/constant"))
            src = src.substr(0, k);
    }
    // A decomposed run's processor directory: OpenFOAM's FOAM_CASE (and
    // its working directory) is the complete case above it.
    {
        const std::size_t k = src.find_last_of('/');
        const std::string last = k == std::string::npos ? src : src.substr(k + 1);
        if (last.rfind("processor", 0) == 0 && last.size() > 9 &&
            std::isdigit(static_cast<unsigned char>(last[last.rfind("processors", 0) == 0 ? 10 : 9])))
            src = k == std::string::npos ? std::string(".") : src.substr(0, k);
    }
    if (file.rfind("$FOAM_CASE/", 0) == 0 || file.rfind("<case>/", 0) == 0) {
        file = file.substr(file.find('/') + 1);
    } else if (file.rfind("<constant>/", 0) == 0) {
        file = "constant" + file.substr(10);
    } else if (file.rfind("<system>/", 0) == 0) {
        file = "system" + file.substr(8);
    } else if (file.size() > 1 && file[0] == '$') {
        // Other leading variables ($FOAM_TUTORIALS/... in v2412 tutorials)
        // come from the environment, as OpenFOAM's stringOps::expand does.
        const bool braced = file[1] == '{';
        const std::size_t end = braced ? file.find('}') : file.find('/');
        const std::string name =
            file.substr(braced ? 2 : 1, end == std::string::npos ? std::string::npos : end - (braced ? 2 : 1));
        const char* v = std::getenv(name.c_str());
        std::string value = v ? v : "";
        // $FOAM_TUTORIALS as OpenFOAM's bashrc sets it, from WM_PROJECT_DIR.
        if (!v && name == "FOAM_TUTORIALS")
            if (const char* w = std::getenv("WM_PROJECT_DIR")) value = std::string(w) + "/tutorials";
        if (value.empty())
            throw std::runtime_error(owner.sourceName() + ": file " + file + ": environment variable " + name +
                                     " is not set");
        file = value + (end == std::string::npos ? std::string() : file.substr(end + (braced ? 1 : 0)));
    }
    // A relative name is opened from OpenFOAM's working directory, the case
    // itself, so a decomposed run's processorN/ is not part of it.
    if (!file.empty() && file[0] != '/') {
        const std::size_t k = src.find_last_of('/');
        const std::string last = k == std::string::npos ? src : src.substr(k + 1);
        if (last.rfind("processor", 0) == 0 && last.size() > 9 && std::isdigit(static_cast<unsigned char>(last[9])))
            src = k == std::string::npos ? std::string(".") : src.substr(0, k);
    }
    if (file.empty() || file[0] != '/') file = src + "/" + file;
    return file;
}

std::string readTextFile(const std::string& file, const std::string& ctx) {
    std::ifstream is(file);
    if (!is) throw std::runtime_error(ctx + ": cannot open " + file);
    std::ostringstream ss;
    ss << is.rdbuf();
    return ss.str();
}

template <class T>
std::vector<std::pair<double, T>> readTable(io::TokenStream& ts) {
    if (!ts.eof() && ts.peek().isLabel()) ts.next();
    ts.expectPunct('(');
    std::vector<std::pair<double, T>> out;
    while (!ts.peek().isPunct(')')) {
        ts.expectPunct('(');
        double x = 0;
        io::readValue(ts, x);
        T y{};
        readOne(ts, y);
        ts.expectPunct(')');
        out.emplace_back(x, y);
    }
    ts.expectPunct(')');
    return out;
}

// OpenFOAM Foundation's foam table file with `columns (x y)`: each row is
// a tuple of items (a number or a parenthesised value); x is read from
// item `x` and the value from item `y`.
template <class T>
std::vector<std::pair<double, T>> readTableColumns(io::TokenStream& ts, std::size_t cx, std::size_t cy,
                                                   const std::string& ctx) {
    if (!ts.eof() && ts.peek().isLabel()) ts.next();
    ts.expectPunct('(');
    std::vector<std::pair<double, T>> out;
    while (!ts.peek().isPunct(')')) {
        ts.expectPunct('(');
        std::vector<io::TokenList> items;
        while (!ts.peek().isPunct(')')) {
            io::TokenList item;
            int depth = 0;
            do {
                const io::Token& t = ts.next();
                if (t.isPunct('(')) ++depth;
                if (t.isPunct(')')) --depth;
                item.push_back(t);
            } while (depth > 0);
            items.push_back(std::move(item));
        }
        ts.expectPunct(')');
        if (cx >= items.size() || cy >= items.size()) {
            throw std::runtime_error(ctx + ": table row has " + std::to_string(items.size()) +
                                     " items, fewer than the columns entry needs");
        }
        io::TokenStream xs(items[cx], ctx);
        double x = 0;
        io::readValue(xs, x);
        io::TokenStream ys(items[cy], ctx);
        T y{};
        readOne(ys, y);
        out.emplace_back(x, y);
    }
    ts.expectPunct(')');
    return out;
}

// OpenFOAM's csvFile: nHeaderLine lines skipped, then one point per line
// (x from refColumn, the components from componentColumns), split at
// `separator` (runs of it merged with mergeSeparators); reading stops at
// the first line with fewer than two fields. A relative file name is
// taken from the case directory (OpenFOAM's working directory), found two
// levels above the dictionary's file.
inline double csvNumber(const std::string& s, const std::string& ctx) {
    const char* b = s.c_str();
    char* e = nullptr;
    const double v = std::strtod(b, &e);
    if (e == b) throw std::runtime_error(ctx + ": cannot read '" + s + "' as a number");
    while (*e == ' ' || *e == '\t' || *e == '\r') ++e;
    if (*e != 0) throw std::runtime_error(ctx + ": cannot read '" + s + "' as a number");
    return v;
}

// The `file` entry of a csvFile or tableFile.
inline std::string caseFile(const io::Dictionary& coeffs, const io::Dictionary& owner) {
    return caseFile(coeffs.get<std::string>("file"), owner);
}

// OpenFOAM's tableFile: the file holds the table's list of (x value)
// pairs, read as the inline table of `table`.
template <class T>
std::vector<std::pair<double, T>> readTableFile(const io::Dictionary& coeffs, const io::Dictionary& owner,
                                                const std::string& ctx) {
    const std::string file = caseFile(coeffs, owner);
    std::ifstream is(file);
    if (!is) throw std::runtime_error(ctx + ": cannot open table file " + file);
    std::stringstream text;
    text << is.rdbuf();
    const io::TokenList toks = io::tokenize(text.str(), file);
    io::TokenStream ts(toks, ctx);
    return readTable<T>(ts);
}

template <class T>
std::vector<std::pair<double, T>> readCsv(const io::Dictionary& coeffs, const io::Dictionary& owner,
                                          const std::string& ctx) {
    const int nHeader = coeffs.get<int>("nHeaderLine");
    int refCol = 0;
    std::vector<int> cols;
    if (coeffs.found("columns")) {
        // OpenFOAM 13 `table` with `format csv`: columns (ref value) or
        // (ref (c0 c1 ..)).
        io::TokenStream ts(coeffs.lookupStream("columns"), ctx);
        ts.expectPunct('(');
        double c = 0;
        io::readValue(ts, c);
        refCol = static_cast<int>(c);
        const bool list = ts.peek().isPunct('(');
        if (list) ts.expectPunct('(');
        while (!ts.peek().isPunct(')')) {
            io::readValue(ts, c);
            cols.push_back(static_cast<int>(c));
        }
        ts.expectPunct(')');
        if (list) ts.expectPunct(')');
    } else {
        refCol = coeffs.get<int>("refColumn");
        io::TokenStream ts(coeffs.lookupStream("componentColumns"), ctx);
        if (!ts.eof() && ts.peek().isLabel()) ts.next();
        ts.expectPunct('(');
        while (!ts.peek().isPunct(')')) {
            double c = 0;
            io::readValue(ts, c);
            cols.push_back(static_cast<int>(c));
        }
        ts.expectPunct(')');
    }
    if (static_cast<int>(cols.size()) != FieldTraits<T>::nComponents)
        throw std::runtime_error(ctx + ": componentColumns needs " + std::to_string(FieldTraits<T>::nComponents) +
                                 " entries");
    const std::string sepText = coeffs.getOrDefault<std::string>("separator", ",");
    const char sep = sepText.empty() ? ',' : sepText[0];
    const bool merge = coeffs.get<bool>("mergeSeparators");
    const std::string file = caseFile(coeffs, owner);
    std::ifstream is(file);
    if (!is) throw std::runtime_error(ctx + ": cannot open CSV file " + file);
    std::string line;
    for (int i = 0; i < nHeader; ++i) std::getline(is, line);
    int nEntries = refCol;  // the reference column may follow the value's (columns (1 0))
    for (int c : cols) nEntries = std::max(nEntries, c);
    std::vector<std::pair<double, T>> out;
    while (std::getline(is, line)) {
        std::vector<std::string> f;
        std::size_t pos = 0;
        int n = 0;
        while (pos != std::string::npos && n <= nEntries) {
            if (merge)
                while (pos < line.size() && line[pos] == sep) ++pos;
            const std::size_t q = line.find(sep, pos);
            if (q == std::string::npos) {
                f.push_back(line.substr(pos));
                pos = q;
            } else {
                f.push_back(line.substr(pos, q - pos));
                pos = q + 1;
            }
            ++n;
        }
        if (f.size() <= 1) break;
        const auto at = [&](int c) -> const std::string& {
            if (c < 0 || c >= static_cast<int>(f.size()))
                throw std::runtime_error(ctx + ": " + file + " has no column " + std::to_string(c));
            return f[static_cast<std::size_t>(c)];
        };
        const double x = csvNumber(at(refCol), ctx);
        T y{};
        for (int d = 0; d < FieldTraits<T>::nComponents; ++d)
            FieldTraits<T>::setCmpt(y, d, static_cast<scalar>(csvNumber(at(cols[static_cast<std::size_t>(d)]), ctx)));
        out.emplace_back(x, y);
    }
    return out;
}

template <class T>
std::vector<std::pair<T, T>> readPolynomial(io::TokenStream& ts) {
    // OpenFOAM Foundation writes the coefficients as `List<scalar> N(...)`
    // (one compound token): the coefficients of x^0, x^1, ...
    if (!ts.eof() && ts.peek().isCompound()) {
        const io::CompoundList& l = *ts.next().compound;
        const int nc = FieldTraits<T>::nComponents;
        if (l.isLabel || l.nComponents != nc) throw std::runtime_error("polynomial: " + l.typeName + " coefficients");
        std::vector<std::pair<T, T>> out;
        for (std::size_t i = 0; i < l.size(); ++i) {
            T c{};
            for (int d = 0; d < nc; ++d) FieldTraits<T>::setCmpt(c, d, static_cast<scalar>(l.data[i * nc + d]));
            out.emplace_back(c, FieldTraits<T>::uniform(static_cast<scalar>(i)));
        }
        return out;
    }
    if (!ts.eof() && ts.peek().isLabel()) ts.next();
    ts.expectPunct('(');
    std::vector<std::pair<T, T>> out;
    if (ts.peek().isNumber()) {
        // OpenFOAM Foundation: the coefficients of x^0, x^1, ... (scalars).
        for (int i = 0; !ts.peek().isPunct(')'); ++i) {
            T c{};
            readOne(ts, c);
            out.emplace_back(c, FieldTraits<T>::uniform(static_cast<scalar>(i)));
        }
        ts.expectPunct(')');
        return out;
    }
    while (!ts.peek().isPunct(')')) {
        ts.expectPunct('(');
        T c{}, e{};
        readOne(ts, c);
        readOne(ts, e);
        ts.expectPunct(')');
        out.emplace_back(c, e);
    }
    ts.expectPunct(')');
    return out;
}

template <class T>
std::unique_ptr<Function1<T>> makeTable(std::vector<std::pair<double, T>> pts, const io::Dictionary& coeffs,
                                        const std::string& ctx, const char* defaultBounds = "clamp") {
    using B = typename TableF<T>::Bounds;
    const std::string ob = coeffs.getOrDefault<std::string>("outOfBounds", defaultBounds);
    B b;
    if (ob == "clamp")
        b = B::clamp;
    else if (ob == "error")
        b = B::error;
    else if (ob == "warn")
        b = B::warn;
    else if (ob == "repeat")
        b = B::repeat;
    else
        throw std::runtime_error(ctx + ": outOfBounds " + ob + " is not supported (clamp, error, warn, repeat)");
    const std::string is = coeffs.getOrDefault<std::string>("interpolationScheme", "linear");
    if (is != "linear" && is != "step")
        throw std::runtime_error(ctx + ": interpolationScheme " + is + " is not supported (linear, step)");
    if (coeffs.found("units")) {
        // OpenFOAM Foundation: `units ([x-unit] [value-unit])` converts the
        // table's arguments and values to SI as it is read.
        double f[2] = {1, 1};
        io::TokenStream us(coeffs.lookupStream("units"), ctx);
        us.expectPunct('(');
        for (double& fi : f) {
            us.expectPunct('[');
            std::string text;
            while (!us.eof() && !us.peek().isPunct(']')) {
                const io::Token t = us.next();
                if (t.isWord())
                    text += t.text;
                else if (t.isLabel())
                    text += std::to_string(t.labelValue);
                else if (t.isScalar())
                    text += std::to_string(t.scalarValue);
                else if (t.isPunct())
                    text += t.punct;
                text += ' ';
            }
            us.expectPunct(']');
            if (!io::unitFactor(text, fi))
                throw std::runtime_error(ctx + ": units: cannot read the unit [" + text + "]");
        }
        us.expectPunct(')');
        for (auto& [x, y] : pts) {
            x *= f[0];
            y = y * static_cast<scalar>(f[1]);
        }
    } else if (argumentUnit() != 1) {
        for (auto& pt : pts) pt.first *= argumentUnit();
    }
    return std::make_unique<TableF<T>>(std::move(pts), b, is == "step", ctx);
}

// OpenFOAM's openFoam table reader: the file holds "((x y) ...)" (an
// optional FoamFile header is skipped). $FOAM_CASE and <case> expand to the
// case directory; a relative name is taken from it (OpenFOAM's working
// directory).
template <class T>
std::vector<std::pair<double, T>> readTableFile(const io::Dictionary& coeffs, const std::string& ctx) {
    std::string file = coeffs.get<std::string>("file");
    const std::string caseDir = io::notices().caseDir().empty() ? std::string(".") : io::notices().caseDir();
    // An explicit array (nvcc cannot deduce a braced list in range-for).
    const std::array<std::pair<std::string, std::string>, 5> vars{{{"${FOAM_CASE}", caseDir},
                                                                   {"$FOAM_CASE", caseDir},
                                                                   {"<case>", caseDir},
                                                                   {"<constant>", caseDir + "/constant"},
                                                                   {"<system>", caseDir + "/system"}}};
    for (const auto& [var, dir] : vars) {
        const std::size_t at = file.find(var);
        if (at != std::string::npos) file.replace(at, var.size(), dir);
    }
    if (file.empty() || file[0] != '/') file = caseDir + "/" + file;
    std::ifstream in(file);
    if (!in) throw std::runtime_error(ctx + ": cannot read the table file " + file);
    std::stringstream ss;
    ss << in.rdbuf();
    const io::TokenList toks = io::tokenize(ss.str(), file);
    io::TokenStream ts(toks, file);
    if (!ts.eof() && ts.peek().isWord() && ts.peek().text == "FoamFile") {
        ts.next();
        int depth = 0;
        while (!ts.eof()) {
            const io::Token t = ts.next();
            if (t.isPunct('{')) ++depth;
            if (t.isPunct('}') && --depth == 0) break;
        }
    }
    std::vector<std::pair<double, T>> pts = readTable<T>(ts);
    if (pts.empty()) throw std::runtime_error(file + ": empty table");
    return pts;
}

// coded: C++ code (`code`, the body of value(x)) compiled when the case is
// read (see coded/coded_library.hpp).
template <class T>
class CodedF : public Function1<T> {
public:
    CodedF(coded::EntryFunction entry, std::string what) : entry_(entry), what_(std::move(what)) {}
    std::string type() const override { return "coded"; }
    T value(double t) const override {
        VelaCodedContext c{};
        double out[3] = {0, 0, 0};
        c.kind = VELA_CODED_FUNCTION1;
        c.nComponents = FieldTraits<T>::nComponents;
        c.value = out;
        coded::run(entry_, c, what_, t, 0, 0, 0, "");
        T v{};
        for (int k = 0; k < FieldTraits<T>::nComponents; ++k)
            FieldTraits<T>::setCmpt(v, k, static_cast<scalar>(out[k]));
        return v;
    }

private:
    coded::EntryFunction entry_;
    std::string what_;
};

template <class T>
std::unique_ptr<Function1<T>> build(const std::string& key, const std::string& type, io::TokenStream* inlineArgs,
                                    const io::Dictionary& coeffs, const io::Dictionary& owner) {
    const std::string ctx = owner.path() + "/" + key;
    auto rest = [&]() -> io::TokenStream& {
        if (!inlineArgs || inlineArgs->eof()) fail(owner, key, type + " needs a value");
        return *inlineArgs;
    };
    if (type == "coded") {
        if constexpr (FieldTraits<T>::nComponents == 1 || FieldTraits<T>::nComponents == 3) {
            coded::Source src;
            src.kind = coded::Source::Kind::function1;
            if (!coeffs.readIfPresent("name", src.name)) src.name = key;  // v2412: the entry name
            src.fieldType = FieldTraits<T>::nComponents == 1 ? "scalar" : "vector";
            src.code = coded::codeEntry(coeffs, "code");
            src.codeInclude = coded::codeEntry(coeffs, "codeInclude");
            src.localCode = coded::codeEntry(coeffs, "localCode");
            if (src.code.empty()) fail(owner, key, "coded needs code");
            io::notices().ignored(coeffs, "codeOptions",
                                  "VelaCFD compiles the code against its own interface header; compiler options "
                                  "for OpenFOAM libraries do not apply");
            io::notices().ignored(coeffs, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded code");
            src.where = ctx;
            src.caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
            return std::make_unique<CodedF<T>>(coded::load(src, std::cout), ctx);
        } else {
            fail(owner, key, "coded Function1 of this type is not supported (scalar and vector are)");
        }
    }
    if (type == "constant" || type == "uniform") {
        T v{};
        if (inlineArgs && !inlineArgs->eof()) {
            readOne(*inlineArgs, v);
            // OpenFOAM 13: `constant 1 [s/CAD]`, the value in a unit.
            if (!inlineArgs->eof() && inlineArgs->peek().isPunct('[')) {
                inlineArgs->expectPunct('[');
                std::string text;
                while (!inlineArgs->eof() && !inlineArgs->peek().isPunct(']')) {
                    const io::Token t = inlineArgs->next();
                    if (t.isWord())
                        text += t.text;
                    else if (t.isLabel())
                        text += std::to_string(t.labelValue);
                    else if (t.isScalar())
                        text += std::to_string(t.scalarValue);
                    else if (t.isPunct())
                        text += t.punct;
                    text += ' ';
                }
                inlineArgs->expectPunct(']');
                double f = 1;
                if (!io::unitFactor(text, f)) fail(owner, key, "cannot read the unit [" + text + "]");
                v = v * static_cast<scalar>(f);
            }
        } else if (coeffs.found(key) || coeffs.found("value")) {
            // Constant from a dictionary: the entry named as the function
            // (a leading word, such as `constant`, skipped), else `value`.
            io::TokenStream ts(coeffs.lookupStream(coeffs.found(key) ? key : "value"), ctx);
            if (!ts.eof() && ts.peek().isWord()) ts.next();
            readOne(ts, v);
        } else {
            fail(owner, key, type + " needs a value");
        }
        return std::make_unique<ConstantF<T>>(v, type);
    }
    if (type == "zero") return std::make_unique<ConstantF<T>>(zero<T>(), type);
    if (type == "one") return std::make_unique<ConstantF<T>>(FieldTraits<T>::uniform(1), type);
    if (type == "table") {
        if (inlineArgs && !inlineArgs->eof()) return makeTable<T>(readTable<T>(*inlineArgs), coeffs, ctx);
        if (!coeffs.found("values") && coeffs.found("file") &&
            coeffs.getOrDefault<std::string>("format", "foam") == "csv")
            return makeTable<T>(readCsv<T>(coeffs, owner, ctx), coeffs, ctx);
        if (!coeffs.found("values") && coeffs.found("file")) {
            // OpenFOAM v2412: the table list read from a file.
            const io::TokenList toks = io::tokenize(readTextFile(caseFile(coeffs.get<std::string>("file"), owner), ctx),
                                                    coeffs.get<std::string>("file"));
            io::TokenStream ts(toks, ctx);
            if (coeffs.found("columns")) {
                // OpenFOAM Foundation: the time and value columns of a tuple file.
                io::TokenStream cs(coeffs.lookupStream("columns"), ctx);
                cs.expectPunct('(');
                std::int64_t cx = 0, cy = 0;
                io::readValue(cs, cx);
                io::readValue(cs, cy);
                cs.expectPunct(')');
                if (cx < 0 || cy < 0) fail(owner, key, "columns must not be negative");
                return makeTable<T>(
                    readTableColumns<T>(ts, static_cast<std::size_t>(cx), static_cast<std::size_t>(cy), ctx), coeffs,
                    ctx);
            }
            return makeTable<T>(readTable<T>(ts), coeffs, ctx);
        }
        if (!coeffs.found("values")) fail(owner, key, "table needs a 'values' list");
        io::TokenStream ts(coeffs.lookupStream("values"), ctx);
        return makeTable<T>(readTable<T>(ts), coeffs, ctx);
    }
    if (type == "tableFile") {
        if (!coeffs.found("file")) fail(owner, key, "tableFile needs a 'file'");
        return makeTable<T>(readTableFile<T>(coeffs, ctx), coeffs, ctx);
    }
    if (type == "csvFile") return makeTable<T>(readCsv<T>(coeffs, owner, ctx), coeffs, ctx);
    if (type == "tableFile") return makeTable<T>(readTableFile<T>(coeffs, owner, ctx), coeffs, ctx);
    if (type == "polynomial") {
        if (inlineArgs && !inlineArgs->eof()) return std::make_unique<PolynomialF<T>>(readPolynomial<T>(rest()));
        if (!coeffs.found("coeffs")) fail(owner, key, "polynomial needs coefficients");
        io::TokenStream ts(coeffs.lookupStream("coeffs"), ctx);
        return std::make_unique<PolynomialF<T>>(readPolynomial<T>(ts));
    }
    if (io::foundationDialect() && (type == "sine" || type == "square")) {
        if (!coeffs.found("frequency")) fail(owner, key, type + " needs 'frequency'");
        return std::make_unique<FoundationWaveF<T>>(
            type == "square", Function1<T>::New("amplitude", coeffs), coeffs.get<double>("frequency"),
            coeffs.getOrDefault<double>("start", 0.0), coeffs.getOrDefault<double>("markSpace", 1.0),
            Function1<T>::New("level", coeffs));
    }
    if (type == "sine" || type == "square" || type == "cosine") {
        // v2412: `period` replaces `frequency` when present.
        const bool byPeriod = coeffs.found("period");
        if (!byPeriod && !coeffs.found("frequency")) fail(owner, key, type + " needs 'frequency' or 'period'");
        auto amplitude = Function1<scalar>::NewOrDefault("amplitude", coeffs, scalar(1));
        auto scale = Function1<T>::NewOrDefault("scale", coeffs, FieldTraits<T>::uniform(1));
        auto level = Function1<T>::NewOrDefault("level", coeffs, zero<T>());
        using K = typename WaveF<T>::Kind;
        const K kind = type == "square" ? K::square : type == "cosine" ? K::cosine : K::sine;
        return std::make_unique<WaveF<T>>(
            kind, std::move(amplitude), byPeriod ? nullptr : Function1<scalar>::New("frequency", coeffs),
            byPeriod ? Function1<scalar>::New("period", coeffs) : nullptr, coeffs.getOrDefault<double>("t0", 0.0),
            coeffs.getOrDefault<double>("markSpace", 1.0), std::move(scale), std::move(level));
    }
    if (type == "scale") {
        if (!coeffs.found("scale") || !coeffs.found("value")) fail(owner, key, "scale needs 'scale' and 'value'");
        std::unique_ptr<Function1<scalar>> xScale;
        if (coeffs.found("xScale")) {
            // (OpenFOAM 13 reads xScale unitless: its unit converts the
            // argument from seconds, e.g. 1 [s/CAD])
            const Function1ArgumentUnit si(1);
            xScale = Function1<scalar>::New("xScale", coeffs);
        }
        return std::make_unique<ScaleF<T>>(Function1<scalar>::New("scale", coeffs), Function1<T>::New("value", coeffs),
                                           std::move(xScale));
    }
    if (type == "repeat") {
        if (coeffs.found("period") == coeffs.found("frequency"))
            fail(owner, key, "repeat needs one of 'period' and 'frequency'");
        const double period =
            (coeffs.found("period") ? coeffs.get<double>("period") : 1 / coeffs.get<double>("frequency")) *
            argumentUnit();
        if (!(period > 0)) fail(owner, key, "repeat: the period must be positive");
        return std::make_unique<RepeatF<T>>(period, coeffs.getOrDefault<double>("start", 0.0) * argumentUnit(),
                                            Function1<T>::New("value", coeffs));
    }
    if (type == "crankConnectingRodMotion") {
        return std::make_unique<CrankConRodF<T>>(coeffs.get<double>("conRodLength"), coeffs.get<double>("stroke"));
    }
    using S = typename RampF<T>::Shape;
    const std::pair<const char*, S> ramps[] = {{"linearRamp", S::linear},
                                               {"quadraticRamp", S::quadratic},
                                               {"halfCosineRamp", S::halfCosine},
                                               {"quarterSineRamp", S::quarterSine},
                                               {"quarterCosineRamp", S::quarterCosine}};
    for (const auto& [name, shape] : ramps) {
        if (type != name) continue;
        if (!coeffs.found("duration")) fail(owner, key, type + " needs 'duration'");
        const double duration = coeffs.get<double>("duration");
        if (!(duration > 0)) fail(owner, key, type + ": duration must be positive");
        return std::make_unique<RampF<T>>(shape, coeffs.getOrDefault<double>("start", 0.0) * argumentUnit(),
                                          duration * argumentUnit(), type);
    }
    if (type == "stepRamp") {
        if (!coeffs.found("duration") || !coeffs.found("interval"))
            fail(owner, key, type + " needs 'duration' and 'interval'");
        return std::make_unique<RampF<T>>(S::step, coeffs.getOrDefault<double>("start", 0.0),
                                          coeffs.get<double>("duration"), type, coeffs.get<double>("interval"));
    }
    if (type == "squarePulse") {
        // OpenFOAM 13: 1 strictly inside (start, start + duration), else 0.
        if (!coeffs.found("duration")) fail(owner, key, type + " needs 'duration'");
        return std::make_unique<SquarePulseF<T>>(coeffs.getOrDefault<double>("start", 0.0) * argumentUnit(),
                                                 coeffs.get<double>("duration") * argumentUnit());
    }
    if (type == "expression") {
        if (!coeffs.found("expression")) fail(owner, key, "expression needs 'expression'");
        for (const char* k : {"variables", "functions", "functions<scalar>", "functions<vector>"})
            if (coeffs.found(k)) io::refuse("Function1", key + ": expression with " + k + " is not supported");
        if (const io::Entry* e = coeffs.findEntry("debug")) e->markUsed();
        // A quoted string or #{ ... #} (OpenFOAM's expressions::exprString).
        std::string text;
        {
            const io::Entry* e = coeffs.findEntry("expression");
            io::TokenStream ts(e->stream(), coeffs.path() + "/expression");
            const io::Token t = ts.next();
            if (!(t.isString() || t.isWord() || t.type == io::Token::Type::Verbatim) || !ts.eof())
                fail(owner, key, "expression must be a string or #{ ... #}");
            text = t.text;
            e->markUsed();
        }
        (void)io::evaluateExpressionValue(text, 0.0);  // syntax check
        return std::make_unique<ExpressionF<T>>(std::move(text), key);
    }
    if (type == "step") {
        if (!coeffs.found("duration")) fail(owner, key, type + " needs 'duration'");
        return std::make_unique<StepF<T>>(coeffs.getOrDefault<double>("start", 0.0), coeffs.get<double>("duration"));
    }
    std::string list;
    for (const auto& s : supportedFunction1Types()) list += (list.empty() ? "" : ", ") + s;
    fail(owner, key, "Function1 type '" + type + "' is not supported (supported: " + list + ")");
}

}  // namespace

Function1ArgumentUnit::Function1ArgumentUnit(double seconds) : previous_(argumentUnit()) { argumentUnit() = seconds; }
Function1ArgumentUnit::~Function1ArgumentUnit() { argumentUnit() = previous_; }
double Function1ArgumentUnit::seconds() { return argumentUnit(); }

std::vector<std::string> supportedFunction1Types() {
    return {"constant",
            "uniform",
            "zero",
            "one",
            "table",
            "tableFile",
            "csvFile",
            "tableFile",
            "polynomial",
            "sine",
            "coded",
            "cosine",
            "square",
            "scale",
            "linearRamp",
            "squarePulse",
            "repeat",
            "crankConnectingRodMotion",
            "step",
            "expression",
            "quadraticRamp",
            "halfCosineRamp",
            "quarterSineRamp",
            "quarterCosineRamp",
            "stepRamp"};
}

template <class T>
std::unique_ptr<Function1<T>> Function1<T>::New(const std::string& key, const io::Dictionary& dict) {
    const io::Entry* e = dict.findEntry(key);
    if (!e) fail(dict, key, "missing entry");
    if (e->isDict()) {
        const io::Dictionary& d = e->dict();
        if (!d.found("type")) fail(dict, key, "Function1 dictionary needs a 'type'");
        return build<T>(key, d.get<std::string>("type"), nullptr, d, dict);
    }
    io::TokenStream ts(e->stream(), dict.path() + "/" + key);
    if (ts.eof()) fail(dict, key, "empty entry");
    // A plain value is a constant.
    if (ts.peek().isNumber() || ts.peek().isPunct('(')) {
        T v{};
        readOne(ts, v);
        ts.expectEnd();
        return std::make_unique<ConstantF<T>>(v, "constant");
    }
    if (!ts.peek().isWord()) fail(dict, key, "expected a Function1 type or value");
    const std::string type = ts.next().text;
    // Coefficients: "<key>Coeffs" if present, else the enclosing dictionary.
    // OpenFOAM 14 no longer reads <key>Coeffs: always the enclosing one.
    const io::Dictionary* coeffs = io::foundation14Case() ? nullptr : dict.findDict(key + "Coeffs");
    auto f = build<T>(key, type, &ts, coeffs ? *coeffs : dict, dict);
    if (!ts.eof()) fail(dict, key, "unexpected tokens after the " + type + " definition");
    return f;
}

template <class T>
std::unique_ptr<Function1<T>> Function1<T>::NewOrDefault(const std::string& key, const io::Dictionary& dict,
                                                         const T& deflt) {
    if (!dict.found(key)) return std::make_unique<ConstantF<T>>(deflt, "constant");
    return New(key, dict);
}

template <class T>
T Function1<T>::integrate(double, double) const {
    throw std::runtime_error("Function1 " + type() + ": integration is not implemented (nor in OpenFOAM v1912)");
}

template <class T>
std::unique_ptr<Function1<T>> Function1<T>::InterpolationTable(const io::Dictionary& dict) {
    if (!dict.found("file")) fail(dict, "file", "missing entry");
    const std::string reader = dict.getOrDefault<std::string>("readerType", "openFoam");
    if (reader != "openFoam") fail(dict, "readerType", reader + " (openFoam is supported)");
    const std::string ctx = dict.path();
    return makeTable<T>(readTableFile<T>(dict, ctx), dict, ctx, "warn");
}

template class Function1<scalar>;
template class Function1<Vec3>;

}  // namespace vela::fv
