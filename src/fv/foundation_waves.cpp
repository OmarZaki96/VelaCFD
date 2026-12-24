// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's wave library (vela/fv/foundation_waves.hpp). The linear
// (Airy) wave and the second and fifth order Stokes corrections of Fenton
// (1985) and the first order solitary wave, each evaluated in the order of
// operations OpenFOAM 13 uses, so the results agree to the last bit. Wave
// lengths given as a period are found by bisection on the model's celerity
// (52 halvings, as OpenFOAM 13).

#include "vela/fv/foundation_waves.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <utility>

#include "vela/core/host_parallel.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/token.hpp"

namespace vela::fv::waves13 {

namespace {

constexpr double kPi = 3.14159265358979323846;
const double kGreat = 1.0 / DBL_EPSILON;  // OpenFOAM 13 great

inline double sqr(double s) { return s * s; }
inline double pow3(double s) { return s * sqr(s); }
inline double pow4(double s) { return sqr(sqr(s)); }
inline double pow5(double s) { return s * pow4(s); }
inline double pow6(double s) { return pow3(sqr(s)); }

[[noreturn]] void refuse(const std::string& msg) { io::refuse("waves", msg); }

struct V2 {
    double x = 0, y = 0;
};

// ------------------------------------------------------------ Function1

// The Function1 forms the wave tutorials use: a constant (bare value,
// `constant X`, `uniform X`) or an inline `table ((x y) ...)` clamped at its
// ends, evaluated as OpenFOAM 13's Table (y = 0 + w0 y0 + w1 y1).
struct Fn {
    int nc = 1;
    bool table = false;
    std::vector<double> c;                // constant (nc values)
    std::vector<double> xs;               // table abscissae
    std::vector<std::vector<double>> ys;  // table values

    std::vector<double> value(double x) const {
        if (!table) return c;
        std::vector<double> y(static_cast<std::size_t>(nc), 0.0);
        const std::size_t n = xs.size();
        auto add = [&](double w, std::size_t i) {
            for (int k = 0; k < nc; ++k) y[static_cast<std::size_t>(k)] += w * ys[i][static_cast<std::size_t>(k)];
        };
        // linearInterpolationWeights: the last sample below x.
        if (x <= xs.front()) {
            add(1.0, 0);
        } else if (x >= xs.back()) {
            // findLower gives the interval below the last sample (f = 1)
            // when x is the last sample, else the last value.
            if (x == xs.back() && n > 1) {
                const double f = (x - xs[n - 2]) / (xs[n - 1] - xs[n - 2]);
                add(1 - f, n - 2);
                add(f, n - 1);
            } else {
                add(1.0, n - 1);
            }
        } else {
            std::size_t i = 0;
            while (i + 1 < n && xs[i + 1] < x) ++i;
            const double f = (x - xs[i]) / (xs[i + 1] - xs[i]);
            add(1 - f, i);
            add(f, i + 1);
        }
        return y;
    }
    double scalarValue(double x) const { return table ? value(x)[0] : c[0]; }
    // Integral from x1 to x2 (constants only): (x2 - x1) value.
    std::vector<double> integral(double x1, double x2, const std::string& where) const {
        if (table) refuse(where + ": a table UMean is not supported yet");
        std::vector<double> r(c.size());
        for (std::size_t k = 0; k < c.size(); ++k) r[k] = (x2 - x1) * c[k];
        return r;
    }
};

double num(const io::Token& t, const std::string& where) {
    if (t.type == io::Token::Type::Label) return static_cast<double>(t.labelValue);
    if (t.type == io::Token::Type::Scalar) return t.scalarValue;
    refuse(where + ": expected a number");
}

// Reads nc numbers (a bare number or "(a b c)") starting at tokens[i].
std::vector<double> readValue(const io::TokenList& tk, std::size_t& i, int nc, const std::string& where) {
    std::vector<double> v;
    if (nc == 1) {
        if (i >= tk.size()) refuse(where + ": missing value");
        v.push_back(num(tk[i++], where));
        return v;
    }
    if (i >= tk.size() || !tk[i].isPunct('(')) refuse(where + ": expected a vector");
    ++i;
    for (int k = 0; k < nc; ++k) {
        if (i >= tk.size()) refuse(where + ": short vector");
        v.push_back(num(tk[i++], where));
    }
    if (i >= tk.size() || !tk[i].isPunct(')')) refuse(where + ": expected ')'");
    ++i;
    return v;
}

Fn readFn(const io::Dictionary& d, const std::string& key, int nc) {
    const std::string where = d.path() + "/" + key;
    const io::Entry* e = d.findEntry(key);
    if (!e) refuse(where + ": missing");
    if (e->isDict()) refuse(where + ": Function1 sub-dictionaries are not supported yet");
    const io::TokenList& tk = e->stream();
    Fn f;
    f.nc = nc;
    std::size_t i = 0;
    if (!tk.empty() && tk[0].type == io::Token::Type::Word) {
        const std::string& w = tk[0].text;
        i = 1;
        if (w == "constant" || w == "uniform") {
            f.c = readValue(tk, i, nc, where);
        } else if (w == "table") {
            f.table = true;
            if (i >= tk.size() || !tk[i].isPunct('(')) refuse(where + ": expected a table");
            ++i;
            while (i < tk.size() && !tk[i].isPunct(')')) {
                if (!tk[i].isPunct('(')) refuse(where + ": expected a table row");
                ++i;
                f.xs.push_back(num(tk[i++], where));
                f.ys.push_back(readValue(tk, i, nc, where));
                if (i >= tk.size() || !tk[i].isPunct(')')) refuse(where + ": expected ')'");
                ++i;
            }
            if (f.xs.empty()) refuse(where + ": empty table");
            for (std::size_t k = 1; k < f.xs.size(); ++k)
                if (!(f.xs[k] > f.xs[k - 1])) refuse(where + ": table abscissae must increase");
            ++i;
            if (d.found(key + "Coeffs") || d.found("outOfBounds"))
                refuse(where + ": table settings (outOfBounds, interpolationScheme) are not supported yet");
        } else {
            refuse(where + ": Function1 type " + w + " is not supported yet (constant and table are)");
        }
    } else {
        f.c = readValue(tk, i, nc, where);
    }
    if (i != tk.size()) refuse(where + ": unexpected entries after the value");
    return f;
}

// ------------------------------------------------------------ wave models

// AiryCoeffs of OpenFOAM 13.
struct Coeffs {
    double depth, amplitude, length, g;
    // cache(): the values below, computed once by the same expressions.
    bool cached = false, deep_ = false;
    double k_ = 0, celerity_ = 0, sinhKd_ = 0, logKGreat_[6] = {0, 0, 0, 0, 0, 0};
    Coeffs& cache() {
        k_ = 2 * kPi / length;
        cached = true;
        deep_ = depth * k() > std::log(kGreat);
        celerity_ = std::sqrt(g / k() * std::tanh(k() * depth));
        sinhKd_ = std::sinh(k() * depth);
        for (int i = 1; i < 6; ++i) logKGreat_[i] = std::log(static_cast<double>(i) * kGreat);
        return *this;
    }
    double k() const { return cached ? k_ : 2 * kPi / length; }
    bool deep() const { return cached ? deep_ : depth * k() > std::log(kGreat); }
    double celerity() const { return cached ? celerity_ : std::sqrt(g / k() * std::tanh(k() * depth)); }
    double angle(double phase, double t, double x) const { return phase + k() * (x - celerity() * t); }
    // The i-th harmonic's velocity shape at (x, z).
    V2 vi(int i, double phase, double t, const V2& xz) const {
        const double phi = angle(phase, t, xz.x);
        const double di = static_cast<double>(i);
        const double kzGreat = cached && i > 0 && i < 6 ? logKGreat_[i] : std::log(di * kGreat);
        const double kz = std::min(std::max(k() * xz.y, -kzGreat), kzGreat);
        if (deep()) {
            const double s = di * std::exp(kz);
            return {s * std::cos(di * phi), s * std::sin(di * phi)};
        }
        const double kd = k() * depth;
        const double kdz = std::max(0.0, kd + kz);
        const V2 a{std::cosh(di * kdz) * std::cos(di * phi), std::sinh(di * kdz) * std::sin(di * phi)};
        const double sk = cached ? sinhKd_ : std::sinh(kd);
        return {di * a.x / sk, di * a.y / sk};
    }
};

enum class Order { airy, stokes2, stokes5 };

double airyCelerity(const Coeffs& c) { return c.celerity(); }

double stokes2Celerity(const Coeffs& c) {
    const double kdGreat = std::log(kGreat);
    const double kd = std::min(std::max(c.k() * c.depth, -kdGreat), kdGreat);
    const double ka = c.k() * c.amplitude;
    const double S = c.deep() ? 0 : 1 / std::cosh(2 * kd);
    const double C0 = c.celerity();
    const double C2ByC0 = (2 + 7 * sqr(S)) / 4 / sqr(1 - S);
    return airyCelerity(c) + sqr(ka) * C2ByC0 * C0;
}

double stokes5Celerity(const Coeffs& c) {
    const double kdGreat = std::log(kGreat);
    const double kd = std::min(std::max(c.k() * c.depth, -kdGreat), kdGreat);
    const double ka = c.k() * c.amplitude;
    const double S = c.deep() ? 0 : 1 / std::cosh(2 * kd);
    const double C0 = c.celerity();
    const double C4ByC0 =
        1.0 / 32 / pow5(1 - S) * (4 + 32 * S - 116 * sqr(S) - 400 * pow3(S) - 71 * pow4(S) + 146 * pow5(S));
    return stokes2Celerity(c) + pow4(ka) * C4ByC0 * C0;
}

double orderCelerity(Order o, const Coeffs& c) {
    switch (o) {
        case Order::airy:
            return airyCelerity(c);
        case Order::stokes2:
            return stokes2Celerity(c);
        default:
            return stokes5Celerity(c);
    }
}

}  // namespace

class WaveModel {
public:
    virtual ~WaveModel() = default;
    virtual double elevation(double t, double x) const = 0;
    virtual V2 velocity(double t, const V2& xz) const = 0;
    virtual double celerity() const = 0;
};

namespace {

class AiryFamily : public WaveModel {
public:
    AiryFamily(const io::Dictionary& d, double g, Order o, const std::string& name, std::ostream& log, int prec)
        : order_(o), g_(g) {
        depth_ = d.getOrDefault<double>("depth", kGreat);
        amplitude_ = readFn(d, "amplitude", 1);
        const bool haveLength = d.found("length"), havePeriod = d.found("period");
        if (haveLength == havePeriod) refuse(d.path() + ": exactly one of either length or period must be specified");
        if (haveLength) {
            length_ = d.get<double>("length");
        } else {
            // Bisection on the period the model's celerity gives.
            const double period = d.get<double>("period");
            const double amp = amplitude();
            double l0 = 0, l1 = 1.5 * g * sqr(period) / (2 * kPi);
            const int n = static_cast<int>(std::ceil(std::log2(1 / DBL_EPSILON)));
            for (int i = 0; i < n; ++i) {
                const double l = (l0 + l1) / 2;
                const double tt = l / orderCelerity(o, Coeffs{depth_, amp, l, g});
                (tt < period ? l0 : l1) = l;
            }
            length_ = (l0 + l1) / 2;
        }
        phase_ = d.get<double>("phase");
        c0_ = Coeffs{depth_, amplitude(), length_, g_};
        c0_.cache();
        const double c = orderCelerity(o, coeffs());
        std::ostringstream os;
        os << std::setprecision(prec) << "waveModel: " << name << ": period = " << length_ / c
           << ", length = " << length_ << "\n";
        log << os.str();
    }

    double elevation(double t, double x) const override {
        switch (order_) {
            case Order::airy:
                return airyElevation(t, x);
            case Order::stokes2:
                return stokes2Elevation(t, x);
            default:
                return stokes5Elevation(t, x);
        }
    }
    V2 velocity(double t, const V2& xz) const override {
        switch (order_) {
            case Order::airy:
                return airyVelocity(t, xz);
            case Order::stokes2:
                return stokes2Velocity(t, xz);
            default:
                return stokes5Velocity(t, xz);
        }
    }

    double celerity() const override { return orderCelerity(order_, coeffs()); }

private:
    Order order_;
    double g_, depth_ = 0, length_ = 0, phase_ = 0;
    Fn amplitude_;
    Coeffs c0_{0, 0, 0, 0};  // the coefficients (time-independent), cached

    double amplitude(double t) const { return amplitude_.scalarValue(t); }
    double amplitude() const { return amplitude_.scalarValue(kGreat); }
    const Coeffs& coeffs() const { return c0_; }
    double airyC() const { return airyCelerity(coeffs()); }

    double airyElevation(double t, double x) const { return amplitude(t) * std::cos(coeffs().angle(phase_, t, x)); }
    V2 airyVelocity(double t, const V2& xz) const {
        const double ka = coeffs().k() * amplitude(t);
        const double s = airyC() * ka;
        const V2 v = coeffs().vi(1, phase_, t, xz);
        return {s * v.x, s * v.y};
    }

    double stokes2Elevation(double t, double x) const {
        const Coeffs c = coeffs();
        const double kdGreat = std::log(kGreat);
        const double kd = std::min(std::max(c.k() * depth_, -kdGreat), kdGreat);
        const double ka = c.k() * amplitude(t);
        const double T = c.deep() ? 1 : std::tanh(kd);
        const double B22 = (3 / sqr(T) - 1) / T / 4;
        return airyElevation(t, x) + (1 / c.k()) * sqr(ka) * B22 * std::cos(2 * c.angle(phase_, t, x));
    }
    V2 stokes2Velocity(double t, const V2& xz) const {
        const Coeffs c = coeffs();
        const double kdGreat = std::log(kGreat);
        const double kd = std::min(std::max(c.k() * depth_, -kdGreat), kdGreat);
        const double ka = c.k() * amplitude(t);
        const double A22ByA11 = c.deep() ? 0 : 0.375 / pow3(std::sinh(kd));
        const V2 a = airyVelocity(t, xz);
        const double s = airyC() * sqr(ka) * A22ByA11;
        const V2 v2 = c.vi(2, phase_, t, xz);
        return {a.x + s * v2.x, a.y + s * v2.y};
    }

    double stokes5Elevation(double t, double x) const {
        const Coeffs c = coeffs();
        const double kdGreat = std::log(kGreat);
        const double kd = std::min(std::max(c.k() * depth_, -kdGreat), kdGreat);
        const double ka = c.k() * amplitude(t);
        const double S = c.deep() ? 0 : 1 / std::cosh(2 * kd);
        const double T = c.deep() ? 1 : std::tanh(kd);
        const double B31 = -3.0 / 8 / pow3(1 - S) * (1 + 3 * S + 3 * sqr(S) + 2 * pow3(S));
        const double B42 = 1.0 / 6 / T / (3 + 2 * S) / pow4(1 - S) *
                           (6 - 26 * S - 182 * sqr(S) - 204 * pow3(S) - 25 * pow4(S) + 26 * pow5(S));
        const double B44 = 1.0 / 24 / T / (3 + 2 * S) / pow4(1 - S) *
                           (24 + 92 * S + 122 * sqr(S) + 66 * pow3(S) + 67 * pow4(S) + 34 * pow5(S));
        const double B53 = 9.0 / 128 / (3 + 2 * S) / (4 + S) / pow6(1 - S) *
                           (132 + 17 * S - 2216 * sqr(S) - 5897 * pow3(S) - 6292 * pow4(S) - 2687 * pow5(S) +
                            194 * pow6(S) + 467 * S * pow6(S) + 82 * sqr(pow4(S)));
        const double B55 = 5.0 / 384 / (3 + 2 * S) / (4 + S) / pow6(1 - S) *
                           (300 + 1579 * S + 3176 * sqr(S) + 2949 * pow3(S) + 1188 * pow4(S) + 675 * pow5(S) +
                            1326 * pow6(S) + 827 * S * pow6(S) + 130 * sqr(pow4(S)));
        const double phi = c.angle(phase_, t, x);
        const double t3 = pow3(ka) * B31 * (std::cos(phi) - std::cos(3 * phi));
        const double t4 = pow4(ka) * (B42 * std::cos(2 * phi) + B44 * std::cos(4 * phi));
        const double t5 = pow5(ka) * (-(B53 + B55) * std::cos(phi) + B53 * std::cos(3 * phi) + B55 * std::cos(5 * phi));
        return stokes2Elevation(t, x) + (1 / c.k()) * (t3 + t4 + t5);
    }
    V2 stokes5Velocity(double t, const V2& xz) const {
        const Coeffs c = coeffs();
        const double kdGreat = std::log(kGreat);
        const double kd = std::min(std::max(c.k() * depth_, -kdGreat), kdGreat);
        const double ka = c.k() * amplitude(t);
        const double S = c.deep() ? 0 : 1 / std::cosh(2 * kd);
        const double SByA11 = c.deep() ? 0 : S * std::sinh(kd);
        const double A31 = 1.0 / 8 / pow3(1 - S) * (-4 - 20 * S + 10 * sqr(S) - 13 * pow3(S));
        const double A33 = 1.0 / 8 / pow3(1 - S) * (-2 * sqr(S) + 11 * pow3(S));
        const double A42 = SByA11 / 24 / pow5(1 - S) * (12 - 14 * S - 264 * sqr(S) - 45 * pow3(S) - 13 * pow4(S));
        const double A44 =
            SByA11 / 48 / (3 + 2 * S) / pow5(1 - S) * (10 * sqr(S) - 174 * pow3(S) + 291 * pow4(S) + 278 * pow5(S));
        const double A51 = 1.0 / 64 / (3 + 2 * S) / (4 + S) / pow6(1 - S) *
                           (-1184 + 32 * S + 13232 * sqr(S) + 21712 * pow3(S) + 20940 * pow4(S) + 12554 * pow5(S) -
                            500 * pow6(S) - 3341 * S * pow6(S) - 670 * sqr(pow4(S)));
        const double A53 =
            1.0 / 32 / (3 + 2 * S) / pow6(1 - S) *
            (4 * S + 105 * sqr(S) + 198 * pow3(S) - 1376 * pow4(S) - 1302 * pow5(S) - 117 * pow6(S) + 58 * S * pow6(S));
        const double A55 =
            1.0 / 64 / (3 + 2 * S) / (4 + S) / pow6(1 - S) *
            (-6 * pow3(S) + 272 * pow4(S) - 1552 * pow5(S) + 852 * pow6(S) + 2029 * S * pow6(S) + 430 * sqr(pow4(S)));
        const V2 v1 = c.vi(1, phase_, t, xz), v3 = c.vi(3, phase_, t, xz);
        const V2 v2 = c.vi(2, phase_, t, xz), v4 = c.vi(4, phase_, t, xz);
        const V2 v5 = c.vi(5, phase_, t, xz);
        const double p3 = pow3(ka), p4 = pow4(ka), p5 = pow5(ka);
        auto comp = [&](double a1, double a2, double a3, double a4, double a5) {
            const double s3 = p3 * (A31 * a1 + A33 * a3);
            const double s4 = p4 * (A42 * a2 + A44 * a4);
            const double s5 = p5 * (A51 * a1 + A53 * a3 + A55 * a5);
            return s3 + s4 + s5;
        };
        const V2 base = stokes2Velocity(t, xz);
        const double cc = airyC();
        return {base.x + cc * comp(v1.x, v2.x, v3.x, v4.x, v5.x), base.y + cc * comp(v1.y, v2.y, v3.y, v4.y, v5.y)};
    }
};

class Solitary : public WaveModel {
public:
    Solitary(const io::Dictionary& d, double g) : g_(g) {
        depth_ = d.get<double>("depth");
        amplitude_ = d.get<double>("amplitude");
        offset_ = d.get<double>("offset");
    }
    double elevation(double t, double x) const override { return amplitude_ * Pi(t, x); }
    V2 velocity(double t, const V2& xz) const override {
        const double A = alpha();
        const double Z = std::max(0.0, 1 + xz.y / depth_);
        const double P = Pi(t, xz.x);
        const double u = A / 4 * ((4 + 2 * A - 6 * A * sqr(Z)) * P + (-7 * A + 9 * A * sqr(Z)) * sqr(P));
        const double w = A * Z * depth_ * k() * std::tanh(parameter(t, xz.x)) *
                         ((2 + A - A * sqr(Z)) * P + (-7 * A + 3 * A * sqr(Z)) * sqr(P));
        const double c = celerity();
        return {c * u, c * w};
    }
    double celerity() const override { return std::sqrt(g_ * depth_ / (1 - alpha())); }

private:
    double g_, depth_ = 0, amplitude_ = 0, offset_ = 0;
    double k() const { return std::sqrt(0.75 * amplitude_ / pow3(depth_)); }
    double alpha() const { return amplitude_ / depth_; }
    double parameter(double t, double x) const { return k() * (x - offset_ - celerity() * t); }
    double Pi(double t, double x) const {
        const double clip = std::log(kGreat);
        return 1 / sqr(std::cosh(std::max(-clip, std::min(clip, parameter(t, x)))));
    }
};

}  // namespace

// ------------------------------------------------------------ superposition

struct WaveSuperposition::Impl {
    P3 g, origin, direction;
    std::vector<std::unique_ptr<WaveModel>> models;
    std::vector<double> angles;
    Fn UMean, scale, crossScale;
    bool haveScale = false, haveCross = false, heightAboveWave = false;

    struct Frame {
        P3 r0, r1, r2;  // rows of axes
        P3 drift;
    };

    static double dot(const P3& a, const P3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

    Frame frame(double t) const {
        const double magG = std::sqrt(g.x * g.x + g.y * g.y + g.z * g.z);
        const P3 gHat{g.x / magG, g.y / magG, g.z / magG};
        const double gd = dot(gHat, direction);
        const P3 dSurf{direction.x - gHat.x * gd, direction.y - gHat.y * gd, direction.z - gHat.z * gd};
        const double magDSurf = std::sqrt(dot(dSurf, dSurf));
        const P3 h{direction.x / magDSurf, direction.y / magDSurf, direction.z / magDSurf};
        const P3 mg{-gHat.x, -gHat.y, -gHat.z};
        Frame f;
        f.r0 = h;
        f.r1 = P3{mg.y * h.z - mg.z * h.y, mg.z * h.x - mg.x * h.z, mg.x * h.y - mg.y * h.x};
        f.r2 = mg;
        const std::vector<double> I = UMean.integral(0, t, "waveProperties/UMean");
        const P3 Iv{I[0], I[1], I[2]};
        const P3 n0{-f.r0.x, -f.r0.y, -f.r0.z}, n1{-f.r1.x, -f.r1.y, -f.r1.z}, n2{-f.r2.x, -f.r2.y, -f.r2.z};
        f.drift = P3{dot(n0, Iv), dot(n1, Iv), dot(n2, Iv)};
        return f;
    }
    static P3 local(const Frame& f, const P3& p, const P3& o) {
        const P3 d{p.x - o.x, p.y - o.y, p.z - o.z};
        return P3{dot(f.r0, d), dot(f.r1, d), dot(f.r2, d)};
    }
    double scaleAt(double x, double y) const {
        double r = 1;
        if (haveScale) r *= scale.scalarValue(x);
        if (haveCross) r *= crossScale.scalarValue(y);
        return r;
    }
    double elevation(double t, const P3& drift, double x, double y) const {
        double r = 0;
        for (std::size_t w = 0; w < models.size(); ++w) {
            const double dx = std::cos(angles[w]), dy = std::sin(angles[w]);
            r += models[w]->elevation(t, dx * (drift.x + x) + dy * (drift.y + y));
        }
        return scaleAt(x, y) * r;
    }
    double height(double t, const Frame& f, const P3& xyz) const {
        return xyz.z + f.drift.z - elevation(t, f.drift, xyz.x, xyz.y);
    }
    P3 velocity(double t, const P3& drift, const P3& xyz) const {
        P3 r{0, 0, 0};
        for (std::size_t w = 0; w < models.size(); ++w) {
            const double dx = std::cos(angles[w]), dy = std::sin(angles[w]);
            const V2 xz{dx * (drift.x + xyz.x) + dy * (drift.y + xyz.y), drift.z + xyz.z};
            const V2 uw = models[w]->velocity(t, xz);
            r.x += dx * uw.x;
            r.y += dy * uw.x;
            r.z += uw.y;
        }
        const double s = scaleAt(xyz.x, xyz.y);
        return P3{s * r.x, s * r.y, s * r.z};
    }
    std::vector<P3> U(double t, const std::vector<P3>& p, bool gas) const {
        Frame f = frame(t);
        P3 r0 = f.r0, r1 = f.r1;
        if (gas) {
            r0 = P3{-r0.x, -r0.y, -r0.z};
            r1 = P3{-r1.x, -r1.y, -r1.z};
        }
        const std::vector<double> um = UMean.value(t);
        std::vector<P3> out(p.size());
        // Each point on its own: in parallel on the host.
        hostParallelFor(
            static_cast<label>(p.size()),
            [&](label ii) {
                const auto i = static_cast<std::size_t>(ii);
                P3 xyz = local(f, p[i], origin);
                if (heightAboveWave) xyz.z = height(t, f, xyz);
                if (gas) xyz.z = -xyz.z;
                const P3 v = velocity(t, f.drift, xyz);
                // v & axes: column sums over the rows.
                const P3 va{v.x * r0.x + v.y * r1.x + v.z * f.r2.x, v.x * r0.y + v.y * r1.y + v.z * f.r2.y,
                            v.x * r0.z + v.y * r1.z + v.z * f.r2.z};
                out[i] = P3{um[0] + va.x, um[1] + va.y, um[2] + va.z};
            },
            512);
        return out;
    }
};

double WaveSuperposition::maxWaveSpeed(double t) const {
    // OpenFOAM 13: |max(0, celerities) + direction & UMean(t)|.
    double c = 0;
    for (const auto& m : impl_->models) c = std::max(m->celerity(), c);
    const std::vector<double> um = impl_->UMean.value(t);
    const P3& d = impl_->direction;
    return std::abs(c + (d.x * um[0] + d.y * um[1] + d.z * um[2]));
}

WaveSuperposition::WaveSuperposition(const io::Dictionary& props, const P3& g, std::ostream& log, int precision)
    : impl_(std::make_unique<Impl>()) {
    Impl& m = *impl_;
    m.g = g;
    auto vec = [&](const std::string& key) {
        const std::vector<double> v = props.get<std::vector<double>>(key);
        if (v.size() != 3) refuse(props.path() + "/" + key + ": expected a vector");
        return P3{v[0], v[1], v[2]};
    };
    m.origin = vec("origin");
    m.direction = vec("direction");
    m.UMean = readFn(props, "UMean", 3);
    if (props.found("scale")) {
        m.scale = readFn(props, "scale", 1);
        m.haveScale = true;
    }
    if (props.found("crossScale")) {
        m.crossScale = readFn(props, "crossScale", 1);
        m.haveCross = true;
    }
    m.heightAboveWave = props.getOrDefault<bool>("heightAboveWave", false);
    const double magG = std::sqrt(g.x * g.x + g.y * g.y + g.z * g.z);

    // waves ( <type> { ... } ... )
    const io::TokenList& tk = props.lookupStream("waves");
    std::size_t i = 0;
    if (tk.empty() || !tk[0].isPunct('(')) refuse(props.path() + "/waves: expected a list");
    ++i;
    while (i < tk.size() && !tk[i].isPunct(')')) {
        if (tk[i].type != io::Token::Type::Word) refuse(props.path() + "/waves: expected a wave model name");
        const std::string type = tk[i].text;
        ++i;
        if (i >= tk.size() || !tk[i].isPunct('{')) refuse(props.path() + "/waves/" + type + ": expected a dictionary");
        const std::size_t open = i;
        int depth = 0;
        for (; i < tk.size(); ++i) {
            if (tk[i].isPunct('{')) ++depth;
            if (tk[i].isPunct('}') && --depth == 0) break;
        }
        if (i >= tk.size()) refuse(props.path() + "/waves/" + type + ": unterminated dictionary");
        const io::TokenList body(tk.begin() + static_cast<std::ptrdiff_t>(open) + 1,
                                 tk.begin() + static_cast<std::ptrdiff_t>(i));
        ++i;
        io::Dictionary wd = io::parseDictionary(io::toString(body), props.sourceName());
        wd.setName(type);
        std::unique_ptr<WaveModel> model;
        if (type == "Airy") {
            model = std::make_unique<AiryFamily>(wd, magG, Order::airy, type, log, precision);
        } else if (type == "Stokes2") {
            model = std::make_unique<AiryFamily>(wd, magG, Order::stokes2, type, log, precision);
        } else if (type == "Stokes5") {
            model = std::make_unique<AiryFamily>(wd, magG, Order::stokes5, type, log, precision);
        } else if (type == "solitary") {
            model = std::make_unique<Solitary>(wd, magG);
        } else {
            refuse(props.path() + "/waves: wave model " + type +
                   " is not supported yet (Airy, Stokes2, Stokes5 and solitary are)");
        }
        m.models.push_back(std::move(model));
        m.angles.push_back(wd.get<double>("angle"));
    }
}

WaveSuperposition::~WaveSuperposition() = default;

std::vector<double> WaveSuperposition::height(double t, const std::vector<P3>& p) const {
    const Impl::Frame f = impl_->frame(t);
    std::vector<double> out(p.size());
    hostParallelFor(
        static_cast<label>(p.size()),
        [&](label i) {
            const auto u = static_cast<std::size_t>(i);
            out[u] = impl_->height(t, f, Impl::local(f, p[u], impl_->origin));
        },
        512);
    return out;
}

std::vector<P3> WaveSuperposition::ULiquid(double t, const std::vector<P3>& p) const { return impl_->U(t, p, false); }

std::vector<P3> WaveSuperposition::UGas(double t, const std::vector<P3>& p) const { return impl_->U(t, p, true); }

}  // namespace vela::fv::waves13
