// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/wave_maker.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <stdexcept>

#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2 * kPi;
constexpr double kSmall = 1e-15;
inline double sqr(double x) { return x * x; }
inline double pow3(double x) { return x * sqr(x); }
double gMin(double v) { return parallel::active() ? double(parallel::min(scalar(v))) : v; }
double gMax(double v) { return parallel::active() ? double(parallel::max(scalar(v))) : v; }
std::string num(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}
}  // namespace

void WaveMaker::writeEntries(io::Dictionary& d) const {
    static const char* const names[] = {"piston", "flap", "solitary"};
    const std::string type = d.found("type") ? d.get<std::string>("type") : std::string("waveMaker");
    d.clear();
    d.setText("type", type);
    d.setText("motionType", names[static_cast<int>(motion_)]);
    d.setText("n", "(" + num(n_[0]) + " " + num(n_[1]) + " " + num(n_[2]) + ")");
    d.setText("initialDepth", num(initialDepth_));
    d.setText("wavePeriod", num(wavePeriod_));
    d.setText("waveHeight", num(waveHeight_));
    d.setText("wavePhase", num(wavePhase_));
    d.setText("waveAngle", num(waveAngle_));
    d.setText("startTime", num(startTime_));
    d.setText("rampTime", num(rampTime_));
    d.setText("secondOrder", secondOrder_ ? "1" : "0");
    d.setText("nPaddle", std::to_string(nPaddle_));
}

WaveMaker::WaveMaker(const io::Dictionary& d, const std::vector<Vec3>& points, const Vec3& g, double startTime,
                     const std::string& where) {
    const std::string m = d.get<std::string>("motionType");
    if (m == "piston")
        motion_ = Motion::piston;
    else if (m == "flap")
        motion_ = Motion::flap;
    else if (m == "solitary")
        motion_ = Motion::solitary;
    else
        throw std::runtime_error(where + ": waveMaker motionType " + m + " (piston, flap or solitary)");
    const std::vector<double> n = d.get<std::vector<double>>("n");
    if (n.size() != 3) throw std::runtime_error(where + ": waveMaker n must be a vector");
    initialDepth_ = d.get<double>("initialDepth");
    wavePeriod_ = d.get<double>("wavePeriod");
    waveHeight_ = d.get<double>("waveHeight");
    // Read but not used by OpenFOAM v1912's paddle motion.
    wavePhase_ = d.get<double>("wavePhase");
    waveAngle_ = d.getOrDefault<double>("waveAngle", 0);
    startTime_ = d.getOrDefault<double>("startTime", startTime);
    rampTime_ = d.get<double>("rampTime");
    secondOrder_ = d.getOrDefault<bool>("secondOrder", false);
    nPaddle_ = d.getOrDefault<int>("nPaddle", 1);
    // x0 (the tutorials' "reference point") is not read by v1912.
    if (const io::Entry* e = d.findEntry("x0")) e->markUsed();
    const double mn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (mn < kSmall) throw std::runtime_error(where + ": waveMaker n has zero length");
    for (int c = 0; c < 3; ++c) n_[c] = n[c] / mn;
    const double gv[3] = {double(g.x), double(g.y), double(g.z)};
    magG_ = std::sqrt(gv[0] * gv[0] + gv[1] * gv[1] + gv[2] * gv[2]);
    if (magG_ < kSmall) throw std::runtime_error(where + ": waveMaker needs gravity (constant/g)");
    {
        const double ng = n_[0] * gv[0] + n_[1] * gv[1] + n_[2] * gv[2];
        const double gh[3] = {gv[0] - n_[0] * ng, gv[1] - n_[1] * ng, gv[2] - n_[2] * ng};
        if (std::sqrt(gh[0] * gh[0] + gh[1] * gh[1] + gh[2] * gh[2]) < kSmall)
            throw std::runtime_error(where + ": waveMaker n is parallel to gravity");
    }
    waveAngle_ *= kPi / 180;
    if (nPaddle_ < 1) throw std::runtime_error(where + ": waveMaker nPaddle must be > 0");
    if (initialDepth_ == 0) throw std::runtime_error(where + ": waveMaker needs a non-zero initialDepth");

    // Extents of the patch (global frame).
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (const Vec3& p : points) {
        const double v[3] = {double(p.x), double(p.y), double(p.z)};
        for (int c = 0; c < 3; ++c) {
            lo[c] = std::min(lo[c], v[c]);
            hi[c] = std::max(hi[c], v[c]);
        }
    }
    for (int c = 0; c < 3; ++c) {
        lo[c] = gMin(lo[c]);
        hi[c] = gMax(hi[c]);
    }
    zMinGb_ = lo[2];
    xPaddle_.assign(nPaddle_, 0);
    yPaddle_.assign(nPaddle_, 0);
    const double xMid = lo[0] + 0.5 * (hi[0] - lo[0]);
    const double dy = (hi[1] - lo[1]) / double(nPaddle_);
    for (int i = 0; i < nPaddle_; ++i) {
        xPaddle_[i] = xMid;
        yPaddle_[i] = double(i) * dy + lo[1] + 0.5 * dy;
    }
    pointToPaddle_.resize(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double f = std::floor((double(points[i].y) - lo[1]) / (dy + 0.01 * dy));
        pointToPaddle_[i] = std::clamp(static_cast<int>(f), 0, nPaddle_ - 1);
    }
}

std::vector<Vec3> WaveMaker::displacement(double time, const std::vector<Vec3>& points) {
    const double t = time - startTime_;
    // Linear dispersion relation at the paddles' depth (initialDepth).
    const double depth = initialDepth_;
    const double L0 = magG_ * wavePeriod_ * wavePeriod_ / (kTwoPi);
    double L = L0;
    for (int i = 1; i <= 100; ++i) L = L0 * std::tanh(kTwoPi * depth / L);
    const double k = kTwoPi / L;
    const double kx = k * std::cos(waveAngle_), ky = k * std::sin(waveAngle_);
    const double sigma = 2 * kPi / wavePeriod_;
    const double ramp = std::max(0.0, std::min(t / rampTime_, 1.0));
    std::vector<double> motion(points.size(), -1);
    for (std::size_t i = 0; i < points.size(); ++i) {
        const int p = pointToPaddle_[i];
        const double phase = kx * xPaddle_[p] + ky * yPaddle_[p];
        const double kh = k * depth;
        double& mx = motion[i];
        switch (motion_) {
            case Motion::flap: {
                const double m1 = (4 * std::sinh(kh) / (std::sinh(2 * kh) + 2 * kh)) *
                                  (std::sinh(kh) + 1 / kh * (1 - std::cosh(kh)));
                const double stroke = waveHeight_ / m1;
                mx = 0.5 * stroke * std::sin(phase - sigma * t);
                if (secondOrder_)
                    mx += sqr(waveHeight_) / (16 * depth) * (3 * std::cosh(kh) / pow3(std::sinh(kh)) - 2 / m1) *
                          std::sin(phase - 2 * sigma * t);
                mx *= 1.0 + (double(points[i].z) - zMinGb_ - depth) / depth;
                break;
            }
            case Motion::piston: {
                const double m1 = 2 * (std::cosh(2 * kh) - 1.0) / (std::sinh(2 * kh) + 2 * kh);
                const double stroke = waveHeight_ / m1;
                mx = 0.5 * stroke * std::sin(phase - sigma * t);
                if (secondOrder_)
                    mx += +sqr(waveHeight_) / (32 * depth) * (3 * std::cosh(kh) / pow3(std::sinh(kh)) - 2.0 / m1) *
                          std::sin(phase - 2 * sigma * t);
                break;
            }
            case Motion::solitary: {
                const double kappa = std::sqrt(0.75 * waveHeight_ / pow3(depth));
                const double c = std::sqrt(magG_ * (depth + waveHeight_));
                const double stroke = std::sqrt(16 * waveHeight_ * depth / 3.0);
                const double hr = waveHeight_ / depth;
                // As v1912, the wave period is overwritten by the solitary
                // wave's duration.
                wavePeriod_ = 2.0 / (kappa * c) * (3.8 + hr);
                const double ts = -0.5 * wavePeriod_ + t;
                double th1 = 0, th2 = 0, er = 10000;
                while (er > 0.001) {
                    th2 = th1 - (th1 - kappa * c * ts + hr * std::tanh(th1)) /
                                    (1.0 + hr * (1.0 / std::cosh(th1)) * (1.0 / std::cosh(th1)));
                    er = std::abs(th1 - th2);
                    th1 = th2;
                }
                mx = waveHeight_ / (kappa * depth) * std::tanh(th1) + 0.5 * stroke;
                break;
            }
        }
    }
    std::vector<Vec3> out(points.size());
    // flap/piston: (ramp n) * motion; solitary: n * motion (no ramp).
    const double s = motion_ == Motion::solitary ? 1.0 : ramp;
    const double sn[3] = {s * n_[0], s * n_[1], s * n_[2]};
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double* a = motion_ == Motion::solitary ? n_ : sn;
        out[i] = Vec3{static_cast<scalar>(a[0] * motion[i]), static_cast<scalar>(a[1] * motion[i]),
                      static_cast<scalar>(a[2] * motion[i])};
    }
    return out;
}

}  // namespace vela::solvers
