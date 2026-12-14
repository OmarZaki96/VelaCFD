// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Wave generation/absorption models (vela/fv/wave_models.hpp). The
// formulas follow the published wave theories as OpenFOAM v1912 evaluates
// them, term by term in the same order, so the face values agree to the
// last bit: Stokes first, second and fifth order (Skjelbreia & Hendrickson
// coefficients), cnoidal (Jacobi elliptic functions by the
// arithmetic-geometric mean), Fenton's stream function, the Boussinesq,
// Grimshaw and McCowan solitary waves, linear superposition for irregular
// multi-directional seas, and shallow-water active absorption.
#include "vela/fv/wave_models.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv::waves {

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2 * kPi;
constexpr double kSmall = 1e-15;
constexpr double kRootVSmall = 1e-150;
constexpr double kGreat = 1e15;

inline double sqr(double x) { return x * x; }
inline double pow3(double x) { return x * sqr(x); }
inline double pow4(double x) { return sqr(sqr(x)); }
inline double pow5(double x) { return x * pow4(x); }
inline double pow6(double x) { return pow3(sqr(x)); }
inline double ipow(double x, double e) { return std::pow(x, e); }
inline double magV(const D3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }
inline double degToRad(double d) { return d * kPi / 180.0; }

// Rows x, y, z of the local-to-global rotation.
struct Frame {
    D3 x, y, z;
    // Global -> local as the models apply it: the transpose times v.
    D3 toLocal(const D3& v) const {
        return {x.x * v.x + y.x * v.y + z.x * v.z, x.y * v.x + y.y * v.y + z.y * v.z,
                x.z * v.x + y.z * v.y + z.z * v.z};
    }
    D3 toGlobal(const D3& v) const {
        return {x.x * v.x + x.y * v.y + x.z * v.z, y.x * v.x + y.y * v.y + y.z * v.z,
                z.x * v.x + z.y * v.y + z.z * v.z};
    }
};

D3 toD3(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }

std::string fmt(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

// Values of the cells next to the faces of patch `patchi` (host copy).
template <class T>
std::vector<T> patchInternal(const FvContext& ctx, label patchi, const T* cells) {
    const Patch& p = ctx.patches().at(patchi);
    const label n = p.size, start = p.start;
    if (n == 0) return {};
    Array<T> out(n);
    T* o = out.data();
    const FvMeshView m = ctx.mesh().view();
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = cells[m.owner[start + i]]; });
    return out.toHost();
}

double gMin(double v) { return parallel::active() ? double(parallel::min(scalar(v))) : v; }
double gMax(double v) { return parallel::active() ? double(parallel::max(scalar(v))) : v; }
double gSum(double v) { return parallel::active() ? double(parallel::sum(scalar(v))) : v; }

}  // namespace

// ============================================================ base model
struct WaveModel::Impl {
    virtual ~Impl() = default;

    std::string type, patchName;
    const FvContext* ctx = nullptr;
    label patchi = -1;
    io::Dictionary dict{"waveProperties"};
    D3 g;
    double magG = 0;
    std::string UName = "U", alphaName = "alpha";
    Frame R;
    label nPaddle = 1;
    std::vector<double> xPaddle, yPaddle;
    std::vector<double> z, zMin, zMax;  // per face, local frame
    double zSpan = 0, zMin0 = 0;
    std::vector<label> faceToPaddle;
    double waterDepthRef = 0, initialDepth = 0;
    long long currTimeIndex = -1;
    bool activeAbsorption = false;
    std::vector<D3> U;
    std::vector<double> alpha;
    // Face centres and areas of the patch (global frame).
    std::vector<D3> Cf, Sf;
    std::vector<double> magSf;

    label size() const { return static_cast<label>(Cf.size()); }

    virtual double timeCoeff(double t) const = 0;
    virtual void setLevel(double t, double tCoeff, std::vector<double>& level) const = 0;
    virtual void setVelocity(double t, double tCoeff, const std::vector<double>& level) = 0;
    virtual void setAlpha(const std::vector<double>& level);
    // Reads the model's coefficients (after the common part).
    virtual void readCoeffs() {}

    void initialiseGeometry();
    std::vector<double> waterLevel() const;
    void paddleFace(const std::vector<double>& level, label facei, double& fraction, double& zf) const;
    void readCommon();
    void correct(double t);

    template <class T>
    T need(const char* key) const {
        if (!dict.found(key))
            throw std::runtime_error("constant/waveProperties: patch " + patchName + " (" + type + ") needs " + key);
        return dict.get<T>(key);
    }

    // Host copy of the cells next to the patch of a registered field.
    std::vector<double> patchInternalScalar(const std::string& name) const;
    std::vector<D3> patchInternalVector(const std::string& name) const;
};

std::vector<double> WaveModel::Impl::patchInternalScalar(const std::string& name) const {
    const VolField<scalar>* f = ctx->registry().scalarField(name);
    if (!f)
        throw std::runtime_error("wave model of patch " + patchName + ": no field " + name +
                                 " (set \"alpha\" in constant/waveProperties)");
    const std::vector<scalar> pif = patchInternal(*ctx, patchi, f->internal().data());
    return std::vector<double>(pif.begin(), pif.end());
}

std::vector<D3> WaveModel::Impl::patchInternalVector(const std::string& name) const {
    const VolField<Vec3>* f = ctx->registry().vectorField(name);
    if (!f) throw std::runtime_error("wave model of patch " + patchName + ": no field " + name);
    const std::vector<Vec3> pif = patchInternal(*ctx, patchi, f->internal().data());
    std::vector<D3> out;
    out.reserve(pif.size());
    for (const Vec3& v : pif) out.push_back(toD3(v));
    return out;
}

void WaveModel::Impl::initialiseGeometry() {
    // Local frame: x = -average face area (normalised), z = -g/|g|, y = z^x.
    D3 s;
    for (const D3& a : Sf) {
        s.x += a.x;
        s.y += a.y;
        s.z += a.z;
    }
    const double n = gSum(double(size()));
    s = {gSum(s.x), gSum(s.y), gSum(s.z)};
    D3 avg = n > 0 ? D3{s.x / n, s.y / n, s.z / n} : D3{};
    avg = {-avg.x, -avg.y, -avg.z};
    const double ma = magV(avg);
    const D3 x = ma < kRootVSmall ? D3{} : D3{avg.x / ma, avg.y / ma, avg.z / ma};
    const D3 mg{-g.x, -g.y, -g.z};
    const D3 zz{mg.x / magG, mg.y / magG, mg.z / magG};
    const D3 y{zz.y * x.z - zz.z * x.y, zz.z * x.x - zz.x * x.z, zz.x * x.y - zz.y * x.x};
    R = {x, y, zz};

    // Patch points in the local frame.
    const PolyMesh* pm = ctx->registry().polyMesh();
    if (!pm) throw std::runtime_error("wave model of patch " + patchName + ": this solver does not support it");
    const Patch& pp = pm->patches.at(patchi);
    double bbMin[3] = {kGreat * 1e285, kGreat * 1e285, kGreat * 1e285};  // VGREAT
    double bbMax[3] = {-bbMin[0], -bbMin[1], -bbMin[2]};
    const label nf = size();
    zMin.assign(nf, 0);
    zMax.assign(nf, 0);
    std::vector<D3> faceLocalPts;
    for (label i = 0; i < nf; ++i) {
        const label f = pp.start + i;
        const label np = pm->faceSize(f);
        const label* fv = pm->face(f);
        for (label k = 0; k < np; ++k) {
            const D3 pl = R.toLocal(toD3(pm->points[fv[k]]));
            bbMin[0] = std::min(bbMin[0], pl.x);
            bbMin[1] = std::min(bbMin[1], pl.y);
            bbMin[2] = std::min(bbMin[2], pl.z);
            bbMax[0] = std::max(bbMax[0], pl.x);
            bbMax[1] = std::max(bbMax[1], pl.y);
            bbMax[2] = std::max(bbMax[2], pl.z);
            if (k == 0) {
                zMin[i] = zMax[i] = pl.z;
            } else {
                zMin[i] = std::min(zMin[i], pl.z);
                zMax[i] = std::max(zMax[i], pl.z);
            }
        }
    }
    for (int c = 0; c < 3; ++c) {
        bbMin[c] = gMin(bbMin[c]);
        bbMax[c] = gMax(bbMax[c]);
    }
    const double xMin = bbMin[0], xMax = bbMax[0], yMin = bbMin[1], yMax = bbMax[1];
    zSpan = bbMax[2] - bbMin[2];

    xPaddle.assign(nPaddle, 0);
    yPaddle.assign(nPaddle, 0);
    const double xMid = xMin + 0.5 * (xMax - xMin);
    const double paddleDy = (yMax - yMin) / double(nPaddle);
    for (label p = 0; p < nPaddle; ++p) {
        xPaddle[p] = xMid;
        yPaddle[p] = double(p) * paddleDy + yMin + 0.5 * paddleDy;
    }

    z.assign(nf, 0);
    faceToPaddle.assign(nf, 0);
    double zm = kGreat * 1e285;
    for (label i = 0; i < nf; ++i) {
        const D3 cl = R.toLocal(Cf[i]);
        z[i] = cl.z;
        const double fp = std::floor((cl.y - yMin) / paddleDy);
        faceToPaddle[i] = std::clamp<label>(static_cast<label>(fp), 0, nPaddle - 1);
        zm = std::min(zm, zMin[i]);
    }
    zMin0 = gMin(zm);
}

std::vector<double> WaveModel::Impl::waterLevel() const {
    std::vector<double> level(nPaddle, initialDepth);
    const std::vector<double> ac = patchInternalScalar(alphaName);
    std::vector<double> area(nPaddle, 0), wet(nPaddle, 0);
    for (label i = 0; i < size(); ++i) {
        const label p = faceToPaddle[i];
        area[p] += magSf[i];
        wet[p] += magSf[i] * ac[i];
    }
    for (label p = 0; p < nPaddle; ++p) {
        const double a = gSum(area[p]), w = gSum(wet[p]);
        level[p] += w * zSpan / (a + kRootVSmall);
    }
    return level;
}

void WaveModel::Impl::setAlpha(const std::vector<double>& level) {
    for (label i = 0; i < size(); ++i) {
        const double lv = level[faceToPaddle[i]];
        const double lo = zMin[i] - zMin0, hi = zMax[i] - zMin0;
        if (hi < lv)
            alpha[i] = 1.0;
        else if (lo > lv)
            alpha[i] = 0.0;
        else
            alpha[i] = (lv - lo) / (hi - lo);
    }
}

// Wetted fraction of face i and the height its velocity is evaluated at
// (fraction -1: dry face, velocity zero).
void WaveModel::Impl::paddleFace(const std::vector<double>& level, label i, double& fraction, double& zf) const {
    const double lv = level[faceToPaddle[i]];
    const double paddleHeight = std::min(lv, waterDepthRef);
    const double lo = zMin[i] - zMin0, hi = zMax[i] - zMin0;
    fraction = 1;
    zf = 0;
    if (hi < paddleHeight) {
        zf = z[i] - zMin0;
    } else if (lo > lv) {
        fraction = -1;
    } else if (lv < waterDepthRef) {
        if (hi > lv && lo < lv) {
            fraction = (lv - lo) / (hi - lo);
            zf = z[i] - zMin0;
        }
    } else {
        if (hi < lv) {
            zf = waterDepthRef;
        } else if (hi > lv && lo < lv) {
            fraction = (lv - lo) / (hi - lo);
            zf = waterDepthRef;
        }
    }
}

void WaveModel::Impl::readCommon() {
    dict.readIfPresent("U", UName);
    dict.readIfPresent("alpha", alphaName);
    nPaddle = need<label>("nPaddle");
    if (nPaddle < 1) throw std::runtime_error("constant/waveProperties: patch " + patchName + ": nPaddle must be > 0");
    dict.readIfPresent("initialDepth", initialDepth);
    initialiseGeometry();
    if (!dict.readIfPresent("waterDepthRef", waterDepthRef)) {
        double depth = 0;
        if (dict.readIfPresent("waterDepth", depth)) {
            waterDepthRef = depth;
        } else {
            const std::vector<double> level = waterLevel();
            if (!level.empty()) waterDepthRef = level.front();
        }
        waterDepthRef += kSmall;
        dict.setText("waterDepthRef", fmt(waterDepthRef));
    }
}

void WaveModel::Impl::correct(double t) {
    const long long ti = ctx->registry().timeIndex();
    if (ti == currTimeIndex) return;
    if (std::getenv("VELA_DEBUG_WAVES"))
        std::fprintf(stderr, "Updating %s wave model for patch %s (t = %.17g, index %lld)\n", type.c_str(),
                     patchName.c_str(), t, ti);
    const double tCoeff = timeCoeff(t);
    std::fill(U.begin(), U.end(), D3{});
    std::fill(alpha.begin(), alpha.end(), 0.0);
    std::vector<double> calculated(nPaddle, 0.0);
    if (size() > 0) {
        setLevel(t, tCoeff, calculated);
        setVelocity(t, tCoeff, calculated);
        setAlpha(calculated);
    }
    if (activeAbsorption) {
        const std::vector<double> active = waterLevel();
        for (label i = 0; i < size(); ++i) {
            const label p = faceToPaddle[i];
            if (zMin[i] - zMin0 < active[p])
                U[i].x += (calculated[p] - active[p]) * std::sqrt(magG / active[p]);
            else
                U[i].x = 0;
        }
    }
    for (D3& u : U) u = R.toGlobal(u);
    currTimeIndex = ti;
}

namespace {

// U = fraction*Uf*tCoeff, as OpenFOAM groups it.
inline D3 scaled(double fraction, const D3& uf, double tCoeff) {
    return {fraction * uf.x * tCoeff, fraction * uf.y * tCoeff, fraction * uf.z * tCoeff};
}

// ------------------------------------------------ waveGenerationModel family
struct Generation : WaveModel::Impl {
    void readGeneration() {
        activeAbsorption = need<bool>("activeAbsorption");
    }
    double readWaveHeight() const {
        const double h = need<double>("waveHeight");
        if (h < 0) throw std::runtime_error("constant/waveProperties: patch " + patchName + ": waveHeight < 0");
        return h;
    }
    double readWaveAngle() const { return degToRad(need<double>("waveAngle")); }
};

struct Irregular : Generation {
    double rampTime = 1e-300;
    double timeCoeff(double t) const override { return std::max(0.0, std::min(t / rampTime, 1.0)); }
    void readIrregular() {
        readGeneration();
        rampTime = need<double>("rampTime");
    }
};

struct Regular : Irregular {
    double waveHeight = 0, waveAngle = 0, wavePeriod = 0, waveLength = 0, wavePhase = 1.5 * kPi;
    void readRegular() {
        readIrregular();
        waveHeight = readWaveHeight();
        waveAngle = readWaveAngle();
        wavePeriod = need<double>("wavePeriod");
        if (wavePeriod < 0) throw std::runtime_error("constant/waveProperties: patch " + patchName + ": wavePeriod < 0");
        dict.readIfPresent("wavePhase", wavePhase);
    }
    // Wave number components of the model's wave length.
    void waveNumbers(double& omega, double& kx, double& ky) const {
        omega = kTwoPi / wavePeriod;
        const double k = kTwoPi / waveLength;
        kx = k * std::cos(waveAngle);
        ky = k * std::sin(waveAngle);
    }
    D3 project(double u, double w) const { return {u * std::cos(waveAngle), u * std::sin(waveAngle), w}; }
};

// Linear dispersion relation (fixed-point iteration).
double linearWaveLength(double magG, double h, double T) {
    const double L0 = magG * T * T / (2.0 * kPi);
    double L = L0;
    for (int i = 1; i <= 100; ++i) L = L0 * std::tanh(2.0 * kPi * h / L);
    return L;
}

// ------------------------------------------------------------- StokesI/II
struct StokesI : Regular {
    void readCoeffs() override {
        readRegular();
        waveLength = linearWaveLength(magG, waterDepthRef, wavePeriod);
    }
    virtual double eta(double H, double kx, double x, double ky, double y, double omega, double t,
                       double phase) const {
        const double ph = kx * x + ky * y - omega * t + phase;
        return H * 0.5 * std::cos(ph);
    }
    virtual D3 velocityAt(double H, double h, double kx, double x, double ky, double y, double omega, double t,
                          double phase, double zz) const {
        const double k = std::sqrt(kx * kx + ky * ky);
        const double ph = kx * x + ky * y - omega * t + phase;
        const double u = H * 0.5 * omega * std::cos(ph) * std::cosh(k * zz) / std::sinh(k * h);
        const double w = H * 0.5 * omega * std::sin(ph) * std::sinh(k * zz) / std::sinh(k * h);
        return project(u, w);
    }
    void setLevel(double t, double tCoeff, std::vector<double>& level) const override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label p = 0; p < nPaddle; ++p)
            level[p] = waterDepthRef + tCoeff * eta(waveHeight, kx, xPaddle[p], ky, yPaddle[p], omega, t, wavePhase);
    }
    void setVelocity(double t, double tCoeff, const std::vector<double>& level) override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label i = 0; i < size(); ++i) {
            double fraction, zf;
            paddleFace(level, i, fraction, zf);
            if (fraction > 0) {
                const label p = faceToPaddle[i];
                U[i] = scaled(fraction,
                              velocityAt(waveHeight, waterDepthRef, kx, xPaddle[p], ky, yPaddle[p], omega, t,
                                         wavePhase, zf),
                              tCoeff);
            }
        }
    }
};

struct StokesII : StokesI {
    double eta(double H, double kx, double x, double ky, double y, double omega, double t,
               double phase) const override {
        const double h = waterDepthRef;
        const double k = std::sqrt(kx * kx + ky * ky);
        const double sigma = std::tanh(k * h);
        const double ph = kx * x + ky * y - omega * t + phase;
        return H * 0.5 * std::cos(ph) + k * H * H / 4.0 * (3.0 - sigma * sigma) / (4.0 * pow3(sigma)) * std::cos(2.0 * ph);
    }
    D3 velocityAt(double H, double h, double kx, double x, double ky, double y, double omega, double t, double phase,
                  double zz) const override {
        const double k = std::sqrt(kx * kx + ky * ky);
        const double ph = kx * x + ky * y - omega * t + phase;
        const double u = H * 0.5 * omega * std::cos(ph) * std::cosh(k * zz) / std::sinh(k * h) +
                         3.0 / 4.0 * H * H / 4.0 * omega * k * std::cosh(2.0 * k * zz) / pow4(std::sinh(k * h)) *
                             std::cos(2.0 * ph);
        const double w = H * 0.5 * omega * std::sin(ph) * std::sinh(k * zz) / std::sinh(k * h) +
                         3.0 / 4.0 * H * H / 4.0 * omega * k * std::sinh(2.0 * k * zz) / pow4(std::sinh(k * h)) *
                             std::sin(2.0 * ph);
        return project(u, w);
    }
};

// --------------------------------------------------------------- StokesV
// Fifth-order coefficients (Skjelbreia & Hendrickson) as functions of the
// depth h and the wave number k; the *k variants are d/dk.
namespace s5 {
struct SC {
    double s, c;
    SC(double h, double k) : s(std::sinh(k * h)), c(std::cosh(k * h)) {}
};
double A11(double h, double k) { return 1.0 / std::sinh(k * h); }
double A13(double h, double k) {
    const SC q(h, k);
    return -sqr(q.c) * (5 * sqr(q.c) + 1) / (8 * pow5(q.s));
}
double A15(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return -(1184 * ipow(c, 10) - 1440 * ipow(c, 8) - 1992 * pow6(c) + 2641 * pow4(c) - 249 * sqr(c) + 18) /
           (1536 * ipow(q.s, 11));
}
double A22(double h, double k) { return 3 / (8 * pow4(std::sinh(k * h))); }
double A24(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return (192 * ipow(c, 8) - 424 * ipow(c, 6) - 312 * pow4(c) + 480 * sqr(c) - 17) / (768 * ipow(q.s, 10));
}
double A33(double h, double k) {
    const SC q(h, k);
    return (13 - 4 * sqr(q.c)) / (64 * ipow(q.s, 7));
}
double A35(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return (512 * ipow(c, 12) + 4224 * ipow(c, 10) - 6800 * ipow(c, 8) - 12808 * ipow(c, 6) + 16704.0 * pow4(c) -
            3154 * sqr(c) + 107) /
           (4096 * ipow(q.s, 13) * (6 * sqr(c) - 1));
}
double A44(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return (80 * ipow(c, 6) - 816 * pow4(c) + 1338 * sqr(c) - 197) / (1536 * ipow(q.s, 10) * (6 * sqr(c) - 1));
}
double A55(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return -(2880 * ipow(c, 10) - 72480 * ipow(c, 8) + 324000 * ipow(c, 6) - 432000 * pow4(c) + 163470 * sqr(c) -
             16245) /
           (61440 * ipow(q.s, 11) * (6 * sqr(c) - 1) * (8 * pow4(c) - 11 * sqr(c) + 3));
}
double B22(double h, double k) {
    const SC q(h, k);
    return (2 * sqr(q.c) + 1) * q.c / (4 * pow3(q.s));
}
double B24(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return (272 * ipow(c, 8) - 504 * ipow(c, 6) - 192 * pow4(c) + 322 * sqr(c) + 21) * c / (384 * ipow(q.s, 9));
}
double B33(double h, double k) {
    const SC q(h, k);
    return (8 * pow6(q.c) + 1) * 3 / (64 * pow6(q.s));
}
double B33k(double h, double k) {
    const SC q(h, k);
    const double s = q.s, c = q.c, sk = h * s, ck = h * c;
    return 9. * pow5(c) * ck / (4 * pow6(s)) - (9 * (8 * pow6(c) + 1)) / (32 * ipow(s, 7)) * sk;
}
// The B35 numerator polynomial in c.
double p35(double c) {
    return 88128 * ipow(c, 14) - 208224 * ipow(c, 12) + 70848 * ipow(c, 10) + 54000 * ipow(c, 8) - 21816 * pow6(c) +
           6264 * pow4(c) - 54 * sqr(c) - 81;
}
double B35(double h, double k) {
    const SC q(h, k);
    return p35(q.c) / (12288 * ipow(q.s, 12) * (6 * sqr(q.c) - 1));
}
double B35k(double h, double k) {
    const SC q(h, k);
    const double s = q.s, c = q.c, sk = h * s, ck = h * c;
    return (14 * 88128 * ipow(c, 13) * ck - 12 * 208224 * ipow(c, 11) * ck + 10 * 70848 * ipow(c, 9) * ck +
            8 * 54000.0 * ipow(c, 7) * ck - 6 * 21816 * pow5(c) * ck + 4 * 6264 * pow3(c) * ck - 2 * 54 * c * ck) /
               (12288 * ipow(s, 12) * (6 * sqr(c) - 1)) -
           p35(c) * 12 / (12288 * ipow(s, 13) * (6 * sqr(c) - 1)) * sk -
           p35(c) * 12 * c * ck / (12288 * ipow(s, 12) * sqr(6 * sqr(c) - 1));
}
double B44(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return (768 * ipow(c, 10) - 448 * ipow(c, 8) - 48 * pow6(c) + 48 * pow4(c) + 106 * sqr(c) - 21) * c /
           (384 * ipow(q.s, 9) * (6 * sqr(c) - 1));
}
// The B55 numerator; `sq` selects how its c^2 and c^4 terms are written
// (the coefficient and its derivative spell them differently, which can
// change the last bit).
double p55(double c, bool powForm) {
    const double c4 = powForm ? ipow(c, 4) : ipow(c, 4);
    const double c2 = powForm ? ipow(c, 2) : sqr(c);
    return 192000 * ipow(c, 16) - 262720 * ipow(c, 14) + 83680 * ipow(c, 12) + 20160 * ipow(c, 10) -
           7280 * ipow(c, 8) + 7160 * ipow(c, 6) - 1800 * c4 - 1050 * c2 + 225;
}
double B55(double h, double k) {
    const SC q(h, k);
    const double c = q.c;
    return p55(c, false) / (12288 * ipow(q.s, 10) * (6 * sqr(c) - 1) * (8 * pow4(c) - 11 * sqr(c) + 3));
}
double B55k(double h, double k) {
    const SC q(h, k);
    const double s = q.s, c = q.c, sk = h * s, ck = h * c;
    return (16 * 192000 * ipow(c, 15) * ck - 14 * 262720 * ipow(c, 13) * ck + 12 * 83680 * ipow(c, 11) * ck +
            10 * 20160 * ipow(c, 9) * ck - 8 * 7280 * ipow(c, 7) * ck + 6 * 7160 * ipow(c, 5) * ck -
            4 * 1800 * ipow(c, 3) * ck - 2 * 1050 * ipow(c, 1) * ck) /
               (12288 * ipow(s, 10) * (6 * sqr(c) - 1) * (8 * ipow(c, 4) - 11 * sqr(c) + 3)) -
           p55(c, true) * 10.0 / (12288 * ipow(s, 11) * (6 * sqr(c) - 1) * (8 * pow4(c) - 11 * sqr(c) + 3)) * sk -
           p55(c, true) * 12 * c * ck / (12288 * ipow(s, 10) * sqr(6 * sqr(c) - 1) * (8 * pow4(c) - 11 * sqr(c) + 3)) -
           p55(c, true) * (32 * pow3(c) - 22 * c) * ck /
               (12288 * ipow(s, 10) * (6 * sqr(c) - 1) * sqr(8 * pow4(c) - 11 * sqr(c) + 3));
}
double C1(double h, double k) {
    const SC q(h, k);
    return (8 * pow4(q.c) - 8 * sqr(q.c) + 9) / (8 * pow4(q.s));
}
double C1k(double h, double k) {
    const SC q(h, k);
    const double s = q.s, c = q.c, sk = h * s, ck = h * c;
    return (4 * 8 * pow3(c) * ck - 2 * 8 * c * ck) / (8 * pow4(s)) - (8 * pow4(c) - 8 * sqr(c) + 9) * 4 * sk / (8 * pow5(s));
}
double p2(double c) {
    return 3840 * ipow(c, 12) - 4096 * ipow(c, 10) + 2592 * ipow(c, 8) - 1008 * ipow(c, 6) + 5944 * ipow(c, 4) -
           1830 * ipow(c, 2) + 147;
}
double C2(double h, double k) {
    const SC q(h, k);
    return p2(q.c) / (512 * ipow(q.s, 10) * (6 * sqr(q.c) - 1));
}
double C2k(double h, double k) {
    const SC q(h, k);
    const double s = q.s, c = q.c, sk = h * s, ck = h * c;
    return (12 * 3840 * ipow(c, 11) * ck - 10 * 4096 * ipow(c, 9) * ck + 8 * 2592 * ipow(c, 7) * ck -
            6 * 1008 * ipow(c, 5) * ck + 4 * 5944 * ipow(c, 3) * ck - 2 * 1830 * c * ck) /
               (512 * ipow(s, 10) * (6 * sqr(c) - 1)) -
           p2(c) * 10 * sk / (512 * ipow(s, 11) * (6 * sqr(c) - 1)) -
           p2(c) * 12 * c * ck / (512 * ipow(s, 10) * sqr(6 * sqr(c) - 1));
}
}  // namespace s5

struct StokesV : StokesI {
    double lambda = 0;
    void readCoeffs() override {
        StokesI::readCoeffs();
        // Newton iteration for the wave number and the expansion parameter
        // lambda. As OpenFOAM v1912, the wave number found here is not used:
        // the model keeps the linear (StokesI) wave length.
        const double H = waveHeight, d = waterDepthRef, T = wavePeriod, pi = kPi;
        double f1 = 1, f2 = 1;
        double k = 2.0 * pi / (std::sqrt(magG * d) * T);
        double lam = H / 2.0 * k;
        int n = 0;
        while ((std::abs(f1) > 1e-12 || std::abs(f2) > 1e-12) && n < 10000) {
            const double b33 = s5::B33(d, k), b35 = s5::B35(d, k), b55 = s5::B55(d, k);
            const double c1 = s5::C1(d, k), c2 = s5::C2(d, k);
            const double b33k = s5::B33k(d, k), b35k = s5::B35k(d, k), b55k = s5::B55k(d, k);
            const double c1k = s5::C1k(d, k), c2k = s5::C2k(d, k);
            const double l2 = sqr(lam), l3 = l2 * lam, l4 = l3 * lam, l5 = l4 * lam;
            const double m11 = 2 * pi / (sqr(k) * d) * (lam + l3 * b33 + l5 * (b35 + b55)) -
                               2 * pi / (k * d) * (l3 * b33k + l5 * (b35k + b55k));
            const double m12 = -2 * pi / (k * d) * (1 + 3 * l2 * b33 + 5 * l4 * (b35 + b55));
            const double th = std::tanh(k * d);
            const double m21 = -d / (2 * pi) * th * (1 + l2 * c1 + l4 * c2) -
                               k * d / (2 * pi) * (1 - sqr(th)) * d * (1 + l2 * c1 + l4 * c2) -
                               k * d / (2 * pi) * th * (l2 * c1k + l4 * c2k);
            const double m22 = -k * d / (2.0 * pi) * th * (2 * lam * c1 + 4 * l3 * c2);
            f1 = pi * H / d - 2 * pi / (k * d) * (lam + l3 * b33 + l5 * (b35 + b55));
            f2 = ((2 * pi * d) / (magG * sqr(T)) - k * d / (2 * pi) * th * (1 + l2 * c1 + l4 * c2));
            const double lamPr = (f1 * m21 - f2 * m11) / (m11 * m22 - m12 * m21);
            const double kPr = (f2 * m12 - f1 * m22) / (m11 * m22 - m12 * m21);
            lam += lamPr;
            k += kPr;
            ++n;
        }
        lambda = lam;
        if (std::abs(f1) > 0.001 || std::abs(f2) > 0.001)
            throw std::runtime_error("constant/waveProperties: patch " + patchName +
                                     ": StokesV: no converged wave number and lambda");
    }
    double eta5(double h, double kx, double ky, double T, double x, double y, double t, double phase) const {
        const double k = std::sqrt(kx * kx + ky * ky);
        const double b22 = s5::B22(h, k), b24 = s5::B24(h, k), b33 = s5::B33(h, k), b35 = s5::B35(h, k);
        const double b44 = s5::B44(h, k), b55 = s5::B55(h, k);
        const double l2 = sqr(lambda), l3 = l2 * lambda, l4 = l3 * lambda, l5 = l4 * lambda;
        const double a1 = lambda / k, a2 = (b22 * l2 + b24 * l4) / k, a3 = (b33 * l3 + b35 * l5) / k;
        const double a4 = b44 * l4 / k, a5 = b55 * l5 / k;
        const double th = kx * x + ky * y - 2.0 * kPi / T * t + phase;
        return (a1 * std::cos(th) + a2 * std::cos(2 * th) + a3 * std::cos(3 * th) + a4 * std::cos(4 * th) +
                a5 * std::cos(5 * th));
    }
    D3 velocity5(double d, double kx, double ky, double T, double x, double y, double t, double phase,
                 double zz) const {
        const double k = std::sqrt(kx * kx + ky * ky);
        const double a11 = s5::A11(d, k), a13 = s5::A13(d, k), a15 = s5::A15(d, k), a22 = s5::A22(d, k);
        const double a24 = s5::A24(d, k), a33 = s5::A33(d, k), a35 = s5::A35(d, k), a44 = s5::A44(d, k);
        const double a55 = s5::A55(d, k);
        const double pi = kPi;
        const double l2 = sqr(lambda), l3 = l2 * lambda, l4 = l3 * lambda, l5 = l4 * lambda;
        const double a1u = 2 * pi / T / k * (lambda * a11 + l3 * a13 + l5 * a15);
        const double a2u = 2 * 2 * pi / T / k * (l2 * a22 + l4 * a24);
        const double a3u = 3 * 2 * pi / T / k * (l3 * a33 + l5 * a35);
        const double a4u = 4 * 2 * pi / T / k * (l4 * a44);
        const double a5u = 5 * 2 * pi / T / k * (l5 * a55);
        const double th = kx * x + ky * y - 2 * pi / T * t + phase;
        const double u = a1u * std::cosh(k * zz) * std::cos(th) + a2u * std::cosh(2 * k * zz) * std::cos(2 * th) +
                         a3u * std::cosh(3 * k * zz) * std::cos(3 * th) + a4u * std::cosh(4 * k * zz) * std::cos(4 * th) +
                         a5u * std::cosh(5 * k * zz) * std::cos(5 * th);
        const double w = a1u * std::sinh(k * zz) * std::sin(th) + a2u * std::sinh(2 * k * zz) * std::sin(2 * th) +
                         a3u * std::sinh(3 * k * zz) * std::sin(3 * th) + a4u * std::sinh(4 * k * zz) * std::sin(4 * th) +
                         a5u * std::sinh(5 * k * zz) * std::sin(5 * th);
        return project(u, w);
    }
    void setLevel(double t, double tCoeff, std::vector<double>& level) const override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label p = 0; p < nPaddle; ++p)
            level[p] = waterDepthRef +
                       tCoeff * eta5(waterDepthRef, kx, ky, wavePeriod, xPaddle[p], yPaddle[p], t, wavePhase);
    }
    void setVelocity(double t, double tCoeff, const std::vector<double>& level) override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label i = 0; i < size(); ++i) {
            double fraction, zf;
            paddleFace(level, i, fraction, zf);
            if (fraction > 0) {
                const label p = faceToPaddle[i];
                U[i] = scaled(fraction,
                              velocity5(waterDepthRef, kx, ky, wavePeriod, xPaddle[p], yPaddle[p], t, wavePhase, zf),
                              tCoeff);
            }
        }
    }
};

// --------------------------------------------------------------- cnoidal
namespace elliptic {
// Complete elliptic integrals of the first and second kind (parameter m).
void KE(double m, double& K, double& E) {
    if (m == 0) {
        K = E = 0.5 * kPi;
        return;
    }
    double a = 1, g = std::sqrt(1 - m), ga = g * a, aux = 1, sum = 2 - m;
    while (true) {
        const double a0 = a, g0 = g;
        ga = g0 * a0;
        a = 0.5 * (g0 + a0);
        aux += aux;
        sum -= aux * (a * a - ga);
        if (std::abs(a0 - g0) < kSmall) break;
        g = std::sqrt(ga);
    }
    K = 0.5 * kPi / a;
    E = 0.25 * kPi / a * sum;
}
// Jacobi amplitude by descending Landen transformation.
double amplitude(double u, double mIn) {
    constexpr int kIter = 25;
    double a[kIter + 1], g[kIter + 1], c[kIter + 1];
    const double m = std::abs(mIn);
    if (m == 0) return u;
    if (m == 1) return 2 * std::atan(std::exp(u)) - kPi / 2;
    a[0] = 1.0;
    g[0] = std::sqrt(1.0 - m);
    c[0] = std::sqrt(m);
    double aux = 1.0;
    int n = 0;
    for (; n < kIter; ++n) {
        if (std::abs(a[n] - g[n]) < kSmall) break;
        aux += aux;
        a[n + 1] = 0.5 * (a[n] + g[n]);
        g[n + 1] = std::sqrt(a[n] * g[n]);
        c[n + 1] = 0.5 * (a[n] - g[n]);
    }
    double amp = aux * a[n] * u;
    for (; n > 0; --n) amp = 0.5 * (amp + std::asin(c[n] * std::sin(amp) / a[n]));
    return amp;
}
void snCnDn(double u, double m, double& sn, double& cn, double& dn) {
    const double amp = amplitude(u, m);
    sn = std::sin(amp);
    cn = std::cos(amp);
    dn = std::sqrt(1.0 - m * std::sin(amp) * std::sin(amp));
}
}  // namespace elliptic

struct Cnoidal : Regular {
    double m = 0;
    void readCoeffs() override {
        readRegular();
        // Scan m in [0.5, 1) for the period that the wave length and the
        // cnoidal celerity give.
        const double H = waveHeight, d = waterDepthRef, T = wavePeriod;
        double mE = 0.5, minErr = kGreat;
        while (mE < 1.0) {
            double K, E;
            elliptic::KE(mE, K, E);
            const double L = K * std::sqrt(16.0 * pow3(d) * mE / (3.0 * H));
            const double c =
                std::sqrt(magG * d) * (1.0 - H / d / 2.0 + H / d / mE * (1.0 - 3.0 / 2.0 * E / K));
            const double err = std::abs(T - L / c);
            if (err <= minErr) {
                m = mE;
                waveLength = L;
                minErr = err;
            }
            mE += 0.0001;
        }
    }
    double etaC(double H, double kx, double ky, double T, double x, double y, double t) const {
        double K, E;
        elliptic::KE(m, K, E);
        const double u = K / kPi * (kx * x + ky * y - 2.0 * kPi * t / T);
        double sn, cn, dn;
        elliptic::snCnDn(u, m, sn, cn, dn);
        return H * ((1.0 - E / K) / m - 1.0 + sqr(cn));
    }
    double eta1D(double H, double t, double T) const {
        double K, E;
        elliptic::KE(m, K, E);
        const double u = -2.0 * K * (t / T);
        double sn, cn, dn;
        elliptic::snCnDn(u, m, sn, cn, dn);
        return H * ((1.0 - E / K) / m - 1.0 + sqr(cn));
    }
    double etaMeanSq(double H, double T) const {
        double s = 0;
        for (int i = 0; i < 1000; ++i) {
            const double e = eta1D(H, i * T / (1000.0), T);
            s += e * e;
        }
        return s / 1000.0;
    }
    D3 dEtaDx(double H, double u, double L, double K) const {
        const double d1x = 2.0 * K / L;
        const double d2x = 2.0 * K / L * d1x;
        const double d3x = 2.0 * K / L * d2x;
        double sn, cn, dn;
        elliptic::snCnDn(u, m, sn, cn, dn);
        const double d1 = -2.0 * H * cn * dn * sn * d1x;
        const double d2 = 2.0 * H * (dn * dn * sn * sn - cn * cn * dn * dn + m * cn * cn * sn * sn) * d2x;
        const double d3 = 8.0 * H *
                          (cn * sn * dn * dn * dn * (-4.0 - 2.0 * m) + 4.0 * m * cn * sn * sn * sn * dn -
                           2.0 * m * cn * cn * cn * sn * dn) *
                          d3x;
        return {d1, d2, d3};
    }
    D3 velocityC(double H, double h, double kx, double ky, double T, double x, double y, double t, double zz) const {
        double K, E;
        elliptic::KE(m, K, E);
        const double u0 = K / kPi * (kx * x + ky * y - 2.0 * kPi * t / T);
        const double k = std::sqrt(kx * kx + ky * ky);
        const double L = 2.0 * kPi / k;
        const double c = L / T;
        const double e = etaC(H, kx, ky, T, x, y, t);
        const D3 ex = dEtaDx(H, u0, L, K);
        const double ems = etaMeanSq(H, T);
        const double u = c * e / h - c * (e * e / h / h + ems * ems / h / h) +
                         1.0 / 2.0 * c * h * (1.0 / 3.0 - zz * zz / h / h) * ex.y;
        const double w = -c * zz * (ex.x / h * (1.0 - 2.0 * e / h) + 1.0 / 6.0 * h * (1.0 - zz * zz / h / h) * ex.z);
        return project(u, w);
    }
    void setLevel(double t, double tCoeff, std::vector<double>& level) const override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label p = 0; p < nPaddle; ++p)
            level[p] = waterDepthRef + tCoeff * etaC(waveHeight, kx, ky, wavePeriod, xPaddle[p], yPaddle[p], t);
    }
    void setVelocity(double t, double tCoeff, const std::vector<double>& level) override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label i = 0; i < size(); ++i) {
            double fraction, zf;
            paddleFace(level, i, fraction, zf);
            if (fraction > 0) {
                const label p = faceToPaddle[i];
                U[i] = scaled(
                    fraction,
                    velocityC(waveHeight, waterDepthRef, kx, ky, wavePeriod, xPaddle[p], yPaddle[p], t, zf),
                    tCoeff);
            }
        }
    }
};

// -------------------------------------------------------- streamFunction
struct StreamFunction : Regular {
    double uMean = 0;
    std::vector<double> Bjs, Ejs;
    void readCoeffs() override {
        readRegular();
        uMean = need<double>("uMean");
        waveLength = need<double>("waveLength");
        Bjs = need<std::vector<double>>("Bjs");
        Ejs = need<std::vector<double>>("Ejs");
    }
    double etaS(double kx, double ky, double x, double y, double omega, double t, double phase) const {
        const double k = std::sqrt(kx * kx + ky * ky);
        double s = 0.0;
        for (std::size_t j = 0; j < Ejs.size(); ++j)
            s += Ejs[j] * std::cos(double(j + 1) * (kx * x + ky * y - omega * t + phase));
        return (1 / k) * s;
    }
    D3 velocityS(double h, double kx, double ky, double T, double x, double y, double omega, double t, double phase,
                 double zz) const {
        const double k = std::sqrt(kx * kx + ky * ky);
        const double ph = kx * x + ky * y - omega * t + phase;
        double u = 0.0, w = 0.0;
        for (std::size_t j = 0; j < Bjs.size(); ++j) {
            const double jj = double(j + 1);
            u += jj * Bjs[j] * std::cosh(jj * k * zz) / std::cosh(jj * k * h) * std::cos(jj * ph);
            w += jj * Bjs[j] * std::sinh(jj * k * zz) / std::cosh(jj * k * h) * std::sin(jj * ph);
        }
        u = waveLength / T - uMean + std::sqrt(magG / k) * u;
        w = std::sqrt(magG / k) * w;
        return project(u, w);
    }
    void setLevel(double t, double tCoeff, std::vector<double>& level) const override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label p = 0; p < nPaddle; ++p)
            level[p] = waterDepthRef + tCoeff * etaS(kx, ky, xPaddle[p], yPaddle[p], omega, t, wavePhase);
    }
    void setVelocity(double t, double tCoeff, const std::vector<double>& level) override {
        double omega, kx, ky;
        waveNumbers(omega, kx, ky);
        for (label i = 0; i < size(); ++i) {
            double fraction, zf;
            paddleFace(level, i, fraction, zf);
            if (fraction > 0) {
                const label p = faceToPaddle[i];
                U[i] = scaled(fraction,
                              velocityS(waterDepthRef, kx, ky, wavePeriod, xPaddle[p], yPaddle[p], omega, t,
                                        wavePhase, zf),
                              tCoeff);
            }
        }
    }
};

// ---------------------------------------------- irregularMultiDirectional
struct IrregularMulti : Irregular {
    std::vector<std::vector<double>> periods, heights, phases, dirs, lengths;
    void readCoeffs() override {
        readIrregular();
        periods = need<std::vector<std::vector<double>>>("wavePeriods");
        heights = need<std::vector<std::vector<double>>>("waveHeights");
        phases = need<std::vector<std::vector<double>>>("wavePhases");
        dirs = need<std::vector<std::vector<double>>>("waveDirs");
        lengths = heights;
        const auto same = [&](const std::vector<std::vector<double>>& v) {
            if (v.size() != heights.size()) return false;
            for (std::size_t i = 0; i < v.size(); ++i)
                if (v[i].size() != heights[i].size()) return false;
            return true;
        };
        if (!same(periods) || !same(phases) || !same(dirs))
            throw std::runtime_error("constant/waveProperties: patch " + patchName +
                                     ": wavePeriods, waveHeights, wavePhases and waveDirs must have the same shape");
        for (std::size_t i = 0; i < heights.size(); ++i)
            for (std::size_t j = 0; j < heights[i].size(); ++j) {
                lengths[i][j] = linearWaveLength(magG, waterDepthRef, periods[i][j]);
                dirs[i][j] = degToRad(dirs[i][j]);
            }
    }
    void setLevel(double t, double tCoeff, std::vector<double>& level) const override {
        for (label p = 0; p < nPaddle; ++p) {
            double eta = 0;
            for (std::size_t i = 0; i < heights.size(); ++i)
                for (std::size_t j = 0; j < heights[i].size(); ++j) {
                    const double ks = kTwoPi / lengths[i][j], om = kTwoPi / periods[i][j];
                    const double kx = ks * std::cos(dirs[i][j]), ky = ks * std::sin(dirs[i][j]);
                    const double ph = kx * xPaddle[p] + ky * yPaddle[p] - om * t + phases[i][j];
                    eta += heights[i][j] * 0.5 * std::cos(ph);
                }
            level[p] = waterDepthRef + tCoeff * eta;
        }
    }
    D3 velocityM(double h, double x, double y, double t, double zz) const {
        double u = 0.0, v = 0.0, w = 0.0;
        for (std::size_t i = 0; i < heights.size(); ++i)
            for (std::size_t j = 0; j < heights[i].size(); ++j) {
                const double ks = kTwoPi / lengths[i][j], om = kTwoPi / periods[i][j];
                const double ph =
                    ks * x * std::cos(dirs[i][j]) + ks * y * std::sin(dirs[i][j]) - om * t + phases[i][j];
                const double H = heights[i][j], ksh = ks * h, ksz = ks * zz;
                u += H * 0.5 * om * std::cos(ph) * (std::cosh(ksz) / std::sinh(ksh)) * std::cos(dirs[i][j]);
                v += H * 0.5 * om * std::cos(ph) * (std::cosh(ksz) / std::sinh(ksh)) * std::sin(dirs[i][j]);
                w += H * 0.5 * om * std::sin(ph) * (std::sinh(ksz) / std::sinh(ksh));
            }
        return {u, v, w};
    }
    void setVelocity(double t, double tCoeff, const std::vector<double>& level) override {
        for (label i = 0; i < size(); ++i) {
            double fraction, zf;
            paddleFace(level, i, fraction, zf);
            if (fraction > 0) {
                const label p = faceToPaddle[i];
                U[i] = scaled(fraction, velocityM(waterDepthRef, xPaddle[p], yPaddle[p], t, zf), tCoeff);
            }
        }
    }
};

// ------------------------------------------------------- solitary waves
struct Solitary : Generation {
    double waveHeight = 0, waveAngle = 0, x0 = 0;
    double timeCoeff(double) const override { return 1; }
    void readSolitary() {
        // x0: the smallest face-centre x (the wave angle is still zero when
        // OpenFOAM v1912 computes it).
        double xm = kGreat * 1e285;
        for (const D3& c : Cf) xm = std::min(xm, c.x * std::cos(0.0) + c.y * std::sin(0.0));
        x0 = gMin(xm);
        readGeneration();
        waveHeight = readWaveHeight();
        waveAngle = readWaveAngle();
    }
    void readCoeffs() override { readSolitary(); }
    virtual double etaW(double H, double h, double x, double y, double theta, double t, double X0) const = 0;
    virtual D3 velocityW(double H, double h, double x, double y, double theta, double t, double X0,
                         double zz) const = 0;
    D3 project(double u, double w) const { return {u * std::cos(waveAngle), u * std::sin(waveAngle), w}; }
    void setLevel(double t, double tCoeff, std::vector<double>& level) const override {
        for (label p = 0; p < nPaddle; ++p)
            level[p] =
                waterDepthRef + tCoeff * etaW(waveHeight, waterDepthRef, xPaddle[p], yPaddle[p], waveAngle, t, x0);
    }
    void setVelocity(double t, double tCoeff, const std::vector<double>& level) override {
        for (label i = 0; i < size(); ++i) {
            double fraction, zf;
            paddleFace(level, i, fraction, zf);
            if (fraction > 0) {
                const label p = faceToPaddle[i];
                U[i] = scaled(
                    fraction,
                    velocityW(waveHeight, waterDepthRef, xPaddle[p], yPaddle[p], waveAngle, t, x0, zf), tCoeff);
            }
        }
    }
};

struct Boussinesq : Solitary {
    double etaW(double H, double h, double x, double y, double theta, double t, double X0) const override {
        const double C = std::sqrt(magG * (H + h));
        const double ts = 3.5 * h / std::sqrt(H / h);
        const double aux = std::sqrt(3.0 * H / (4.0 * h)) / h;
        const double Xa = -C * t + ts - X0 + x * std::cos(theta) + y * std::sin(theta);
        return H * 1.0 / sqr(std::cosh(aux * Xa));
    }
    D3 deta(double H, double h, double x, double y, double theta, double t, double X0) const {
        const double C = std::sqrt(magG * (H + h));
        const double ts = 3.5 * h / std::sqrt(H / h);
        const double a = std::sqrt(3 * H / (4 * h)) / h;
        const double Xa = -C * t + ts - X0 + x * std::cos(theta) + y * std::sin(theta);
        const double ex = std::exp(2 * a * Xa);
        const double b = 8 * a * h * ex;
        D3 d;
        d.x = b * (1 - ex) / pow3(1 + ex);
        d.y = 2 * a * b * (std::exp(4 * a * Xa) - 4 * ex + 1) / pow4(1 + ex);
        d.z = -4 * sqr(a) * b * (std::exp(6 * a * Xa) - 11 * std::exp(4 * a * Xa) + 11 * ex - 1) / pow5(1 + ex);
        return d;
    }
    D3 velocityW(double H, double h, double x, double y, double theta, double t, double X0,
                 double zz) const override {
        const double C = std::sqrt(magG * (H + h));
        const double e = etaW(H, h, x, y, theta, t, X0);
        const D3 d = deta(H, h, x, y, theta, t, X0);
        const double u =
            C * e / h * (1.0 - e / (4.0 * h) + sqr(h) / (3.0 * e) * (1.0 - 3.0 / 2.0 * sqr(zz / h)) * d.y);
        const double w =
            -C * zz / h * ((1.0 - e / (2.0 * h)) * d.x + sqr(h) / 3.0 * (1.0 - 1.0 / 2.0 * sqr(zz / h)) * d.z);
        return project(u, w);
    }
};

struct Grimshaw : Solitary {
    static double alfa(double H, double h) {
        const double eps = H / h;
        return std::sqrt(0.75 * eps) * (1.0 - 0.625 * eps + (71.0 / 128.0) * eps * eps);
    }
    double etaW(double H, double h, double x, double y, double theta, double t, double X0) const override {
        const double eps = H / h, eps2 = eps * eps, eps3 = eps * eps2;
        const double C = std::sqrt(magG * h) * std::sqrt(1.0 + eps - 0.05 * eps2 - (3.0 / 70.0) * eps3);
        const double ts = 3.5 * h / std::sqrt(H / h);
        const double xa = -C * t + ts - X0 + x * std::cos(theta) + y * std::sin(theta);
        const double al = alfa(H, h);
        const double s = (1.0) / (std::cosh(al * (xa / h)));
        const double s2 = s * s;
        const double q = std::tanh(al * (xa / h));
        const double q2 = q * q;
        return h * (eps * s2 - 0.75 * eps2 * s2 * q2 + eps3 * (0.625 * s2 * q2 - 1.2625 * s2 * s2 * q2));
    }
    D3 velocityW(double H, double h, double x, double y, double theta, double t, double X0,
                 double zz) const override {
        const double eps = H / h, eps2 = eps * eps, eps3 = eps * eps2;
        const double C = std::sqrt(magG * h) * std::sqrt(1.0 + eps - 0.05 * eps2 - (3.0 / 70.0) * eps3);
        const double ts = 3.5 * h / std::sqrt(eps);
        const double xa = -C * t + ts - X0 + x * std::cos(theta) + y * std::sin(theta);
        const double al = alfa(H, h);
        const double s = (1.0) / (std::cosh(al * (xa / h)));
        const double s2 = s * s, s4 = s2 * s2, s6 = s2 * s4;
        const double zh = zz / h, zh2 = zh * zh, zh4 = zh2 * zh2;
        double oa = eps * s2 - eps2 * (-0.25 * s2 + s4 + zh2 * (1.5 * s2 - 2.25 * s4));
        double ob = 0.475 * s2 + 0.2 * s4 - 1.2 * s6;
        double oc = zh2 * (-1.5 * s2 - 3.75 * s4 + 7.5 * s6);
        double od = zh4 * (-0.375 * s2 + (45.0 / 16.0) * s4 - (45.0 / 16.0) * s6);
        const double u = std::sqrt(magG * h) * (oa - eps3 * (ob + oc + od));
        oa = eps * s2 - eps2 * (0.375 * s2 + 2 * s4 + zh2 * (0.5 * s2 - 1.5 * s4));
        ob = (49.0 / 640.0) * s2 - 0.85 * s4 - 3.6 * s6;
        oc = zh2 * ((-13.0 / 16.0) * s2 - (25.0 / 16.0) * s4 + 7.5 * s6);
        od = zh4 * (-0.075 * s2 - 1.125 * s4 - (27.0 / 16.0) * s6);
        const double w = std::sqrt(magG * h) * (oa - eps3 * (ob + oc + od));
        return project(u, w);
    }
};

struct McCowan : Solitary {
    // Newton iterations for McCowan's m (from H/h) and for the surface
    // elevation at a phase position.
    static double solveM(double x0, double H, double h) {
        double x = x0;
        for (int it = 1; it <= 10000; ++it) {
            const double a = x + 1.0 + 2.0 * H / (3.0 * h);
            const double b = 0.5 * x * (1.0 + H / h);
            const double c = 0.5 * x * (1.0 + h / H);
            const double c1 = std::sin(a);
            const double fx = (2.0 / 3.0) * sqr(c1) - x * H / (h * std::tan(b));
            const double r = std::abs(fx);
            if (r < 1.e-5) return x;
            if (it > 1 && r > 10000.0) throw std::runtime_error("McCowan wave model: Newton iterations diverge");
            const double c2 = 1.0 / std::tan(c);
            const double c3 = 1.0 / std::sin(b);
            const double fp = (4.0 / 3.0) * c1 * std::cos(a) - c2 * h / H - b * sqr(c3);
            x -= fx / fp;
        }
        return x;
    }
    static double solveEta(double x0, double h, double xa, double m, double n) {
        double x = x0;
        for (int it = 1; it <= 10000; ++it) {
            const double a = m * (1.0 + x / h);
            const double c1 = std::cos(a), c2 = std::sin(a);
            const double fx = x - (h * n / m * (c2 / (c1 + std::cosh(m * xa / h))));
            const double r = std::abs(fx);
            if (r < 1.e-5) return x;
            if (it > 1 && r > 10000) throw std::runtime_error("McCowan wave model: Newton iterations diverge");
            const double c3 = std::cosh(xa * m / h) + c1;
            const double fp = 1 - n / c3 * (c1 - sqr(c2) / c3);
            x -= fx / fp;
        }
        return x;
    }
    static void mn(double H, double h, double& m, double& n) {
        m = solveM(1, H, h);
        const double c1 = std::sin(m + (1.0 + (2.0 * H / (3.0 * h))));
        n = (2.0 / 3.0) * sqr(c1);
    }
    double etaW(double H, double h, double x, double y, double theta, double t, double X0) const override {
        double m, n;
        mn(H, h, m, n);
        const double C = std::sqrt(((magG * h) / m) * std::tan(m));
        const double ts = 3.5 * h / std::sqrt(H / h);
        const double Xa = -C * t + ts - X0 + x * std::cos(theta) + y * std::sin(theta);
        return solveEta(0.5 * H, h, Xa, m, n);
    }
    D3 velocityW(double H, double h, double x, double y, double theta, double t, double X0,
                 double zz) const override {
        double m, n;
        mn(H, h, m, n);
        const double C = std::sqrt((magG * h) / m * std::tan(m));
        const double ts = 3.5 * h / std::sqrt(H / h);
        const double Xa = -C * t + ts - X0 + x * std::cos(theta) + y * std::sin(theta);
        double oa = C * n * (1.0 + std::cos(m * zz / h) * std::cosh(m * Xa / h));
        const double ob = sqr(std::cos(m * zz / h) + std::cosh(m * Xa / h));
        const double u = oa / ob;
        oa = C * n * std::sin(m * zz / h) * std::sinh(m * Xa / h);
        const double w = oa / ob;
        return project(u, w);
    }
};

// ------------------------------------------------- shallowWaterAbsorption
struct ShallowWaterAbsorption : WaveModel::Impl {
    double timeCoeff(double) const override { return 1; }
    void readCoeffs() override { activeAbsorption = true; }
    void setLevel(double, double, std::vector<double>& level) const override {
        std::fill(level.begin(), level.end(), waterDepthRef);
    }
    // The cell velocities with their (global) x and y components zeroed, as
    // OpenFOAM v1912 does before it treats them as local.
    void setVelocity(double, double, const std::vector<double>&) override {
        U = patchInternalVector(UName);
        for (D3& u : U) u.x = u.y = 0;
    }
    void setAlpha(const std::vector<double>&) override { alpha = patchInternalScalar(alphaName); }
};

std::unique_ptr<WaveModel::Impl> makeImpl(const std::string& t) {
    if (t == "StokesI") return std::make_unique<StokesI>();
    if (t == "StokesII") return std::make_unique<StokesII>();
    if (t == "StokesV") return std::make_unique<StokesV>();
    if (t == "cnoidal") return std::make_unique<Cnoidal>();
    if (t == "streamFunction") return std::make_unique<StreamFunction>();
    if (t == "irregularMultiDirectional") return std::make_unique<IrregularMulti>();
    if (t == "Boussinesq") return std::make_unique<Boussinesq>();
    if (t == "Grimshaw") return std::make_unique<Grimshaw>();
    if (t == "McCowan") return std::make_unique<McCowan>();
    if (t == "shallowWaterAbsorption") return std::make_unique<ShallowWaterAbsorption>();
    return nullptr;
}

}  // namespace

std::vector<std::string> availableWaveModels() {
    return {"StokesI",  "StokesII", "StokesV",  "cnoidal", "streamFunction", "irregularMultiDirectional",
            "Boussinesq", "Grimshaw", "McCowan", "shallowWaterAbsorption"};
}

WaveModel::WaveModel(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
WaveModel::~WaveModel() = default;
const std::vector<D3>& WaveModel::U() const { return impl_->U; }
const std::vector<double>& WaveModel::alpha() const { return impl_->alpha; }
const std::string& WaveModel::type() const { return impl_->type; }
void WaveModel::correct(double t) { impl_->correct(t); }

void WaveModel::write(const std::string& timeDir, const std::string& timeName, int precision) const {
    io::Dictionary d = impl_->dict;
    // waterDepthRef at the case's write precision, as OpenFOAM writes it.
    std::string v;
    io::appendScalar(v, impl_->waterDepthRef, precision);
    if (d.found("waterDepthRef")) d.setText("waterDepthRef", v);
    io::WriteOptions opts;
    std::string s = io::fileHeader(impl_->type, timeName + "/uniform", "waveProperties." + impl_->patchName, opts);
    s += "\n" + d.toString() + "\n" + io::fileFooter();
    fs::create_directories(fs::path(timeDir) / "uniform");
    io::writeFileContents((fs::path(timeDir) / "uniform" / ("waveProperties." + impl_->patchName)).string(), s, false);
}

std::shared_ptr<WaveModel> WaveModel::lookupOrCreate(const FvContext& ctx, label patchi, const std::string& dictName) {
    FieldRegistry& reg = ctx.registry();
    const std::string patchName = ctx.patches().at(patchi).name;
    const std::string key = "waveProperties." + patchName;
    if (auto o = std::dynamic_pointer_cast<WaveModel>(reg.object(key))) return o;

    const std::string caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
    io::ParseOptions po;
    po.caseDir = caseDir;
    const fs::path file = fs::path(caseDir) / "constant" / dictName;
    if (!fs::exists(file)) throw std::runtime_error("patch " + patchName + ": cannot find constant/" + dictName);
    const io::Dictionary all = io::readDictionary(file.string(), po);
    const io::Dictionary* pd = all.findDict(patchName);
    if (!pd) throw std::runtime_error("constant/" + dictName + ": no entry for patch " + patchName);
    const std::string type = pd->get<std::string>("waveModel");
    std::unique_ptr<Impl> impl = makeImpl(type);
    if (!impl) {
        std::string list;
        for (const auto& n : availableWaveModels()) list += " " + n;
        io::refuse("waveModel", "constant/" + dictName + ": patch " + patchName + ": wave model " + type +
                                    " is not supported (available:" + list + ")");
    }
    impl->type = type;
    impl->patchName = patchName;
    impl->ctx = &ctx;
    impl->patchi = patchi;
    // Restart state (<start>/uniform/waveProperties.<patch>), overridden by
    // the constant dictionary.
    if (!reg.dataDir().empty() && !reg.startTimeName().empty()) {
        const fs::path rs = fs::path(reg.dataDir()) / reg.startTimeName() / "uniform" / key;
        if (fs::exists(rs)) impl->dict = io::readDictionary(rs.string(), po);
    }
    impl->dict.merge(*pd);
    (void)impl->dict.get<std::string>("waveModel");

    // Gravity (constant/g).
    const fs::path gp = fs::path(caseDir) / "constant" / "g";
    if (!fs::exists(gp)) throw std::runtime_error("wave model of patch " + patchName + ": needs constant/g");
    const io::Dictionary gd = io::readDictionary(gp.string(), po);
    impl->g = toD3(options_detail::readDimensionedVector(gd, "value"));
    impl->magG = magV(impl->g);

    const MeshGeometry& geo = ctx.mesh().hostGeometry();
    const Patch& p = ctx.patches().at(patchi);
    const label nf = p.size;
    impl->Cf.resize(nf);
    impl->Sf.resize(nf);
    impl->magSf.resize(nf);
    for (label i = 0; i < nf; ++i) {
        impl->Cf[i] = toD3(geo.faceCentres[p.start + i]);
        impl->Sf[i] = toD3(geo.faceAreas[p.start + i]);
        impl->magSf[i] = magV(impl->Sf[i]);
    }
    impl->U.assign(nf, D3{});
    impl->alpha.assign(nf, 0.0);
    impl->readCommon();
    impl->readCoeffs();
    auto model = std::shared_ptr<WaveModel>(new WaveModel(std::move(impl)));
    reg.storeObject(key, model);
    return model;
}

}  // namespace vela::fv::waves
