// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's OUForce fvModel (translated to type foundationOUForce): the
// random forcing of isotropic turbulence in a periodic box (the tutorial
// incompressibleFluid/boxTurb16). An Ornstein-Uhlenbeck process lives on
// the wave numbers K of the box with kLower < |K| < kUpper:
//   OU <- (1 - alpha dt) OU + scale sigma sqrt(dt) W,
//   scale = (kUpper - kLower) N^(1/3),
// W six standard-normal samples per wave number (OpenFOAM 13's
// standardNormal on the generator seeded 0, drawn in the order the
// OpenFOAM 13 build evaluates complexVector(complex(.,.), ...): right to
// left). Every momentum equation the solver builds advances the process
// once and takes the body force
//   ReImSum(reverseFFT((K/(|K| + 1e-6)) ^ OU)).
// The box is small and the transform needs the whole field, so the force is
// computed on the host. At write times graphs/<time>/Ek.xy holds the energy
// spectrum of U.

#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/fv_options.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/solvers/dns.hpp"

namespace vela::fv {

namespace {

using cvec = std::array<std::complex<double>, 3>;

class FoundationOUForce final : public FvOption {
public:
    FoundationOUForce(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        if (!host_.deltaT)
            io::refuse("fvModels",
                       name_ + ": OUForce is only supported in incompressible solvers (incompressibleFluid)");
        const io::Dictionary& c = coeffs();
        UName_ = c.getOrDefault<std::string>("U", "U");
        setFieldNames({UName_});
        alpha_ = c.get<double>("alpha");
        sigma_ = c.get<double>("sigma");
        kUpper_ = c.get<double>("kUpper");
        kLower_ = c.get<double>("kLower");
        K_ = solvers::makeWaveNumbers(host_.polyMesh.points, host_.ctx.mesh().hostGeometry().cellCentres);
        for (int d = 0; d < 3; ++d)
            if (K_.nn[d] <= 0 || (K_.nn[d] & (K_.nn[d] - 1)))
                io::refuse("fvModels", name_ + ": OUForce needs a power of 2 cells in each direction");
        const std::size_t N = K_.K.size();
        scale_ = (kUpper_ - kLower_) * std::pow(double(N), 1.0 / 3);
        const double dt = host_.deltaT();
        ou_.assign(N, cvec{});
        for (std::size_t i = 0; i < N; ++i)
            if (forced(i)) ou_[i] = scaled(scale_ * sigma_, weiner(dt));
    }

    void addSup(fvVectorMatrix& eqn, label) override {
        U_ = &eqn.psi();
        const double dt = host_.deltaT();
        for (std::size_t i = 0; i < ou_.size(); ++i) {
            if (!forced(i)) continue;
            const cvec w = scaled(scale_ * sigma_, weiner(dt));
            const cvec o = scaled(1.0 - alpha_ * dt, ou_[i]);
            for (int c = 0; c < 3; ++c) ou_[i][c] = o[c] + w[c];
        }
        const std::size_t N = ou_.size();
        std::array<std::vector<std::complex<double>>, 3> f;
        for (auto& c : f) c.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            const Vec3& k = K_.K[i];
            const double m = double(mag(k)) + 1.0e-6;
            const double hx = double(k.x) / m, hy = double(k.y) / m, hz = double(k.z) / m;
            const cvec& u = ou_[i];
            // (K/(|K| + 1e-6)) ^ OU, real and imaginary parts apart.
            for (int part = 0; part < 2; ++part) {
                auto g = [&](int c) { return part == 0 ? u[c].real() : u[c].imag(); };
                const double x = hy * g(2) - hz * g(1), y = hz * g(0) - hx * g(2), z = hx * g(1) - hy * g(0);
                if (part == 0) {
                    f[0][i] = {x, 0};
                    f[1][i] = {y, 0};
                    f[2][i] = {z, 0};
                } else {
                    f[0][i] = {f[0][i].real(), x};
                    f[1][i] = {f[1][i].real(), y};
                    f[2][i] = {f[2][i].real(), z};
                }
            }
        }
        for (auto& c : f) solvers::foundationFft(c, K_.nn, -1);
        std::vector<Vec3> force(N);
        for (std::size_t i = 0; i < N; ++i)
            force[i] = Vec3{scalar(f[0][i].real() + f[0][i].imag()), scalar(f[1][i].real() + f[1][i].imag()),
                            scalar(f[2][i].real() + f[2][i].imag())};
        Array<Vec3> su(N);
        su.assign(force);
        eqn.addSource(su, 1);
    }

    // graphs/<time>/Ek.xy under postProcessing, as OpenFOAM 13 writes it.
    void write(const std::string& timeDir) const override {
        if (!U_) return;
        const std::string timeName = std::filesystem::path(timeDir).filename().string();
        solvers::writeEnergySpectrum(U_->internalToHost(), K_, host_.caseDir + "/postProcessing/graphs/" + timeName,
                                     host_.writePrecision, true);
    }

private:
    bool forced(std::size_t i) const {
        const double sqrK = double(magSqr(K_.K[i]));
        return sqrK < kUpper_ * kUpper_ && sqrK > kLower_ * kLower_ + 1e-15;
    }
    static cvec scaled(double s, const cvec& v) {
        cvec r;
        for (int c = 0; c < 3; ++c) r[c] = {s * v[c].real(), s * v[c].imag()};
        return r;
    }
    // sqrt(dt) * complexVector(complex(n0, n1), complex(n2, n3), complex(n4, n5)),
    // the samples drawn n5 first.
    cvec weiner(double dt) {
        double g[6];
        for (int n = 5; n >= 0; --n) g[n] = lagrangian::standardNormal13(rnd_);
        cvec w;
        for (int c = 0; c < 3; ++c) w[c] = {g[2 * c], g[2 * c + 1]};
        return scaled(std::sqrt(dt), w);
    }

    std::string UName_;
    double alpha_ = 0, sigma_ = 0, kUpper_ = 0, kLower_ = 0, scale_ = 0;
    solvers::WaveNumberMesh K_;
    lagrangian::Random13 rnd_{0};
    std::vector<cvec> ou_;
    const volVectorField* U_ = nullptr;
};

}  // namespace

std::unique_ptr<FvOption> makeOUForceOption(const std::string& name, const std::string& type,
                                            const io::Dictionary& dict, const OptionsHost& host) {
    if (type != "foundationOUForce") return nullptr;
    return std::make_unique<FoundationOUForce>(name, type, dict, host);
}

}  // namespace vela::fv
