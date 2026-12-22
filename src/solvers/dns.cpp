// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// dnsFoam (OpenFOAM v1912): icoFoam's PISO with a random force in a periodic
// box. The force is an Ornstein-Uhlenbeck process on the wave numbers of a
// shell Klower < |K| < Kupper, projected onto the plane normal to K and
// transformed to physical space every time step. The box is small (the
// force needs a Fourier transform of the whole field), so the forcing and
// the spectrum are computed on the host.
#include "vela/solvers/dns.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <utility>

#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace {

constexpr double kTwoPi = 6.28318530717958647692;
constexpr double kPi = 3.14159265358979323846;

label linearIndex(int i, int j, int k, const std::array<int, 3>& nn) { return k + j * nn[2] + i * nn[1] * nn[2]; }

// Moves the entry of each index to the index shifted by n/2 in every
// direction (OpenFOAM's fftRenumber): data[i] = old[shift(i)].
void renumber(std::vector<std::complex<double>>& f, const std::array<int, 3>& nn) {
    const std::vector<std::complex<double>> old(f);
    const auto shift = [](int i, int n) { return i < n / 2 ? i + n / 2 : i - n / 2; };
    for (int i = 0; i < nn[0]; ++i)
        for (int j = 0; j < nn[1]; ++j)
            for (int k = 0; k < nn[2]; ++k)
                f[linearIndex(i, j, k, nn)] = old[linearIndex(shift(i, nn[0]), shift(j, nn[1]), shift(k, nn[2]), nn)];
}

// Unnormalised 1D transforms along each direction in turn.
void dft(std::vector<std::complex<double>>& f, const std::array<int, 3>& nn, int sign) {
    const std::array<label, 3> stride{static_cast<label>(nn[1]) * nn[2], nn[2], 1};
    std::vector<std::complex<double>> line, out;
    for (int d = 0; d < 3; ++d) {
        const int n = nn[d];
        if (n == 1) continue;
        std::vector<std::complex<double>> w(n);
        for (int m = 0; m < n; ++m) {
            const double a = sign * kTwoPi * m / n;
            w[m] = {std::cos(a), std::sin(a)};
        }
        line.resize(n);
        out.resize(n);
        const label total = static_cast<label>(f.size());
        for (label base = 0; base < total; ++base) {
            // Lines start where the index along d is zero.
            if ((base / stride[d]) % n != 0) continue;
            for (int m = 0; m < n; ++m) line[m] = f[base + m * stride[d]];
            for (int q = 0; q < n; ++q) {
                std::complex<double> s = 0;
                for (int m = 0; m < n; ++m) s += line[m] * w[(static_cast<long long>(m) * q) % n];
                out[q] = s;
            }
            for (int m = 0; m < n; ++m) f[base + m * stride[d]] = out[m];
        }
    }
}

}  // namespace

void dnsTransform(std::vector<std::complex<double>>& f, const std::array<int, 3>& nn, int sign) {
    if (sign > 0) renumber(f, nn);
    dft(f, nn, sign);
    if (sign < 0) renumber(f, nn);
}

DnsRandom::DnsRandom(std::uint32_t seed) : engine_((static_cast<std::uint64_t>(seed) << 16) | 0x330e) {}

double DnsRandom::gaussNormal() {
    if (hasGauss_) {
        hasGauss_ = false;
        return gauss_;
    }
    double rsq, v1, v2;
    do {
        v1 = 2 * scalar01() - 1;
        v2 = 2 * scalar01() - 1;
        rsq = v1 * v1 + v2 * v2;
    } while (rsq >= 1 || rsq == 0);
    const double fac = std::sqrt(-2 * std::log(rsq) / rsq);
    gauss_ = v1 * fac;
    hasGauss_ = true;
    return v2 * fac;
}

void foundationFft(std::vector<std::complex<double>>& f, const std::array<int, 3>& nn, int isign) {
    for (int d = 0; d < 3; ++d)
        if (nn[d] <= 0 || (nn[d] & (nn[d] - 1)))
            io::refuse("fvModels", "OUForce: the number of cells in each direction must be a power of 2 (" +
                                       std::to_string(nn[0]) + " " + std::to_string(nn[1]) + " " +
                                       std::to_string(nn[2]) + ")");
    if (isign < 0) renumber(f, nn);
    const long ntot = static_cast<long>(nn[0]) * nn[1] * nn[2];
    // Interleaved real/imaginary parts, indexed from 1 as in the algorithm.
    double* base = reinterpret_cast<double*>(f.data());
    auto D = [base](long i) -> double& { return base[i - 1]; };
    // OpenFOAM's literal for 2 pi (not the exact double).
    constexpr double twoPi = 6.28318530717959;
    long nprev = 1;
    for (int idim = 3; idim >= 1; --idim) {
        const long n = nn[idim - 1];
        const long nrem = ntot / (n * nprev);
        const long ip1 = nprev << 1, ip2 = ip1 * n, ip3 = ip2 * nrem;
        // Bit reversal along this direction.
        long i2rev = 1;
        for (long i2 = 1; i2 <= ip2; i2 += ip1) {
            if (i2 < i2rev) {
                for (long i1 = i2; i1 <= i2 + ip1 - 2; i1 += 2) {
                    for (long i3 = i1; i3 <= ip3; i3 += ip2) {
                        const long i3rev = i2rev + i3 - i2;
                        std::swap(D(i3), D(i3rev));
                        std::swap(D(i3 + 1), D(i3rev + 1));
                    }
                }
            }
            long ibit = ip2 >> 1;
            while (ibit >= ip1 && i2rev > ibit) {
                i2rev -= ibit;
                ibit >>= 1;
            }
            i2rev += ibit;
        }
        // Danielson-Lanczos butterflies with the trigonometric recurrence.
        for (long ifp1 = ip1; ifp1 < ip2;) {
            const long ifp2 = ifp1 << 1;
            const double theta = double(isign) * twoPi / double(ifp2 / ip1);
            double wtemp = std::sin(0.5 * theta);
            const double wpr = -2.0 * wtemp * wtemp;
            const double wpi = std::sin(theta);
            double wr = 1.0, wi = 0.0;
            for (long i3 = 1; i3 <= ifp1; i3 += ip1) {
                for (long i1 = i3; i1 <= i3 + ip1 - 2; i1 += 2) {
                    for (long i2 = i1; i2 <= ip3; i2 += ifp2) {
                        const long k1 = i2, k2 = k1 + ifp1;
                        const double a = wr * D(k2), b = wi * D(k2 + 1);
                        const double tempr = a - b;
                        const double c = wr * D(k2 + 1), e = wi * D(k2);
                        const double tempi = c + e;
                        D(k2) = D(k1) - tempr;
                        D(k2 + 1) = D(k1 + 1) - tempi;
                        D(k1) += tempr;
                        D(k1 + 1) += tempi;
                    }
                }
                wtemp = wr;
                const double p = wtemp * wpr, q = wi * wpi;
                wr = (p - q) + wr;
                const double r = wi * wpr, t = wtemp * wpi;
                wi = (r + t) + wi;
            }
            ifp1 = ifp2;
        }
        nprev *= n;
    }
    if (isign > 0) renumber(f, nn);
    const double recRootN = 1.0 / std::sqrt(double(ntot));
    for (auto& v : f) v = std::complex<double>(v.real() * recRootN, v.imag() * recRootN);
}

WaveNumberMesh makeWaveNumbers(const std::vector<Vec3>& points, const std::vector<Vec3>& centres) {
    WaveNumberMesh m;
    const scalar big = std::numeric_limits<scalar>::max();
    Vec3 lo{big, big, big}, hi{-big, -big, -big}, corner{-big, -big, -big};
    for (const Vec3& p : points) {
        lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    for (const Vec3& c : centres)
        corner = Vec3{std::max(corner.x, c.x), std::max(corner.y, c.y), std::max(corner.z, c.z)};
    const Vec3 span = hi - lo;
    const Vec3 cellL = 2.0 * (hi - corner);
    const scalar spanC[3] = {span.x, span.y, span.z}, cellC[3] = {cellL.x, cellL.y, cellL.z};
    scalar l[3];
    long long nTot = 1;
    for (int d = 0; d < 3; ++d) {
        m.nn[d] = static_cast<int>(static_cast<long long>(spanC[d] / cellC[d] + 0.5));
        nTot *= m.nn[d];
        l[d] = spanC[d];
        if (m.nn[d] > 1) l[d] -= cellC[d];
    }
    m.l = Vec3{l[0], l[1], l[2]};
    if (nTot != static_cast<long long>(centres.size()))
        io::refuse("constant/polyMesh",
                   "dnsFoam needs a box of uniform hexahedra in mesh order (k fastest): the "
                   "cell count " +
                       std::to_string(centres.size()) + " is not " + std::to_string(nTot));
    m.K.resize(centres.size());
    for (int i = 0; i < m.nn[0]; ++i) {
        const scalar k1 = (i - m.nn[0] / 2) * kTwoPi / l[0];
        for (int j = 0; j < m.nn[1]; ++j) {
            const scalar k2 = (j - m.nn[1] / 2) * kTwoPi / l[1];
            for (int k = 0; k < m.nn[2]; ++k) {
                const scalar k3 = (k - m.nn[2] / 2) * kTwoPi / l[2];
                m.K[linearIndex(i, j, k, m.nn)] = Vec3{k1, k2, k3};
            }
        }
    }
    const Vec3& a = m.K.back();
    const Vec3& b = m.K.front();
    m.kmax = mag(Vec3{std::max(std::abs(a.x), std::abs(b.x)), std::max(std::abs(a.y), std::abs(b.y)),
                      std::max(std::abs(a.z), std::abs(b.z))});
    return m;
}

DnsSolver::DnsSolver(const std::string& caseDir, std::ostream& log)
    : IcoSolver(caseDir, log, [] {
          Setup s;
          s.noPressureReference = true;
          s.plainPiso = true;
          return s;
      }()) {
    if (parallel::active())
        io::refuse("dnsFoam", "dnsFoam transforms the whole box: decomposed runs are not supported");
    const std::string graphFormat = case_.control().dict.getOrDefault<std::string>("graphFormat", "raw");
    if (graphFormat != "raw")
        io::refuse("system/controlDict",
                   "dnsFoam writes the energy spectrum in graphFormat raw only, not " + graphFormat);
    // pisoControl reads it; dnsFoam's loop has no non-orthogonal correctors.
    if (const io::Dictionary* piso = case_.fvSolution().findDict(algorithm_))
        piso->findEntry("nNonOrthogonalCorrectors");
    K_ = makeWaveNumbers(polyMesh_->points, mesh_->hostGeometry().cellCentres);

    const io::Dictionary& d = turbulenceProps_->dict;
    alpha_ = d.get<scalar>("UOalpha");
    sigma_ = d.get<scalar>("UOsigma");
    kUpper_ = d.get<scalar>("UOKupper");
    kLower_ = d.get<scalar>("UOKlower");
    scale_ = (kUpper_ - kLower_) * std::pow(scalar(K_.K.size()), 1.0 / 3);
    deltaT_ = time_->deltaT();
    rootDeltaT_ = std::sqrt(deltaT_);

    const scalar sqrKupper = kUpper_ * kUpper_, sqrKlower = kLower_ * kLower_ + 1e-15;
    uo_.assign(K_.K.size(), cvec{});
    for (std::size_t i = 0; i < uo_.size(); ++i) {
        const scalar sqrK = magSqr(K_.K[i]);
        if (sqrK < sqrKupper && sqrK > sqrKlower) {
            const cvec w = weinerProcess();
            for (int c = 0; c < 3; ++c) uo_[i][c] = double(scale_ * sigma_) * w[c];
        }
    }
    force_ = Array<Vec3>(static_cast<std::size_t>(ctx_->nCells()));
}

DnsSolver::cvec DnsSolver::weinerProcess() {
    // The six Gaussian samples in the order the v1912 build evaluates the
    // arguments of complexVector(complex(x), complex(y), complex(z)): right
    // to left, the imaginary part of z first.
    double g[6];
    for (int n = 5; n >= 0; --n) g[n] = random_.gaussNormal();
    cvec w;
    for (int c = 0; c < 3; ++c) w[c] = double(rootDeltaT_) * std::complex<double>(g[2 * c], g[2 * c + 1]);
    return w;
}

void DnsSolver::advanceForcing() {
    const scalar sqrKupper = kUpper_ * kUpper_, sqrKlower = kLower_ * kLower_ + 1e-15;
    label count = 0;
    for (std::size_t i = 0; i < uo_.size(); ++i) {
        const scalar sqrK = magSqr(K_.K[i]);
        if (sqrK < sqrKupper && sqrK > sqrKlower) {
            ++count;
            const cvec w = weinerProcess();
            for (int c = 0; c < 3; ++c)
                uo_[i][c] = double(1.0 - alpha_ * deltaT_) * uo_[i][c] + double(scale_ * sigma_) * w[c];
        }
    }
    log_ << "    Number of forced K = " << count << "\n";
}

void DnsSolver::addMomentumResistance(fv::fvVectorMatrix& UEqn) {
    if (forceTimeIndex_ != time_->timeIndex()) {
        forceTimeIndex_ = time_->timeIndex();
        advanceForcing();
        // force = ReImSum(reverse((K/(|K| + 1e-6)) ^ UO) / sqrt(N)).
        const std::size_t N = uo_.size();
        std::array<std::vector<std::complex<double>>, 3> f;
        for (auto& c : f) c.resize(N);
        for (std::size_t i = 0; i < N; ++i) {
            const Vec3& k = K_.K[i];
            const scalar m = mag(k) + 1.0e-6;
            const Vec3 h{k.x / m, k.y / m, k.z / m};
            const cvec& u = uo_[i];
            f[0][i] = double(h.y) * u[2] - double(h.z) * u[1];
            f[1][i] = double(h.z) * u[0] - double(h.x) * u[2];
            f[2][i] = double(h.x) * u[1] - double(h.y) * u[0];
        }
        const scalar recRootN = 1.0 / std::sqrt(scalar(N));
        std::vector<Vec3> force(N);
        for (int c = 0; c < 3; ++c) {
            dnsTransform(f[c], K_.nn, +1);
            for (std::size_t i = 0; i < N; ++i) {
                const std::complex<double> v = f[c][i] * double(recRootN);
                (c == 0 ? force[i].x : c == 1 ? force[i].y : force[i].z) = v.real() + v.imag();
            }
        }
        logGlobalProperties(force);
        force_.assign(force);
    }
    UEqn.addSource(force_, 1);
}

void DnsSolver::logGlobalProperties(const std::vector<Vec3>& force) {
    const std::vector<Vec3> U = U_->internalToHost();
    const auto gradU = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")")).internalToHost();
    const double n = static_cast<double>(U.size());
    double sk = 0, se = 0, sf = 0;
    for (std::size_t i = 0; i < U.size(); ++i) {
        sk += magSqr(U[i]);
        const Tensor& g = gradU[i];
        const Tensor t{g.xx + g.xx, g.xy + g.yx, g.xz + g.zx, g.yx + g.xy, g.yy + g.yy,
                       g.yz + g.zy, g.zx + g.xz, g.zy + g.yz, g.zz + g.zz};
        se += magSqr(t);
        sf += dot(U[i], force[i]);
    }
    const std::string t = time_->timeName();
    log_ << "k(" << t << ") = " << num(3.0 / 2.0 * (sk / n)) << "\n";
    log_ << "epsilon(" << t << ") = " << num(0.5 * turbulence_->nu() * (se / n)) << "\n";
    log_ << "U.f(" << t << ") = " << num(181.0 * (sf / n)) << "\n";
}

void DnsSolver::extraWriteData(std::vector<io::FieldData>& /*data*/) const {
    const std::string dir = case_.dataDir() + "/graphs/" + time_->timeName();
    writeEnergySpectrum(U_->internalToHost(), K_, dir, case_.control().writePrecision);
}

void writeEnergySpectrum(const std::vector<Vec3>& U, const WaveNumberMesh& K, const std::string& dir, int precision,
                         bool foundation) {
    const std::size_t N = U.size();
    const scalar recRootN = 1.0 / std::sqrt(scalar(N));
    std::array<std::vector<std::complex<double>>, 3> f;
    for (int c = 0; c < 3; ++c) {
        f[c].resize(N);
        for (std::size_t i = 0; i < N; ++i) f[c][i] = c == 0 ? U[i].x : c == 1 ? U[i].y : U[i].z;
        if (foundation) {
            foundationFft(f[c], K.nn, +1);
        } else {
            dnsTransform(f[c], K.nn, -1);
            for (auto& v : f[c]) v *= recRootN;
        }
    }
    // |z| as OpenFOAM 13 computes it (sqrt of the squared magnitude).
    auto cmag = [foundation](const std::complex<double>& z) {
        return foundation ? std::sqrt(z.real() * z.real() + z.imag() * z.imag()) : std::abs(z);
    };
    const long nSub = static_cast<long>(std::pow(scalar(N), 1.0 / 3) * std::pow(1.0 / 3, 0.5) - 0.5);
    const scalar kmax = K.kmax * std::pow(1.0 / 3, 0.5);
    const scalar dk = kmax / nSub;
    std::vector<scalar> x(nSub), y(nSub, 0.0), weight(nSub, 0.0);
    for (long a = 0; a < nSub; ++a) x[a] = (a + 1) * dk;
    for (std::size_t l = 0; l < N; ++l) {
        const scalar kmag = mag(K.K[l]);
        for (long a = 0; a < nSub; ++a) {
            if (kmag <= ((a + 1) * dk + dk / 2.0) && kmag > ((a + 1) * dk - dk / 2.0)) {
                const scalar dist = dk / 2.0 - std::abs((a + 1) * dk - kmag);
                const Vec3 e{scalar(cmag(f[0][l])), scalar(cmag(f[1][l])), scalar(cmag(f[2][l]))};
                y[a] += dist * magSqr(e);
                weight[a] += dist;
            }
        }
    }
    const scalar l0 = K.l.x * (scalar(K.nn[0]) / (scalar(K.nn[0]) - 1.0));
    const scalar factor = std::pow(l0 / (2.0 * kPi), 3.0);
    for (long a = 0; a < nSub; ++a) {
        if (weight[a] > 0) y[a] /= weight[a];
        y[a] *= x[a] * x[a] * 4.0 * kPi;
        y[a] *= factor;
        y[a] /= scalar(N);
    }
    std::filesystem::create_directories(dir);
    std::ofstream os(dir + "/Ek.xy");
    os << std::setprecision(precision);
    if (foundation) {
        // OpenFOAM 13's raw set writer: columns precision + 7 wide, a header.
        const int w = precision + 7;
        os << '#' << ' ' << std::setw(w - 2) << "k" << ' ' << std::setw(w) << "E(k)" << '\n';
        for (long a = 0; a < nSub; ++a) os << std::setw(w) << x[a] << ' ' << std::setw(w) << y[a] << '\n';
    } else {
        for (long a = 0; a < nSub; ++a) os << std::setw(10) << x[a] << ' ' << std::setw(10) << y[a] << '\n';
    }
    if (!os) throw std::runtime_error("cannot write " + dir + "/Ek.xy");
}

}  // namespace vela::solvers
