// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// energySpectrum: the turbulence kinetic energy spectrum E(kappa) of U on a
// uniform N x N x N box mesh, written per write time to
// postProcessing/<name>/<time>/<name>.dat (OpenFOAM v1912's table).
//
// Binning (matched against v1912 with single Fourier modes): along each
// axis FFT index m counts as m + 1 below N/2 and N - m from N/2 up, and a
// mode goes to the bin nearest to the length of that index vector. v1912
// gets these numbers from the cell centres in floating point, so with a
// box size that is not a power of two round-off moves some modes one bin;
// VelaCFD keeps the exact-arithmetic binning (reported as approximated).
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

using cplx = std::complex<double>;

// In-place 1D DFT of n values with stride: radix-2 FFT when n is a power
// of two, else the direct sum.
void dft(cplx* a, std::size_t n, std::size_t stride, std::vector<cplx>& work) {
    work.resize(n);
    for (std::size_t i = 0; i < n; ++i) work[i] = a[i * stride];
    const double tau = -2 * M_PI / double(n);
    if ((n & (n - 1)) == 0) {
        for (std::size_t i = 1, j = 0; i < n; ++i) {
            std::size_t bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) std::swap(work[i], work[j]);
        }
        for (std::size_t len = 2; len <= n; len <<= 1) {
            const cplx wl = std::polar(1.0, tau * double(n / len));
            for (std::size_t i = 0; i < n; i += len) {
                cplx w = 1;
                for (std::size_t k = 0; k < len / 2; ++k) {
                    const cplx u = work[i + k], v = work[i + k + len / 2] * w;
                    work[i + k] = u + v;
                    work[i + k + len / 2] = u - v;
                    w *= wl;
                }
            }
        }
        for (std::size_t i = 0; i < n; ++i) a[i * stride] = work[i];
        return;
    }
    for (std::size_t k = 0; k < n; ++k) {
        cplx s = 0;
        for (std::size_t i = 0; i < n; ++i) s += work[i] * std::polar(1.0, tau * double((i * k) % n));
        a[k * stride] = s;
    }
}

}  // namespace

EnergySpectrum::EnergySpectrum(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (parallel::nRanks() > 1) io::refuse("functionObjects", dict.path() + ": energySpectrum in parallel runs");
    UName_ = dict.getOrDefault<std::string>("U", host.U().name());
    const PolyMesh& m = host.polyMesh();
    const MeshGeometry g = computeGeometry(m);
    const label nC = m.nCells;
    N_ = static_cast<label>(std::lround(std::cbrt(double(nC))));
    const double inf = std::numeric_limits<double>::max();
    double lo[3] = {inf, inf, inf}, hi[3] = {-inf, -inf, -inf};
    for (const Vec3& p : m.points) {
        const double x[3] = {double(p.x), double(p.y), double(p.z)};
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], x[d]);
            hi[d] = std::max(hi[d], x[d]);
        }
    }
    L_ = hi[0] - lo[0];
    // OpenFOAM v1912 drops the function object (with a warning) unless the
    // mesh is an isotropic structured N x N x N box.
    bool ok = label(N_) * N_ * N_ == nC && N_ > 0;
    if (ok && (N_ & (N_ - 1)) != 0) {
        // v1912's FFT gives wrong spectra for other sizes.
        io::refuse("functionObjects", dict.path() + ": energySpectrum on a " + std::to_string(N_) +
                                          "^3 mesh (only "
                                          "powers of two: OpenFOAM v1912's spectrum is wrong for other sizes)");
    }
    for (int d = 0; d < 3 && ok; ++d) ok = std::abs((hi[d] - lo[d]) - L_) <= 1e-9 * L_;
    const double dx = L_ / double(N_);
    if (ok) {
        index_.assign(static_cast<std::size_t>(nC), -1);
        for (label c = 0; c < nC && ok; ++c) {
            const double x[3] = {double(g.cellCentres[c].x), double(g.cellCentres[c].y), double(g.cellCentres[c].z)};
            long ijk[3];
            for (int d = 0; d < 3; ++d) {
                const double s = (x[d] - lo[d]) / dx - 0.5;
                ijk[d] = std::lround(s);
                if (std::abs(s - double(ijk[d])) > 1e-6 || ijk[d] < 0 || ijk[d] >= N_) ok = false;
            }
            const label at = static_cast<label>((ijk[2] * N_ + ijk[1]) * N_ + ijk[0]);
            if (ok && index_[at] < 0)
                index_[at] = c;
            else
                ok = false;
        }
    }
    if (ok) {
        int e = 0;
        if (std::frexp(L_, &e) != 0.5) {
            io::notices().approximated(
                dict.sourceName(), "functions/" + name_,
                "energySpectrum: OpenFOAM v1912 computes the wave number of each mode from the cell centres with "
                "round-off, which moves some modes one bin up or down unless the box size is a power of two; "
                "VelaCFD bins as v1912 does in exact arithmetic");
        }
    }
    if (!ok) {
        io::refuse("functionObjects", dict.path() +
                                          ": energySpectrum needs a uniform N x N x N box mesh of cubic cells "
                                          "(OpenFOAM v1912 drops the function object otherwise)");
    }
}

void EnergySpectrum::write() {
    const fv::volVectorField* U = vectorField(UName_);
    if (!U) throw std::runtime_error(name_ + ": energySpectrum: field " + UName_ + " not found");
    std::ostream& log = host_.log();
    const std::vector<Vec3> u = U->internalToHost();
    const std::size_t n = static_cast<std::size_t>(N_), n3 = n * n * n;
    if (log_) log << "Computing FFT\n";
    std::vector<cplx> f[3];
    for (int d = 0; d < 3; ++d) {
        f[d].resize(n3);
        for (std::size_t a = 0; a < n3; ++a) {
            const Vec3& v = u[static_cast<std::size_t>(index_[a])];
            f[d][a] = d == 0 ? double(v.x) : d == 1 ? double(v.y) : double(v.z);
        }
        std::vector<cplx> work;
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t j = 0; j < n; ++j) dft(&f[d][(k * n + j) * n], n, 1, work);
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t i = 0; i < n; ++i) dft(&f[d][k * n * n + i], n, n, work);
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i) dft(&f[d][j * n + i], n, n * n, work);
    }
    if (log_) log << "Computing wave numbers\n";
    // The wave-number index of FFT index m, as OpenFOAM v1912 bins them:
    // m + 1 below N/2, N - m from N/2 up; a mode goes to the bin nearest to
    // the length of its index vector.
    std::vector<long> gi(n);
    for (std::size_t m = 0; m < n; ++m) gi[m] = 2 * m < n ? long(m) + 1 : long(n - m);
    if (log_) log << "Computing energy spectrum\n";
    std::vector<double> E(n, 0.0);
    const double norm = 1.0 / double(n3), dk = 2 * M_PI / L_;
    for (std::size_t k = 0; k < n; ++k)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i) {
                const long s = gi[i] * gi[i] + gi[j] * gi[j] + gi[k] * gi[k];
                long b = std::lround(std::sqrt(double(s)));
                // Exact rounding: (2b - 1)^2 <= 4s < (2b + 1)^2.
                while ((2 * b + 1) * (2 * b + 1) <= 4 * s) ++b;
                while (b > 0 && (2 * b - 1) * (2 * b - 1) > 4 * s) --b;
                if (b >= long(n)) continue;
                const std::size_t a = (k * n + j) * n + i;
                double e = 0;
                for (int d = 0; d < 3; ++d) e += std::norm(f[d][a] * norm);
                E[static_cast<std::size_t>(b)] += 0.5 * e / dk;
            }
    if (log_) log << "Writing spectrum\n";
    DatFile out(host_, name_, name_, ".dat", host_.timeName());
    out.header("Turbulence energy spectra");
    out.header("kappa E(kappa)");
    for (std::size_t b = 0; b < n; ++b) out.os() << out.fmt(double(b) * dk) << "\t" << out.fmt(E[b]) << "\n";
}

}  // namespace vela::functionObjects
