// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// energySpectrum: the turbulence kinetic energy spectrum E(kappa) of U on a
// uniform N x N x N box mesh, written per write time to
// postProcessing/<name>/<time>/<name>.dat (OpenFOAM v1912's table).
//
// Binning as v1912 energySpectrum: cellAddr = k + j N + i N^2 from each
// cell centre's IJK position; U and the cell centres are GATHERED through
// it (slot a takes cell cellAddr[a]); the FFT runs over the slots (last
// index fastest); slot a's energy goes to bin round(|(i, j, k)|) with
// i = round((C - c0 - deltaC/2)/deltaC (N - 1)) of its gathered centre,
// evaluated in the same floating-point order as v1912, so the half-integer
// ties round as they do there.
#include <array>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <limits>
#include <ostream>
#include <sstream>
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
    // Decomposed runs (v2412): the bounds and the cell-centre extents are
    // global; each processor numbers its cells' slots (cellAddr), and the
    // master scatters every processor's U and centres to them
    // (Uijk[cellAddr] = U), where a serial run gathers (Uijk = U[cellAddr]).
    // The cells are taken here in processor order.
    parallel_ = parallel::nRanks() > 1;
    UName_ = dict.getOrDefault<std::string>("U", host.U().name());
    const PolyMesh& m = host.polyMesh();
    const MeshGeometry g = computeGeometry(m);
    const std::vector<Vec3> points = parallel_ ? parallel::allGathervOf(m.points) : m.points;
    const std::vector<Vec3> centres = parallel_ ? parallel::allGathervOf(g.cellCentres) : g.cellCentres;
    const label nC = static_cast<label>(centres.size());
    N_ = static_cast<label>(std::lround(std::cbrt(double(nC))));
    const double inf = std::numeric_limits<double>::max();
    double lo[3] = {inf, inf, inf}, hi[3] = {-inf, -inf, -inf};
    for (const Vec3& p : points) {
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
    // v1912 read(): c0, deltaC = max - min of the cell centres; cellAddr
    // from the rounded positions.
    std::vector<std::array<double, 3>> C(static_cast<std::size_t>(nC));
    double c0[3] = {inf, inf, inf}, cMax[3] = {-inf, -inf, -inf};
    for (label c = 0; c < nC; ++c) {
        const Vec3& x = centres[static_cast<std::size_t>(c)];
        C[static_cast<std::size_t>(c)] = {double(x.x), double(x.y), double(x.z)};
        for (int d = 0; d < 3; ++d) {
            c0[d] = std::min(c0[d], C[static_cast<std::size_t>(c)][static_cast<std::size_t>(d)]);
            cMax[d] = std::max(cMax[d], C[static_cast<std::size_t>(c)][static_cast<std::size_t>(d)]);
        }
    }
    const double deltaC[3] = {cMax[0] - c0[0], cMax[1] - c0[1], cMax[2] - c0[2]};
    const double nm1 = double(N_ - 1);
    if (ok) {
        index_.assign(static_cast<std::size_t>(nC), -1);
        for (label c = 0; c < nC && ok; ++c) {
            const auto& x = C[static_cast<std::size_t>(c)];
            long ijk[3];
            for (int d = 0; d < 3; ++d) {
                const double s = (x[static_cast<std::size_t>(d)] - c0[d]) / deltaC[d] * nm1;
                ijk[d] = std::lround(s);
                if (std::abs(s - double(ijk[d])) > 1e-6 || ijk[d] < 0 || ijk[d] >= N_) ok = false;
            }
            // v1912 writes cellAddr[celli] = k + j N + i N^2.
            const label at = static_cast<label>(ijk[2] + ijk[1] * N_ + ijk[0] * N_ * N_);
            if (ok && index_[static_cast<std::size_t>(c)] < 0)
                index_[static_cast<std::size_t>(c)] = at;
            else
                ok = false;
        }
        // cellAddr must be a permutation (every slot gathered once).
        std::vector<char> seen(static_cast<std::size_t>(nC), 0);
        for (label a2 = 0; a2 < nC && ok; ++a2) {
            char& f = seen[static_cast<std::size_t>(index_[static_cast<std::size_t>(a2)])];
            ok = f == 0;
            f = 1;
        }
    }
    if (ok && parallel_) {
        // The scatter: slot cellAddr[c] holds cell c.
        std::vector<label> slotCell(static_cast<std::size_t>(nC));
        for (label c = 0; c < nC; ++c) slotCell[static_cast<std::size_t>(index_[static_cast<std::size_t>(c)])] = c;
        index_ = std::move(slotCell);
    }
    if (ok) {
        bin_.assign(static_cast<std::size_t>(nC), 0);
        for (label a2 = 0; a2 < nC; ++a2) {
            const auto& x = C[static_cast<std::size_t>(index_[static_cast<std::size_t>(a2)])];
            long ijk[3];
            for (int d = 0; d < 3; ++d) {
                const double cc = x[static_cast<std::size_t>(d)] - c0[d];
                ijk[d] = std::lround((cc - 0.5 * deltaC[d]) / deltaC[d] * nm1);
            }
            bin_[static_cast<std::size_t>(a2)] =
                static_cast<label>(std::lround(std::sqrt(double(ijk[0] * ijk[0] + ijk[1] * ijk[1] + ijk[2] * ijk[2]))));
        }
    }
    if (!ok) {
        io::refuse("functionObjects", dict.path() +
                                          ": energySpectrum needs a uniform N x N x N box mesh of cubic cells "
                                          "(OpenFOAM v1912 drops the function object otherwise)");
    }
    if (log_) {
        // read(): the extents and IJK sizes (Info at the writePrecision).
        std::ostringstream os;
        os.precision(std::max(1, host.caseRef().control().writePrecision));
        os << "Mesh extents (deltax,deltay,deltaz): (" << hi[0] - lo[0] << " " << hi[1] - lo[1] << " " << hi[2] - lo[2]
           << ")\nNumber of cells (Nx,Ny,Nz): (" << N_ << " " << N_ << " " << N_ << ")\n";
        host.log() << os.str();
    }
}

void EnergySpectrum::write() {
    const fv::volVectorField* U = vectorField(UName_);
    if (!U) throw std::runtime_error(name_ + ": energySpectrum: field " + UName_ + " not found");
    std::ostream& log = host_.log();
    const std::vector<Vec3> u = parallel_ ? parallel::allGathervOf(U->internalToHost()) : U->internalToHost();
    if (!parallel::master()) return;
    const std::size_t n = static_cast<std::size_t>(N_), n3 = n * n * n;
    if (log_) log << "Computing FFT\n";
    std::vector<cplx> f[3];
    for (int d = 0; d < 3; ++d) {
        f[d].resize(n3);
        for (std::size_t a = 0; a < n3; ++a) {
            // v1912 gathers U through cellAddr: slot a holds cell cellAddr[a].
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
    if (log_) log << "Computing energy spectrum\n";
    std::vector<double> E(n, 0.0);
    const double norm = double(n3), dk = 2 * M_PI / L_;
    // v1912's fft::forwardTransform renumbers the FFTW output (fftRenumber):
    // slot m of each axis holds FFT index (m + N/2) mod N.
    const std::size_t h = n / 2;
    for (std::size_t a = 0; a < n3; ++a) {
        const std::size_t b = static_cast<std::size_t>(bin_[a]);
        if (b >= n) continue;
        const std::size_t i = a % n, j = (a / n) % n, k = a / (n * n);
        const std::size_t src = (((k + h) % n) * n + (j + h) % n) * n + (i + h) % n;
        double e = 0;
        for (int d = 0; d < 3; ++d) e += std::norm(f[d][src] / norm);
        E[b] += 0.5 * e;
    }
    for (double& e : E) e /= dk;
    if (log_) log << "Writing spectrum\n";
    DatFile out(host_, name_, name_, ".dat", host_.timeName());
    out.header("Turbulence energy spectra");
    out.header("kappa E(kappa)");
    for (std::size_t b = 0; b < n; ++b) out.os() << out.fmt(double(b) * dk) << "\t" << out.fmt(E[b]) << "\n";
}

}  // namespace vela::functionObjects
