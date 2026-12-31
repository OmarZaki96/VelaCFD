// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

// OpenFOAM's serial PCG with its DIC, diagonal or no preconditioner, run on
// the host with the face loops in face order: the iterates of OpenFOAM v1912
// operation for operation. The GPU solvers (multicolour DIC) meet the same
// tolerances by another path; this one is for the places that must follow
// OpenFOAM's path exactly, e.g. a solve that "converges" in one iteration
// against a huge normalisation factor (snappyHexMesh's displacementLaplacian
// shrinker with a quadratic inverseDistance diffusivity).

#include <cmath>
#include <stdexcept>
#include <vector>

#include "vela/core/memory.hpp"
#include "vela/linalg/solver.hpp"

namespace vela::linalg {

namespace {

constexpr scalar kSmall = 1e-20;    // solverPerformance::small_
constexpr scalar kVSmall = 1e-300;  // solverPerformance::vsmall_ (VSMALL)

std::vector<scalar> host(Span<const scalar> s) {
    std::vector<scalar> out(static_cast<std::size_t>(s.size()));
    if (!out.empty()) mem::copyBackendToHost(out.data(), s.data(), out.size() * sizeof(scalar));
    return out;
}

class SequentialPcg final : public LinearSolver {
public:
    explicit SequentialPcg(SolverControls c) : LinearSolver(std::move(c)) {
        if (controls_.solver != "PCG")
            throw std::runtime_error("sequential solver: only PCG is supported (not " + controls_.solver + ")");
        const std::string& p = controls_.preconditioner;
        if (p != "DIC" && p != "diagonal" && p != "none")
            throw std::runtime_error("sequential PCG: preconditioner " + p + " (DIC, diagonal and none are supported)");
    }

    SolverPerformance solve(const LduMatrix& A, Span<scalar> xs, Span<const scalar> bs) override {
        if (A.addressing().hasInterfaces())
            throw std::runtime_error("sequential PCG: matrices with interface couplings are not supported");
        const label n = A.nCells(), nF = A.nFaces();
        const std::vector<scalar> diag = host(A.diag()), upper = host(A.upper()), b = host(bs);
        std::vector<scalar> psi = host(Span<const scalar>(xs.data(), xs.size()));
        const std::vector<label>& l = A.addressing().hostLower();
        const std::vector<label>& u = A.addressing().hostUpper();
        const std::size_t N = static_cast<std::size_t>(n);
        auto Amul = [&](std::vector<scalar>& y, const std::vector<scalar>& x) {
            for (std::size_t c = 0; c < N; ++c) y[c] = diag[c] * x[c];
            for (label f = 0; f < nF; ++f) {
                y[u[f]] += upper[f] * x[l[f]];  // symmetric: lower == upper
                y[l[f]] += upper[f] * x[u[f]];
            }
        };
        auto sumMag = [&](const std::vector<scalar>& v) {
            scalar s = 0;
            for (scalar x : v) s += std::abs(x);
            return s;
        };
        auto sumProd = [&](const std::vector<scalar>& a, const std::vector<scalar>& c) {
            scalar s = 0;
            for (std::size_t i = 0; i < N; ++i) s += a[i] * c[i];
            return s;
        };
        std::vector<scalar> wA(N), rA(N), pA(N);
        SolverPerformance perf;
        perf.solverName = controls_.printedPreconditioner() + "PCG";
        Amul(wA, psi);
        for (std::size_t c = 0; c < N; ++c) rA[c] = b[c] - wA[c];
        // lduMatrix::solver::normFactor: |A psi - xRef| + |b - xRef| with
        // xRef = row sums times the average of psi.
        scalar normFactor;
        {
            std::vector<scalar> tmp(diag);
            for (label f = 0; f < nF; ++f) {
                tmp[u[f]] += upper[f];
                tmp[l[f]] += upper[f];
            }
            scalar avg = 0;
            for (scalar x : psi) avg += x;
            avg /= scalar(n);
            for (std::size_t c = 0; c < N; ++c) tmp[c] *= avg;
            scalar s = 0;
            for (std::size_t c = 0; c < N; ++c) s += std::abs(wA[c] - tmp[c]) + std::abs(b[c] - tmp[c]);
            normFactor = controls_.noNorm ? scalar(1) : s + kSmall;
        }
        perf.initialResidual = sumMag(rA) / normFactor;
        perf.finalResidual = perf.initialResidual;
        const auto converged = [&]() {
            return perf.finalResidual < controls_.tolerance ||
                   (controls_.relTol > kSmall && perf.finalResidual < controls_.relTol * perf.initialResidual);
        };
        if (controls_.minIter > 0 || !converged()) {
            // DICPreconditioner::calcReciprocalD
            std::vector<scalar> rD;
            if (controls_.preconditioner != "none") {
                rD = diag;
                if (controls_.preconditioner == "DIC")
                    for (label f = 0; f < nF; ++f) rD[u[f]] -= upper[f] * upper[f] / rD[l[f]];
                for (scalar& d : rD) d = 1.0 / d;
            }
            const auto precondition = [&]() {
                if (rD.empty()) {
                    wA = rA;
                    return;
                }
                for (std::size_t c = 0; c < N; ++c) wA[c] = rD[c] * rA[c];
                if (controls_.preconditioner != "DIC") return;
                for (label f = 0; f < nF; ++f) wA[u[f]] -= rD[u[f]] * upper[f] * wA[l[f]];
                for (label f = nF - 1; f >= 0; --f) wA[l[f]] -= rD[l[f]] * upper[f] * wA[u[f]];
            };
            scalar wArA = 1e300, wArAold;
            do {
                wArAold = wArA;
                precondition();
                wArA = sumProd(wA, rA);
                if (perf.nIterations == 0) {
                    pA = wA;
                } else {
                    const scalar beta = wArA / wArAold;
                    for (std::size_t c = 0; c < N; ++c) pA[c] = wA[c] + beta * pA[c];
                }
                Amul(wA, pA);
                const scalar wApA = sumProd(wA, pA);
                if (std::abs(wApA) / normFactor < kVSmall) {
                    perf.singular = true;
                    break;
                }
                const scalar alpha = wArA / wApA;
                for (std::size_t c = 0; c < N; ++c) {
                    psi[c] += alpha * pA[c];
                    rA[c] -= alpha * wA[c];
                }
                perf.finalResidual = sumMag(rA) / normFactor;
            } while ((++perf.nIterations < controls_.maxIter && !converged()) ||
                     perf.nIterations < controls_.minIter);
        }
        perf.converged = converged();
        if (N > 0) mem::copyHostToBackend(xs.data(), psi.data(), N * sizeof(scalar));
        return perf;
    }
};

}  // namespace

std::unique_ptr<LinearSolver> makeSequentialSolver(const SolverControls& c) {
    return std::make_unique<SequentialPcg>(c);
}

}  // namespace vela::linalg
