// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0 OR LicenseRef-VelaCFD-Commercial
// Copyright (c) 2026 Omar Zaki
//
// The parts of the reacting two-phase Euler solver that the multi-region
// solver uses for the fluid regions of chtMultiRegionTwoPhaseEulerFoam
// cases: the region's Courant number and the phases' wall data of the
// two-phase coupled temperature condition.
#include <limits>
#include <stdexcept>
#include <string>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

namespace {

// 0.5 max over the cells of max(sum |a|, sum |b|, sum |c|)/V.
scalar courantKernel(const fv::FvView v, const scalar* a, const scalar* b, const scalar* c) {
    return parallel_max<scalar>(
        v.m.nCells,
        VELA_LAMBDA(label cell) {
            scalar sa = 0, sb = 0, sc = 0;
            for (label k = v.m.cellFaceOffsets[cell]; k < v.m.cellFaceOffsets[cell + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                sa += v.active(f) * absS(a[f]);
                sb += v.active(f) * absS(b[f]);
                sc += v.active(f) * absS(c[f]);
            }
            return maxS(maxS(sa, sb), sc) / v.m.V[cell];
        },
        std::numeric_limits<scalar>::lowest());
}

// max over the cells of sum |a - b|/V.
scalar relativeKernel(const fv::FvView v, const scalar* a, const scalar* b) {
    return parallel_max<scalar>(
        v.m.nCells,
        VELA_LAMBDA(label cell) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[cell]; k < v.m.cellFaceOffsets[cell + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(a[f] - b[f]);
            }
            return s / v.m.V[cell];
        },
        std::numeric_limits<scalar>::lowest());
}

void wallPhaseKernel(label n, label b0, label s0, const fv::FvView v, const thermo::FluidThermo::MixtureView mv,
                     const scalar* p, const scalar* T, const scalar* Tcell, const scalar* alphaTh, const scalar* alphat,
                     const scalar* alpha, scalar* oA, scalar* oK, scalar* oT) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
            oA[k] = alpha[b];
            oK[k] = mv.face(b).Cp(p[b], T[b]) * (alphaTh[b] + (alphat ? alphat[b] : scalar(0)));
            oT[k] = Tcell[v.m.owner[s0 + k]];
        });
}

// OpenFOAM 13 phase kappaEff on a patch: the kappa and Cp the thermo kept
// at its last correct() (kappa + Cp alphat).
void wallPhaseKernel13(label n, label b0, label s0, const fv::FvView v, const scalar* kappaB, const scalar* CpB,
                       const scalar* alphat, const scalar* Tcell, const scalar* alpha, scalar* oA, scalar* oK,
                       scalar* oT) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
            oA[k] = alpha[b];
            oK[k] = kappaB[b] + (alphat ? CpB[b] * alphat[b] : scalar(0));
            oT[k] = Tcell[v.m.owner[s0 + k]];
        });
}

}  // namespace

void TwoPhaseEulerSolver::wallPhaseData13(int i, label patch, Array<scalar>& alpha, Array<scalar>& kappaEff,
                                          Array<scalar>& Tc) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const thermo::FluidThermo& th = *ph.thermo;
    if (th.storedKappaBoundary().empty()) {
        wallPhaseData(i, patch, alpha, kappaEff, Tc);
        return;
    }
    const fv::PatchField<scalar>& pf = th.T().patchField(patch);
    const label n = pf.size();
    alpha.resize(n);
    kappaEff.resize(n);
    Tc.resize(n);
    if (n == 0) return;
    // A laminar phase has no alphat (kappaEff = kappa).
    const scalar* at = ph.alphat && ph.turbulence ? ph.alphat->boundary().data() : nullptr;
    wallPhaseKernel13(n, pf.boundaryStart(), pf.start(), ctx_->view(), th.storedKappaBoundary().data(),
                      th.storedCpBoundary().data(), at, th.T().internal().data(), ph.alpha->boundary().data(),
                      alpha.data(), kappaEff.data(), Tc.data());
}

scalar TwoPhaseEulerSolver::chtCourantNumber(bool relative) const {
    const fv::FvView v = ctx_->view();
    scalar mx =
        courantKernel(v, phi_->values().data(), phases_[0].phi->values().data(), phases_[1].phi->values().data());
    if (relative)
        mx = std::max(mx, relativeKernel(v, phases_[0].phi->values().data(), phases_[1].phi->values().data()));
    return scalar(0.5) * parallel::max(mx) * static_cast<scalar>(time_->deltaT());
}

int TwoPhaseEulerSolver::phaseIndex(const std::string& name) const {
    for (int i = 0; i < nPhases(); ++i)
        if (phases_[static_cast<std::size_t>(i)].name == name) return i;
    return -1;
}

void TwoPhaseEulerSolver::wallPhaseData(int i, label patch, Array<scalar>& alpha, Array<scalar>& kappaEff,
                                        Array<scalar>& Tc) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const thermo::FluidThermo& th = *ph.thermo;
    const fv::PatchField<scalar>& pf = th.T().patchField(patch);
    const label n = pf.size();
    alpha.resize(n);
    kappaEff.resize(n);
    Tc.resize(n);
    if (n == 0) return;
    wallPhaseKernel(n, pf.boundaryStart(), pf.start(), ctx_->view(), th.mixtureView(), pStatic_->boundary().data(),
                    th.T().boundary().data(), th.T().internal().data(), th.alpha().boundary().data(),
                    ph.alphat ? ph.alphat->boundary().data() : nullptr, ph.alpha->boundary().data(), alpha.data(),
                    kappaEff.data(), Tc.data());
}

}  // namespace vela::solvers
