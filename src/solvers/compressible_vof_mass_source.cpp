// VelaCFD - GPU-accelerated CFD solver
// Copyright (c) 2026 Omar Zaki. Licensed under the PolyForm Noncommercial
// License 1.0.0; see LICENSE for details.

// OpenFOAM 14 massSource fvModels of one phase in compressibleVoF. Each adds
// S_i = V_i/V_zone massFlowRate (kg/s) to its phase's continuity
// (fvTotalSource::addSource, an explicit source), so the phase terms are
// contErr_i -= S_i/V_i, the alpha equation's Su (sourceProxy), the p_rgh
// equation's S_i/rho_i and the energy equation's S_i he_i(p, T_s) with the
// temperature of the T `sources` condition. The terms follow OpenFOAM's
// fvMatrix arithmetic (source -S, Su() = -source/V, (M & psi) =
// (diag psi - source)/V) so that results agree to round-off.

#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/compressible_inter.hpp"

namespace vela::solvers {

namespace {

struct PhaseMassSource {
    int phase = 1;
    Array<scalar> S, T;
    Array<Vec3> U;
};

}  // namespace

static std::vector<PhaseMassSource> phaseMassSources(const fv::FvOptions& options, const std::string& alpha1,
                                                     const std::string& alpha2) {
    std::vector<PhaseMassSource> out;
    for (const auto& o : options.options()) {
        auto* ps = dynamic_cast<fv::VoFPhaseSource*>(o.get());
        if (!ps) continue;
        PhaseMassSource m;
        if (!ps->phaseMass(m.S, m.T, m.U)) continue;
        const std::string& a = ps->phaseFraction();
        if (a == alpha1)
            m.phase = 1;
        else if (a == alpha2)
            m.phase = 2;
        else
            io::refuse("fvModels", o->name() + ": phase fraction " + a + " is not one of the two phases (" + alpha1 +
                                       ", " + alpha2 + ")");
        out.push_back(std::move(m));
    }
    return out;
}

void CompressibleInterSolver::phaseMassRates(Array<scalar>& m1, Array<scalar>& m2) const {
    // fvModels().source(alpha_i, rho_i) & rho_i = S_i/V_i.
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    m1 = Array<scalar>(nc);
    m2 = Array<scalar>(nc);
    {
        scalar* a = m1.data();
        scalar* b = m2.data();
        parallel_for(nc, VELA_LAMBDA(label c) { a[c] = b[c] = 0; });
    }
    for (const PhaseMassSource& m : phaseMassSources(*fvOptions_, alpha1_->name(), alpha2_->name())) {
        scalar* o = (m.phase == 1 ? m1 : m2).data();
        const scalar* S = m.S.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] += (-S[c]) / (-v.m.V[c]); });
    }
}

void CompressibleInterSolver::phaseMassAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp, bool add) const {
    // alphaSuSp: phase 1's sourceProxy(alpha1, rho1, alpha1): Su +=
    // alpha2/rho1 S/V; phase 2's: Su -= alpha1/rho2 S/V. No Sp.
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    scalar* su = Su.data();
    scalar* sp = Sp.data();
    if (!add) parallel_for(nc, VELA_LAMBDA(label c) { su[c] = sp[c] = 0; });
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    for (const PhaseMassSource& m : phaseMassSources(*fvOptions_, alpha1_->name(), alpha2_->name())) {
        const bool one = m.phase == 1;
        const scalar* r = (one ? thermo1_ : thermo2_)->rhoField()->internal().data();
        const scalar* S = m.S.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar mSu = (-(-S[c])) / v.m.V[c];
                if (one)
                    su[c] += (a2[c] / r[c]) * mSu;
                else
                    su[c] -= (a1[c] / r[c]) * mSu;
            });
    }
}

void CompressibleInterSolver::phaseMassPressureSource(Array<scalar>& diag, Array<scalar>& source, bool add) const {
    // sourceProxy(alpha_i, rho_i, p_rgh)/rho_i: the source -S_i/rho_i.
    const label nc = ctx_->nCells();
    if (!add) {
        diag = Array<scalar>(nc);
        source = Array<scalar>(nc);
        scalar* d = diag.data();
        scalar* s = source.data();
        parallel_for(nc, VELA_LAMBDA(label c) { d[c] = s[c] = 0; });
    }
    scalar* s = source.data();
    for (const PhaseMassSource& m : phaseMassSources(*fvOptions_, alpha1_->name(), alpha2_->name())) {
        const scalar* r = (m.phase == 1 ? thermo1_ : thermo2_)->rhoField()->internal().data();
        const scalar* S = m.S.data();
        parallel_for(nc, VELA_LAMBDA(label c) { s[c] += (-S[c]) / r[c]; });
    }
}

void CompressibleInterSolver::phaseMassEnergy(Array<scalar>& rhs) const {
    // (e_iSource & e_i) = S_i he_i(p, T_s)/V_i: OpenFOAM's energy source
    // condition takes the phase thermo's he at the cell pressure.
    const label nc = ctx_->nCells();
    rhs = Array<scalar>(nc);
    std::vector<scalar> o(static_cast<std::size_t>(nc), scalar(0));
    const std::vector<scalar> p = pStatic_->internal().toHost();
    const auto& V = ctx_->mesh().hostGeometry().cellVolumes;
    for (const PhaseMassSource& m : phaseMassSources(*fvOptions_, alpha1_->name(), alpha2_->name())) {
        const auto& props = (m.phase == 1 ? thermo1_ : thermo2_)->settings().props;
        const std::vector<scalar> S = m.S.toHost(), T = m.T.toHost();
        for (std::size_t c = 0; c < o.size(); ++c) {
            if (S[c] == 0) continue;
            const scalar src = -(S[c] * props.HE(p[c], T[c]));
            o[c] += src / (-V[c]);
        }
    }
    rhs.assign(o);
}

void CompressibleInterSolver::phaseMassWork(Array<scalar>& w) const {
    // U & (fvModels().source(rho, U) & U) with the source's velocity U_s.
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    w = Array<scalar>(nc);
    scalar* o = w.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
    const Vec3* U = U_->internal().data();
    for (const PhaseMassSource& m : phaseMassSources(*fvOptions_, alpha1_->name(), alpha2_->name())) {
        const scalar* S = m.S.data();
        const Vec3* Us = m.U.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const Vec3 src = Vec3{} - S[c] * Us[c];
                o[c] += dot(U[c], src / (-v.m.V[c]));
            });
    }
}

}  // namespace vela::solvers
