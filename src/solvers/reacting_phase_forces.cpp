// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The phaseForces function object of reactingTwoPhaseEulerFoam cases
// (v1912 reactingEulerFoam functionObjects/phaseForces): the interfacial
// force densities one phase receives, as fields dragForce.<phase>,
// virtualMassForce.<phase>, liftForce.<phase>, wallLubricationForce.<phase>
// and turbulentDispersionForce.<phase>, for the models its pair has:
//   drag                 K (U_other - U_phase), K the blended drag
//   virtual mass         K_vm (DUDt_other - DUDt_phase)
//   lift, wall lubrication, turbulent dispersion
//                        the blended force F of the pair, + F for the
//                        pair's first phase, - F for the other
// evaluated from the current fields when the function object writes.
#include <string>
#include <vector>

#include "euler_io.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {

using namespace euler;  // NOLINT(google-build-using-namespace)

bool TwoPhaseEulerSolver::phaseForceFields(const std::string& phase, std::vector<io::FieldData>& out) {
    if (!reacting_)
        io::refuse("phaseForces",
                   "phaseForces: twoPhaseEulerFoam has no phaseForces function object (OpenFOAM "
                   "v1912 has it in the reactingEulerFoam solvers)");
    if (multiphaseSystem_)
        io::refuse("phaseForces", "phaseForces in reactingMultiphaseEulerFoam cases is not implemented yet");
    int p = -1;
    for (int i = 0; i < nPhases(); ++i)
        if (phases_[static_cast<std::size_t>(i)].name == phase) p = i;
    if (p < 0) throw std::runtime_error("phaseForces: no phase " + phase);
    const int o = 1 - p;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const io::DimensionSet dims = dimensions(1, -2, -2);
    const Phase& pp = phases_[static_cast<std::size_t>(p)];
    const Phase& po = phases_[static_cast<std::size_t>(o)];
    // Forces on phase 0; the other phase receives minus them.
    const scalar sgn = p == 0 ? scalar(1) : scalar(-1);
    const auto add = [&](const fv::volVectorField& F) { out.push_back(toFieldData(F, dims)); };
    out.clear();
    if (segregated_ || drag_[0].present || drag_[1].present) {
        fv::volScalarField K = calculated(ctx, "Kd");
        dragCoefficient(K);
        fv::volVectorField F = calculatedV(ctx, "dragForce." + phase);
        const SP k = rd(K);
        const VP up = rd(*pp.U);
        const VP uo = rd(*po.U);
        const VW f = wr(F);
        cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = k(j, b) * (uo(j, b) - up(j, b)); });
        add(F);
    }
    if (vmPresent_[0] || vmPresent_[1]) {
        Array<scalar> Vm;
        virtualMassCoefficient(Vm);
        fv::volVectorField F = calculatedV(ctx, "virtualMassForce." + phase);
        const scalar* k = Vm.data();
        const Vec3* dp = pp.DDtU.data();
        const Vec3* dO = po.DDtU.data();
        Vec3* f = F.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { f[c] = k[c] * (dO[c] - dp[c]); });
        add(F);
    }
    if (lift_[0].present || lift_[1].present || wallLub_[0].present || wallLub_[1].present) {
        fv::volVectorField L = calculatedV(ctx, "liftForce." + phase);
        fv::volVectorField W = calculatedV(ctx, "wallLubricationForce." + phase);
        bool anyL = false, anyW = false;
        liftAndWallLubrication(L, W, anyL, anyW);
        for (fv::volVectorField* x : {&L, &W}) {
            if ((x == &L && !anyL) || (x == &W && !anyW)) continue;
            const VW f = wr(*x);
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = sgn * f(j, b); });
            add(*x);
        }
    }
    if (hasTurbulentDispersion()) {
        // F = f1 D_(0 in 1) grad(alpha_0) - f2 D_(1 in 0) grad(alpha_1) in
        // phase 0's orientation; v1912 orients the blended F by the table's
        // first phase and signs it by the stored pair's (forceSign), as the
        // lift; zero on the boundary faces where the table's first phase has
        // a fixed flux.
        fv::volScalarField D0 = calculated(ctx, "D0");
        fv::volScalarField D1 = calculated(ctx, "D1");
        turbulentDispersion(D0, 0);
        turbulentDispersion(D1, 1);
        const Phase& p0 = phases_[0];
        const Phase& p1 = phases_[1];
        const fv::volVectorField g0 = fv::fvc::grad(*p0.alpha, schemes_.grad("grad(" + p0.alpha->name() + ")"));
        const fv::volVectorField g1 = fv::fvc::grad(*p1.alpha, schemes_.grad("grad(" + p1.alpha->name() + ")"));
        fv::volVectorField F = calculatedV(ctx, "turbulentDispersionForce." + phase);
        const SP d0 = rd(D0);
        const SP d1 = rd(D1);
        const VP a = rd(g0);
        const VP c = rd(g1);
        const VW f = wr(F);
        const scalar ts = sgn * forceSign_[2];
        cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = ts * (d0(j, b) * a(j, b) - d1(j, b) * c(j, b)); });
        const scalar* fx = phases_[static_cast<std::size_t>(forceFixedPhase_[2])].phiFixed.data();
        Vec3* fb = F.boundary().data();
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (fx[b] != 0) fb[b] = Vec3{};
                });
        add(F);
    }
    return true;
}

}  // namespace vela::solvers
