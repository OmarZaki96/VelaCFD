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
// N-phase cases (reactingMultiphaseEulerFoam): the same for a phase that
// is in one phase pair only. With more pairs v1912's constructor creates
// each field once per pair and replaces the previous one, so the field it
// updates is not the one in the registry: it writes the initial zero
// fields. Vela refuses those phases rather than copy that.
#include <memory>
#include <utility>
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
    int p = -1;
    for (int i = 0; i < nPhases(); ++i)
        if (phases_[static_cast<std::size_t>(i)].name == phase) p = i;
    if (p < 0) throw std::runtime_error("phaseForces: no phase " + phase);
    if (multiphaseSystem_) {
        phaseForceFieldsN(p, out);
        return true;
    }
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

void TwoPhaseEulerSolver::phaseForceFieldsN(int p, std::vector<io::FieldData>& out) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const io::DimensionSet dims = dimensions(1, -2, -2);
    const Phase& pp = phases_[static_cast<std::size_t>(p)];
    const std::string& phase = pp.name;
    out.clear();
    std::vector<const MPair*> prs;
    for (const MPair& pr : mpairs_)
        if (pr.a == p || pr.b == p) prs.push_back(&pr);
    // OpenFOAM 13/14 sum each force over every pair the phase is in (a
    // field for each force that any pair has). v1912 writes zero fields for
    // a phase in more than one pair: refused there.
    if (prs.size() != 1 && !io::foundationDialect())
        io::refuse("phaseForces", "phaseForces: phase " + phase + " is in " + std::to_string(prs.size()) +
                                      " phase pairs; OpenFOAM v1912 writes zero force fields for a phase in "
                                      "more than one pair (its constructor replaces each field per pair, and "
                                      "the field it updates is not the registered one it writes)");
    // Accumulated fields, in the order drag, virtual mass, lift, wall
    // lubrication, turbulent dispersion.
    std::vector<std::unique_ptr<fv::volVectorField>> sum(5);
    auto add = [&](int t, const fv::volVectorField& F) {
        if (!sum[static_cast<std::size_t>(t)]) {
            sum[static_cast<std::size_t>(t)] = std::make_unique<fv::volVectorField>(calculatedV(ctx, F.name()));
            const VW z = wr(*sum[static_cast<std::size_t>(t)]);
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { z(j, b) = Vec3{}; });
        }
        const VW f = wr(*sum[static_cast<std::size_t>(t)]);
        const VP x = rd(F);
        cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) += x(j, b); });
    };
    // OpenFOAM 13/14 evaluate each phase's DUDt for the virtual mass force
    // when the function writes, from the step's final U (Vela's DDtU is the
    // one the momentum equations used): evaluated here for the moving
    // phases, and the solver's own put back afterwards.
    std::vector<std::pair<int, Array<Vec3>>> keptDDtU;
    if (io::foundationDialect() && !cn_) {
        bool vm = false;
        for (const MPair* prp : prs) vm = vm || prp->vm[0] || prp->vm[1];
        if (vm)
            for (int i = 0; i < static_cast<int>(phases_.size()); ++i) {
                Phase& ph = phases_[static_cast<std::size_t>(i)];
                if (ph.stationary || ph.DDtU.size() != nc) continue;
                keptDDtU.emplace_back(i, ph.DDtU.clone());
                substantiveDerivative(i, false);
            }
    }
    for (const MPair* prp : prs) {
    const MPair& pr = *prp;
    const int o = pr.a == p ? pr.b : pr.a;
    const bool present[5] = {pr.segregated || pr.drag[0] || pr.drag[1], pr.vm[0] || pr.vm[1],
                             pr.lift[0].present || pr.lift[1].present, pr.wallLub[0].present || pr.wallLub[1].present,
                             pr.td[0].present || pr.td[1].present};
    if (present[0]) {
        fv::volScalarField K = calculated(ctx, "Kd");
        pairDrag(pr, K);
        fv::volVectorField F = calculatedV(ctx, "dragForce." + phase);
        const SP k = rd(K);
        const VP up = rd(*pp.U);
        const VP uo = rd(*phases_[static_cast<std::size_t>(o)].U);
        const VW f = wr(F);
        cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = k(j, b) * (uo(j, b) - up(j, b)); });
        add(0, F);
    }
    if (present[1]) {
        Array<scalar> Vm;
        pairVirtualMass(pr, Vm, io::foundationDialect());
        fv::volVectorField F = calculatedV(ctx, "virtualMassForce." + phase);
        const scalar* k = Vm.data();
        const Vec3* dp = pp.DDtU.data();
        const Vec3* dO = phases_[static_cast<std::size_t>(o)].DDtU.data();
        Vec3* f = F.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { f[c] = k[c] * (dO[c] - dp[c]); });
        add(1, F);
    }
    for (int t = 2; t <= 3; ++t) {
        if (!present[t]) continue;
        // The force on phase a; phase b receives minus it.
        fv::volVectorField F = calculatedV(ctx, (t == 2 ? "liftForce." : "wallLubricationForce.") + phase);
        pairBlendedForce(t + 1, pr, F);
        // OpenFOAM 13/14 report minus the force on the phase.
        if ((pr.b == p) != io::foundationDialect()) {
            const VW f = wr(F);
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = -f(j, b); });
        }
        add(t, F);
    }
    if (present[4] && io::foundationDialect()) {
        // OpenFOAM 13/14: D grad(alpha_o/max(alpha_p + alpha_o, residualAlpha_o))
        // with the pair's blended D.
        fv::volScalarField D = calculated(ctx, "D");
        pairTurbulentDispersion(pr, D, -1);
        const Phase& po = phases_[static_cast<std::size_t>(o)];
        fv::volScalarField r = calculated(ctx, "alphaRatio");
        {
            const SP ap = rd(*pp.alpha);
            const SP ao = rd(*po.alpha);
            const SW w = wr(r);
            const scalar ra = po.residualAlpha;
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) {
                const scalar s = ap(j, b) + ao(j, b);
                w(j, b) = ao(j, b) / (s > ra ? s : ra);
            });
        }
        const fv::volVectorField g = fv::fvc::grad(r, schemes_.grad("grad(alphaRatio)"));
        fv::volVectorField F = calculatedV(ctx, "turbulentDispersionForce." + phase);
        const SP d = rd(D);
        const VP x = rd(g);
        const VW f = wr(F);
        cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = d(j, b) * x(j, b); });
        add(4, F);
    } else if (present[4]) {
        // Blended F = f1 D_(m1 in m2) grad(alpha_m1) - f2 D_(m2 in m1)
        // grad(alpha_m2) of the model's first phase m1 (tdFixed), zero where
        // m1's flux is fixed; + F for the stored pair's first phase.
        fv::volScalarField Da = calculated(ctx, "Da");
        fv::volScalarField Db = calculated(ctx, "Db");
        pairTurbulentDispersion(pr, Da, 0);
        pairTurbulentDispersion(pr, Db, 1);
        const Phase& pa = phases_[static_cast<std::size_t>(pr.a)];
        const Phase& pb = phases_[static_cast<std::size_t>(pr.b)];
        const fv::volVectorField ga = fv::fvc::grad(*pa.alpha, schemes_.grad("grad(" + pa.alpha->name() + ")"));
        const fv::volVectorField gb = fv::fvc::grad(*pb.alpha, schemes_.grad("grad(" + pb.alpha->name() + ")"));
        fv::volVectorField F = calculatedV(ctx, "turbulentDispersionForce." + phase);
        const SP da = rd(Da);
        const SP db = rd(Db);
        const VP x = rd(ga);
        const VP y = rd(gb);
        const VW f = wr(F);
        const scalar ts = (pr.tdFixed == pr.a ? scalar(1) : scalar(-1)) * (pr.tdStored == p ? scalar(1) : scalar(-1));
        cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = ts * (da(j, b) * x(j, b) - db(j, b) * y(j, b)); });
        const scalar* fx = phases_[static_cast<std::size_t>(pr.tdFixed)].phiFixed.data();
        Vec3* fb = F.boundary().data();
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (fx[b] != 0) fb[b] = Vec3{};
                });
        add(4, F);
    }
    }
    for (auto& [i, d] : keptDDtU) phases_[static_cast<std::size_t>(i)].DDtU = std::move(d);
    for (const auto& F : sum)
        if (F) out.push_back(toFieldData(*F, dims));
}

}  // namespace vela::solvers
