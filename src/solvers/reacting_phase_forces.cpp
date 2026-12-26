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
    if (of13_) {
        of13PhaseForceFields(p, out);
        return true;
    }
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

void TwoPhaseEulerSolver::of13PhaseForceFields(int p, std::vector<io::FieldData>& out) {
    // OpenFOAM 13/14 functionObjects::phaseForces: for every other phase in
    // phase order, the pair's blended drag K (U_o - U_p), virtual mass
    // K (DUDt_o & U_o - DUDt_p & U_p) with DUDt = ddt(U) + div(phi, U) -
    // div(phi) U, lift and wall lubrication -F on the pair's first phase and
    // +F on its second, turbulent dispersion D grad(alpha_o/max(alpha_p +
    // alpha_o, residualAlpha_o)).
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const io::DimensionSet dims = dimensions(1, -2, -2);
    const Phase& pp = phases_[static_cast<std::size_t>(p)];
    const std::string& phase = pp.name;
    out.clear();
    const char* names[5] = {"dragForce.", "virtualMassForce.", "liftForce.", "wallLubricationForce.",
                            "turbulentDispersionForce."};
    std::vector<std::unique_ptr<fv::volVectorField>> sum(5);
    const auto field = [&](int t) -> fv::volVectorField& {
        if (!sum[static_cast<std::size_t>(t)]) {
            sum[static_cast<std::size_t>(t)] =
                std::make_unique<fv::volVectorField>(calculatedV(ctx, std::string(names[t]) + phase));
            const VW o = wr(*sum[static_cast<std::size_t>(t)]);
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = Vec3{}; });
        }
        return *sum[static_cast<std::size_t>(t)];
    };
    // DUDt & U of a phase: A U - H of its material-derivative matrix.
    const auto dudtU = [&](int i, fv::volVectorField& out) {
        fv::volScalarField A = calculated(ctx, "A");
        fv::volVectorField H = calculatedV(ctx, "H");
        of13DUDt(i, A, H);
        const SP a = rd(A);
        const VP h = rd(H);
        const VP u = rd(*phases_[static_cast<std::size_t>(i)].U);
        const VW o = wr(out);
        cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = a(j, b) * u(j, b) - h(j, b); });
    };
    for (int q = 0; q < nPhases(); ++q) {
        if (q == p) continue;
        const MPair* found = nullptr;
        for (const MPair& pr : mpairs_)
            if ((pr.a == p && pr.b == q) || (pr.a == q && pr.b == p)) found = &pr;
        if (!found) continue;
        const MPair& pr = *found;
        const Phase& po = phases_[static_cast<std::size_t>(q)];
        if (pr.segregated || pr.drag[0] || pr.drag[1] || !pr.dispDrag.empty()) {
            fv::volScalarField K = calculated(ctx, "Kd");
            of13Drag(pr, K);
            const SP k = rd(K);
            const VP up = rd(*pp.U);
            const VP uo = rd(*po.U);
            const VW f = wr(field(0));
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = f(j, b) + k(j, b) * (uo(j, b) - up(j, b)); });
        }
        if (pr.vm[0] || pr.vm[1]) {
            fv::volScalarField K = calculated(ctx, "Kvm");
            of13VirtualMass(pr, K);
            fv::volVectorField Dp = calculatedV(ctx, "DUDtp"), Do = calculatedV(ctx, "DUDto");
            dudtU(p, Dp);
            dudtU(q, Do);
            const SP k = rd(K);
            const VP dp = rd(Dp);
            const VP dq = rd(Do);
            const VW f = wr(field(1));
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = f(j, b) + k(j, b) * (dq(j, b) - dp(j, b)); });
        }
        for (int model = 3; model <= 4; ++model) {
            const ForceModel* ms = model == 3 ? pr.lift : pr.wallLub;
            if (!ms[0].present && !ms[1].present) continue;
            fv::volVectorField F = calculatedV(ctx, "F");
            of13PairForce(model, pr, F);
            const VP x = rd(F);
            const scalar s = pr.a == p ? scalar(-1) : scalar(1);
            const VW f = wr(field(model - 1));
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = f(j, b) + s * x(j, b); });
        }
        if (pr.td[0].present || pr.td[1].present) {
            fv::volScalarField D = calculated(ctx, "D");
            of13TurbulentDispersion(pr, D);
            fv::volScalarField r = calculated(ctx, po.alpha->name() + "By" + phase);
            {
                const SP ap = rd(*pp.alpha);
                const SP ao = rd(*po.alpha);
                const scalar ra = po.residualAlpha;
                const SW o = wr(r);
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = ao(j, b) / maxS(ap(j, b) + ao(j, b), ra); });
            }
            const fv::volVectorField g = fv::fvc::grad(r, schemes_.grad("grad(" + r.name() + ")"));
            const SP d = rd(D);
            const VP x = rd(g);
            const VW f = wr(field(4));
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = f(j, b) + d(j, b) * x(j, b); });
        }
    }
    (void)nc;
    for (auto& f : sum)
        if (f) out.push_back(toFieldData(*f, dims));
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
    if (prs.size() != 1)
        io::refuse("phaseForces", "phaseForces: phase " + phase + " is in " + std::to_string(prs.size()) +
                                      " phase pairs; OpenFOAM v1912 writes zero force fields for a phase in "
                                      "more than one pair (its constructor replaces each field per pair, and "
                                      "the field it updates is not the registered one it writes)");
    const MPair& pr = *prs.front();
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
        out.push_back(toFieldData(F, dims));
    }
    if (present[1]) {
        Array<scalar> Vm;
        pairVirtualMass(pr, Vm);
        fv::volVectorField F = calculatedV(ctx, "virtualMassForce." + phase);
        const scalar* k = Vm.data();
        const Vec3* dp = pp.DDtU.data();
        const Vec3* dO = phases_[static_cast<std::size_t>(o)].DDtU.data();
        Vec3* f = F.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { f[c] = k[c] * (dO[c] - dp[c]); });
        out.push_back(toFieldData(F, dims));
    }
    for (int t = 2; t <= 3; ++t) {
        if (!present[t]) continue;
        // The force on phase a; phase b receives minus it.
        fv::volVectorField F = calculatedV(ctx, (t == 2 ? "liftForce." : "wallLubricationForce.") + phase);
        pairBlendedForce(t + 1, pr, F);
        if (pr.b == p) {
            const VW f = wr(F);
            cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { f(j, b) = -f(j, b); });
        }
        out.push_back(toFieldData(F, dims));
    }
    if (present[4]) {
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
        out.push_back(toFieldData(F, dims));
    }
}

}  // namespace vela::solvers
