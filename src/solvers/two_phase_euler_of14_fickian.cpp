// OpenFOAM 14 FickianEddyDiffusivity in the phases of multiphaseEuler cases
// (Fickian<unityLewisEddyDiffusivity>, binary diffusion coefficients):
//   Dm_i = (1/W - Y_i/W_i)/max(sum_{j != i} Y_j/(W_j D_ij(p, T)), small)
//   DEff_i = rho Dm_i + (Prt/Sct) alphat
//   divj(Y_i) = -fvm::laplacian(alpha DEff_i, Y_i)
//   divq(he) = the unity-Lewis temperature-gradient heat flux
//              + fvc::div(sumJh magSf),
//   sumJh = sum_{i != default} j_i (interpolate(hs_i) - interpolate(hs_default)),
//   j_i = -interpolate(DEff_i alpha) snGrad(Y_i).
// Dm is updated by the transport predictor of every energy corrector and,
// before the first one, where it is first used.
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/two_phase_euler.hpp"

namespace vela::solvers {
using namespace euler;

void TwoPhaseEulerSolver::of14ReadFickian(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.turbProps || !ph.turbProps->fickian) return;
    const io::TurbulenceProperties& t = *ph.turbProps;
    const thermo::FluidThermo& th = *ph.thermo;
    if (!th.multiComponent())
        throw std::runtime_error(t.file + ": FickianEddyDiffusivity needs a multi-component phase");
    if (!ph.alphat)
        io::refuse("thermophysicalTransport", t.file + ": FickianEddyDiffusivity without alphat." + ph.name);
    const std::vector<std::string>& sp = th.settings().species;
    const std::size_t n = sp.size();
    const io::Dictionary& D = t.fickianD;
    ph.fickD.assign(n * n, {});
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = a; b < n; ++b) {
            const std::string ij = sp[a] + "-" + sp[b], ji = sp[b] + "-" + sp[a];
            const std::string key = D.found(ij) ? ij : D.found(ji) ? ji : std::string();
            if (key.empty())
                throw std::runtime_error(t.file + ": Binary mass diffusion coefficient for pair " + ij + " or " + ji +
                                         " not provided");
            Phase::FickianD& f = ph.fickD[a * n + b];
            if (const io::Dictionary* fd = D.findDict(key)) {
                const std::string type = fd->get<std::string>("type");
                if (type != "FullerDiffusionCoefficient")
                    io::refuse("thermophysicalTransport", t.file + ": D/" + key + ": type " + type +
                                                              " is not implemented (a constant, "
                                                              "FullerDiffusionCoefficient)");
                const double Va = fd->get<double>("Va"), Vb = fd->get<double>("Vb");
                const double Ma = fd->get<double>("Ma"), Mb = fd->get<double>("Mb");
                f.kind = 1;
                f.alpha = static_cast<scalar>(std::sqrt(1 / Ma + 1 / Mb));
                const double s = std::cbrt(Va) + std::cbrt(Vb);
                f.beta = static_cast<scalar>(s * s);
            } else {
                f.kind = 0;
                f.value = static_cast<scalar>(D.get<double>(key));
            }
        }
    }
    const double prt = t.coeffs.found("Prt") ? t.coeffs.get<double>("Prt") : 0.85;
    ph.fickPrtBySct = static_cast<scalar>(prt / t.Sct);
    ph.fickDm.clear();
    for (std::size_t k = 0; k < n; ++k)
        ph.fickDm.push_back(std::make_unique<fv::volScalarField>(calculated(*ctx_, "Dm." + sp[k])));
    ph.fickDmValid = false;
}

void TwoPhaseEulerSolver::of14FickianDm(int i) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (ph.fickDm.empty()) return;
    const fv::FvContext& ctx = *ctx_;
    const thermo::FluidThermo& th = *ph.thermo;
    const label n = th.nSpecies();
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    const SP p = rd(th.p());
    const SP T = rd(th.T());
    std::vector<scalar> W(static_cast<std::size_t>(n));
    for (label k = 0; k < n; ++k)
        W[static_cast<std::size_t>(k)] = th.settings().speciesProps[static_cast<std::size_t>(k)].W;
    // The mixture W, and per specie pair D(p, T) evaluated when used.
    fv::volScalarField Wm = calculated(ctx, "W");
    {
        const SW o = wr(Wm);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = b ? mv.face(k).W : mv.cell(k).W; });
    }
    const SP wm = rd(Wm);
    const scalar small = std::numeric_limits<scalar>::epsilon();  // OpenFOAM 13/14 small
    fv::volScalarField sum = calculated(ctx, "sumXbyD");
    for (label a = 0; a < n; ++a) {
        const SW s = wr(sum);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { s(k, b) = 0; });
        for (label j = 0; j < n; ++j) {
            if (j == a) continue;
            const Phase::FickianD f = ph.fickD[static_cast<std::size_t>(a < j ? a * n + j : j * n + a)];
            const scalar Wj = W[static_cast<std::size_t>(j)];
            const SP y = rd(th.Y(j));
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const scalar Dij =
                        f.kind == 1 ? scalar(101325e-7) * std::pow(T(k, b), scalar(1.75)) * f.alpha / (p(k, b) * f.beta)
                                    : f.value;
                    s(k, b) = s(k, b) + y(k, b) / (Wj * Dij);
                });
        }
        const SP ya = rd(th.Y(a));
        const scalar Wa = W[static_cast<std::size_t>(a)];
        const SP sm = rd(sum);
        const SW o = wr(*ph.fickDm[static_cast<std::size_t>(a)]);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                const scalar x = sm(k, b);
                o(k, b) = (1 / wm(k, b) - ya(k, b) / Wa) / (x > small ? x : small);
            });
        ph.fickDm[static_cast<std::size_t>(a)]->updateGhosts();
    }
    ph.fickDmValid = true;
}

void TwoPhaseEulerSolver::of14FickianDEff(int i, label k, fv::volScalarField& out) {
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (!ph.fickDmValid) of14FickianDm(i);
    const SP r = rd(*ph.thermo->rhoField());
    const SP dm = rd(*ph.fickDm[static_cast<std::size_t>(k)]);
    const SP at = rd(*ph.alphat);
    const scalar c = ph.fickPrtBySct;
    const SW o = wr(out);
    cellsAndFaces(*ctx_, VELA_LAMBDA(label q, bool b) { o(q, b) = r(q, b) * dm(q, b) + c * at(q, b); });
}

void TwoPhaseEulerSolver::of14FickianHeatFlux(int i, fv::fvScalarMatrix& M) {
    // divq += fvc::div(sumJh magSf).
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    if (ph.fickDm.empty()) return;
    const fv::FvContext& ctx = *ctx_;
    thermo::FluidThermo& th = *ph.thermo;
    const label n = th.nSpecies();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nInternalFaces() + nb;
    const label def = th.inertIndex();
    if (def < 0) throw std::runtime_error(ph.name + ": FickianEddyDiffusivity needs the phase's default specie");
    const fv::volScalarField& p = th.p();
    const fv::volScalarField& T = th.T();
    const auto hsField = [&](label k) {
        fv::volScalarField h = calculated(ctx, "hs");
        th.specieHs(k, nc, p.internal().data(), T.internal().data(), h.internal().data());
        if (nb > 0) th.specieHs(k, nb, p.boundary().data(), T.boundary().data(), h.boundary().data());
        h.updateGhosts();
        return h;
    };
    Array<scalar> sumJ(nf), sumJh(nf);
    {
        scalar* a = sumJ.data();
        scalar* b = sumJh.data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                a[f] = 0;
                b[f] = 0;
            });
    }
    for (label k = 0; k < n; ++k) {
        if (k == def) continue;
        fv::volScalarField& Y = th.Y(k);
        fv::volScalarField dea = calculated(ctx, "(DEff*" + ph.alpha->name() + ")");
        of14FickianDEff(i, k, dea);
        {
            const SP al = rd(*ph.alpha);
            const SW o = wr(dea);
            cellsAndFaces(ctx, VELA_LAMBDA(label q, bool b) { o(q, b) = o(q, b) * al(q, b); });
        }
        dea.updateGhosts();
        const auto df = fv::fvc::interpolate(dea);
        const auto sg =
            fv::fvc::snGrad(Y, schemes_.snGrad("snGrad(" + Y.name() + ")"), schemes_.grad("grad(" + Y.name() + ")"));
        const fv::volScalarField h = hsField(k);
        const auto hf = fv::fvc::interpolate(h);
        const scalar* d = df.values().data();
        const scalar* g = sg.values().data();
        const scalar* hh = hf.values().data();
        scalar* a = sumJ.data();
        scalar* b = sumJh.data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                const scalar j = -d[f] * g[f];
                a[f] = a[f] + j;
                b[f] = b[f] + j * hh[f];
            });
    }
    {
        const fv::volScalarField h = hsField(def);
        const auto hf = fv::fvc::interpolate(h);
        const scalar* hh = hf.values().data();
        const scalar* a = sumJ.data();
        scalar* b = sumJh.data();
        parallel_for(nf, VELA_LAMBDA(label f) { b[f] = b[f] - a[f] * hh[f]; });
    }
    fv::surfaceScalarField flux(ctx, "sumJh*magSf");
    {
        const FvMeshView m = ctx.mesh().view();
        const scalar* b = sumJh.data();
        scalar* o = flux.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = b[f] * m.magSf[f]; });
        // (empty patches carry no flux)
        for (const Patch& pt : ctx.patches()) {
            if (pt.type != "empty" || pt.size == 0) continue;
            const label s0 = pt.start;
            parallel_for(pt.size, VELA_LAMBDA(label q) { o[s0 + q] = 0; });
        }
    }
    const fv::volScalarField dv = fv::fvc::div(flux);
    M.addSource(dv.internal(), -1);
}

}  // namespace vela::solvers
