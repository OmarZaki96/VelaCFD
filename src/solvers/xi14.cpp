// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 14 XiFluid: premixed combustion with two gas thermos, the
// unburnt gas (u) and the burnt gas (b), mixed by the regress variable b
// (ubRhoThermo). Each step: continuity, momentum, then (thermophysical
// predictor) the bounded implicit upwind b predictor and its MULES
// corrector, the unburnt and burnt gas enthalpies h.u and h.b, the thermo
// correction, then isothermalFluid's pressure corrector. Supported so far:
// uHomogeneous/bHomogeneous gases, the unstrained (constant) laminar flame
// speed, uniformConstant Xi and bXiIgnited ignition.

#include <cmath>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/xi.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmall14 = scalar(2.220446049250313080847e-16);  // OpenFOAM Foundation small (double)

VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

fv::volScalarField calcField14(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// A uniform value of a dictionary entry, with or without dimensions
// ("Su 0.3 [m/s];", "Su [0 1 -1 0 0] 0.3;", "Xi 1;").
scalar uniformValue14(const io::Dictionary& d, const std::string& key) {
    // The number outside a dimension set: OpenFOAM 14 writes the value
    // before its units, older forms after the dimension set.
    const io::TokenList& t = d.lookupStream(key);
    scalar v = 0;
    bool inDims = false, found = false;
    for (const io::Token& tok : t) {
        if (tok.isPunct('[')) inDims = true;
        if (tok.isPunct(']')) inDims = false;
        if (!inDims && tok.isNumber()) {
            v = static_cast<scalar>(tok.number());
            found = true;
        }
    }
    if (!found) throw std::runtime_error(d.path() + ": " + key + ": no value");
    return v;
}

// OpenFOAM's field assignment (cells, and the patches that take one).
void assignField14(fv::volScalarField& f, const Array<scalar>& cells, const Array<scalar>& boundary) {
    linalg::copy(f.internal().span(), cells.cspan());
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        pf.assign(boundary.data(), f.boundary().data());
    }
    f.updateGhosts();
}

// fvMatrix *= volScalarField::Internal: each row times the value of its cell
// (OpenFOAM: the diagonal and source of the cell, upper by the owner,
// lower by the neighbour, the boundary coefficients by the face cell).
void scaleRows14(const fv::FvContext& ctx, fv::fvScalarMatrix& M, const Array<scalar>& s) {
    const FvMeshView m = ctx.mesh().view();
    const label nc = ctx.nCells(), ni = m.nInternalFaces, nb = ctx.nBoundaryFaces();
    const scalar* ps = s.data();
    scalar* lo = M.ldu().lower().data();
    scalar* up = M.ldu().upper().data();
    scalar* d = M.ldu().diag().data();
    scalar* src = M.source().data();
    scalar* ic = M.internalCoeffs().data();
    scalar* bc = M.boundaryCoeffs().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            d[c] *= ps[c];
            src[c] *= ps[c];
        });
    parallel_for(
        ni, VELA_LAMBDA(label f) {
            up[f] *= ps[m.owner[f]];
            lo[f] *= ps[m.neighbour[f]];
        });
    parallel_for(
        nb, VELA_LAMBDA(label i) {
            const scalar k = ps[m.owner[ni + i]];
            ic[i] *= k;
            bc[i] *= k;
        });
}

// Euler fvm::ddt(alpha, rho, f) (alpha null: ddt(rho, f)) added to M:
// diag += rDeltaT alpha rho V, source += rDeltaT alpha0 rho0 f0 V.
void addEulerDdt14(const fv::FvContext& ctx, fv::fvScalarMatrix& M, scalar rDeltaT, const scalar* alpha,
                   const scalar* alpha0, const scalar* rho, const scalar* rho0, const scalar* f0) {
    const FvMeshView m = ctx.mesh().view();
    scalar* d = M.ldu().diag().data();
    scalar* src = M.source().data();
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label c) {
            if (alpha) {
                d[c] += ((rDeltaT * alpha[c]) * rho[c]) * m.V[c];
                src[c] += (((rDeltaT * alpha0[c]) * rho0[c]) * f0[c]) * m.V[c];
            } else {
                d[c] += (rDeltaT * rho[c]) * m.V[c];
                src[c] += ((rDeltaT * rho0[c]) * f0[c]) * m.V[c];
            }
        });
}

// Upwind weights of a flux (boundary faces 1, as Vela's convection).
Array<scalar> upwindWeights14(const fv::FvContext& ctx, const fv::surfaceScalarField& phi) {
    const FvMeshView m = ctx.mesh().view();
    const label nf = ctx.nFaces(), ni = m.nInternalFaces;
    Array<scalar> w(nf);
    scalar* pw = w.data();
    const scalar* p = phi.values().data();
    parallel_for(nf, VELA_LAMBDA(label f) { pw[f] = f < ni ? (p[f] >= 0 ? scalar(1) : scalar(0)) : scalar(1); });
    return w;
}

}  // namespace

const fv::volScalarField* XiSolver::nut14() const {
    return turbulence_ ? turbulence_->findField("nut") : nullptr;
}

void XiSolver::correctXi14() {
    // equilibrium: Xi == 1 + profile (XiEq - 1), on cells and boundary faces
    // from b; profile uniform 1, linear 1 + 2 s (0.5 - b), cubic 1 + s (2 (0.5 - b))^3.
    if (xiModel14_ != 1) return;
    const int prof = xiProfile14_;
    const scalar s = xiShape14_, xeq = XiEq14_;
    for (const bool cells : {true, false}) {
        const label n = cells ? ctx_->nCells() : ctx_->nBoundaryFaces();
        const scalar* bp = cells ? b14_->internal().data() : b14_->boundary().data();
        scalar* x = cells ? Xi_->internal().data() : Xi_->boundary().data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar h = scalar(0.5) - bp[i];
                const scalar pr = prof == 0 ? scalar(1)
                                  : prof == 1 ? 1 + (2 * s) * h
                                              : 1 + s * ((2 * h) * (2 * h) * (2 * h));
                x[i] = 1 + pr * (xeq - 1);
            });
    }
    Xi_->updateGhosts();
}

void XiSolver::correctAlphat14() {
    // unityLewisEddyDiffusivity::predict(): alphat = rho_gas nut/Prt, then
    // the boundary conditions (zeroGradient patches take the cell values).
    const fv::volScalarField* nut = nut14();
    if (!nut || !alphatU14_) return;
    for (const bool u : {true, false}) {
        fv::volScalarField& at = u ? *alphatU14_ : *alphatB14_;
        const thermo::FluidThermo& g = u ? *uThermo14_ : *bThermo14_;
        const scalar rPrt = 1 / (u ? PrtU14_ : PrtB14_);
        Array<scalar> vc(ctx_->nCells()), vb(ctx_->nBoundaryFaces());
        for (const bool cells : {true, false}) {
            const label n = cells ? ctx_->nCells() : ctx_->nBoundaryFaces();
            const scalar* r = cells ? g.rhoField()->internal().data() : g.rhoField()->boundary().data();
            const scalar* nt = cells ? nut->internal().data() : nut->boundary().data();
            scalar* o = cells ? vc.data() : vb.data();
            parallel_for(n, VELA_LAMBDA(label i) { o[i] = (r[i] * nt[i]) * rPrt; });
        }
        // Vela's calculated condition re-evaluates to its stored value, so
        // the conditions first, then the assigned values on calculated patches.
        linalg::copy(at.internal().span(), vc.cspan());
        at.correctBoundaryConditions();
        for (label pi = 0; pi < at.nPatches(); ++pi) {
            const fv::PatchField<scalar>& pf = at.patchField(pi);
            if (pf.type() != "calculated" || pf.size() == 0) continue;
            pf.assign(vb.data(), at.boundary().data());
        }
        at.updateGhosts();
    }
}

void XiSolver::readFoundation14() {
    const fv::FvContext& ctx = *ctx_;
    if (ctx.nGhosts() > 0) io::refuse("decomposeParDict", "OpenFOAM 14 XiFluid: decomposed runs are not supported yet");
    if (meshMoving() || engine_) io::refuse("dynamicMesh", "OpenFOAM 14 XiFluid on a moving mesh is not supported yet");
    if (nut14()) {
        const std::string mt = case_.constantDir() + "/momentumTransport";
        const io::Dictionary md = io::readDictionary(mt, case_.parseOptions());
        if (md.isDict("RAS") && md.subDict("RAS").getOrDefault<bool>("turbulence", true))
            io::refuse("momentumTransport", "OpenFOAM 14 XiFluid: RAS with turbulence on is not supported yet "
                                            "(turbulence off is)");
        if (!md.isDict("RAS"))
            io::refuse("momentumTransport", "OpenFOAM 14 XiFluid: only laminar flow and RAS are supported yet");
        // Each gas's thermophysical transport: unityLewisEddyDiffusivity (the
        // RAS default), alphat.u and alphat.b read from the start time.
        for (const bool u : {true, false}) {
            const std::string ph = u ? "u" : "b";
            const std::string tf = case_.constantDir() + "/thermophysicalTransport." + ph;
            scalar prt = 1;
            if (io::fileExists(tf)) {
                const io::Dictionary td = io::readDictionary(tf, case_.parseOptions());
                if (td.found("RAS")) {
                    const io::Dictionary& r = td.subDict("RAS");
                    const std::string m = r.getOrDefault<std::string>("model", "unityLewisEddyDiffusivity");
                    if (m != "unityLewisEddyDiffusivity")
                        io::refuse("thermophysicalTransport", "OpenFOAM 14 XiFluid: " + tf + ": RAS model " + m +
                                                                  " is not supported yet (unityLewisEddyDiffusivity)");
                    const io::Dictionary& rc = r.isDict(m) ? r.subDict(m) : r;
                    prt = static_cast<scalar>(rc.getOrDefault<double>("Prt", 1.0));
                }
            }
            io::FieldData data = case_.readField("alphat." + ph, startTimeName_);
            for (std::size_t i = 0; i < data.patches.size(); ++i)
                if (data.patches[i].type.find("alphat") != std::string::npos)
                    io::refuse("bc", "alphat." + ph + " patch " + ctx.patches()[static_cast<label>(i)].name + ": " +
                                         data.patches[i].type +
                                         " is not supported for OpenFOAM 14 XiFluid yet");
            auto f = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, data));
            ctx_->registry().add(*f);
            (u ? alphatU14Data_ : alphatB14Data_) = std::move(data);
            (u ? alphatU14_ : alphatB14_) = std::move(f);
            (u ? PrtU14_ : PrtB14_) = prt;
        }
    }
    for (const std::string term : {"ddt(rho,U)", "ddt(rho,K)", "ddt(rho,b)", "ddt(b,rho,h.u)", "ddt(c,rho,h.b)"}) {
        const DdtCoeffs k = ddtCoeffs(term);
        if (k.backward || crankNicolson(term))
            io::refuse("ddtSchemes", "OpenFOAM 14 XiFluid: only the Euler ddt scheme is supported yet");
    }
    const std::string file = case_.constantDir() + "/combustionProperties";
    combustionDict_ = io::readDictionary(file, case_.parseOptions());
    const io::Dictionary& cp = combustionDict_;
    {
        const io::Dictionary& sd = cp.subDict("laminarFlameSpeed");
        const std::string model = sd.get<std::string>("model");
        if (model != "unstrained")
            io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: laminarFlameSpeed model " + model +
                                                   " is not supported yet (unstrained)");
        const io::Dictionary& u = sd.subDict("unstrainedLaminarFlameSpeed");
        const std::string m = u.get<std::string>("model");
        if (m != "constant")
            io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: unstrained laminar flame speed model " + m +
                                                   " is not supported yet (constant)");
        SuConst_ = uniformValue14(u, "Su");
    }
    scalar xi = 1;
    {
        const io::Dictionary& fw = cp.subDict("flameWrinkling");
        const std::string model = fw.get<std::string>("model");
        if (model == "uniformConstant") {
            xi = uniformValue14(fw, "Xi");
        } else if (model == "equilibrium") {
            // Xi = 1 + profile (XiEq - 1), XiEq constant.
            xiModel14_ = 1;
            const io::Dictionary& eq = fw.subDict("eq");
            const std::string em = eq.get<std::string>("model");
            if (em != "constant")
                io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: XiEq model " + em +
                                                       " is not supported yet (constant)");
            XiEq14_ = uniformValue14(eq.isDict(em) ? eq.subDict(em) : eq, "XiEq");
            const io::Dictionary& pr = fw.subDict("profile");
            const std::string pm = pr.get<std::string>("model");
            if (pm == "uniform") xiProfile14_ = 0;
            else if (pm == "linear") xiProfile14_ = 1;
            else if (pm == "cubic") xiProfile14_ = 2;
            else
                io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: XiProfile model " + pm +
                                                       " is not supported yet (uniform, linear, cubic)");
            const io::Dictionary& pc = pr.isDict(pm) ? pr.subDict(pm) : pr;
            xiShape14_ = static_cast<scalar>(pc.getOrDefault<double>("XiShapeCoeff", 1.0));
        } else {
            io::refuse("combustionProperties", "OpenFOAM 14 XiFluid: flameWrinkling model " + model +
                                                   " is not supported yet (uniformConstant, equilibrium)");
        }
        bMin14_ = static_cast<scalar>(fw.getOrDefault<double>("bMin", 1e-3));
        mgbCoeff14_ = static_cast<scalar>(fw.getOrDefault<double>("mgbCoeff", 1e-3));
    }
    // Ignition: bXiIgnited only (ignited from the start).
    {
        const io::FoundationOptions fo = io::foundationFvOptions(case_.dir());
        bool any = false;
        for (const auto& [name, path] : fo.bXiIgnition) {
            const io::Dictionary fd = io::readDictionary(path, case_.parseOptions());
            const std::string type = fd.subDict(name).get<std::string>("type");
            if (type != "bXiIgnited")
                io::refuse("fvModels", name + ": OpenFOAM 14 XiFluid ignition " + type +
                                           " is not supported yet (bXiIgnited)");
            any = true;
        }
        if (!any) io::refuse("fvModels", "OpenFOAM 14 XiFluid without bXiIgnited ignition is not supported yet");
    }
    // Su (unstrained: the constant laminar flame speed) and Xi, uniform.
    Su_ = std::make_unique<fv::volScalarField>(ctx, "Su", SuConst_, "calculated");
    Xi_ = std::make_unique<fv::volScalarField>(ctx, "Xi", xi, "calculated");
    correctXi14();
    St_ = std::make_unique<fv::volScalarField>(calcField14(ctx, "St"));
    alphaPhiu14_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi.u", scalar(0));
    alphaPhib14_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi.b", scalar(0));
    linalg::copy(alphaPhiu14_->values().span(), phi_->values().cspan());
    linalg::copy(alphaPhib14_->values().span(), phi_->values().cspan());
    b0_14_.ensure0(b14_->internal(), b14_->boundary());
    updateAlphaUb14();
    log_ << "\nOpenFOAM 14 XiFluid: unburnt and burnt gas thermos (ubRhoThermo)\n";
}

void XiSolver::updateAlphaUb14() {
    const label nc = ctx_->nCells();
    alphau14_ = Array<scalar>(nc);
    alphab14_ = Array<scalar>(nc);
    const scalar* r = thermo_->rhoField()->internal().data();
    const scalar* ru = uThermo14_->rhoField()->internal().data();
    const scalar* rb = bThermo14_->rhoField()->internal().data();
    const scalar* b = b14_->internal().data();
    scalar* au = alphau14_.data();
    scalar* ab = alphab14_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            au[c] = (r[c] * b[c]) / ru[c];
            ab[c] = (r[c] * (1 - b[c])) / rb[c];
        });
}

fv::fvScalarMatrix XiSolver::stabMatrix14(const Array<scalar>& stab, const fv::volScalarField& D, fv::volScalarField& f,
                                          const TimeLevels<scalar>& f0) {
    const fv::FvContext& ctx = *ctx_;
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    const Array<scalar> w = upwindWeights14(ctx, *phi_);
    fv::fvScalarMatrix S = fv::fvm::div(*phi_, f, w);
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    addEulerDdt14(ctx, S, rDeltaT, nullptr, nullptr, rho_->internal().data(), rho0_.c0.data(), f0.c0.data());
    const fv::surfaceScalarField Df = fv::fvc::interpolate(D);
    S -= fv::fvm::laplacian(Df, f, fv::parseLaplacianScheme("Gauss linear uncorrected"));
    scaleRows14(ctx, S, stab);
    return S;
}

void XiSolver::solveH14(bool unburnt, bool finalIter, const Array<scalar>& stab, const Array<scalar>& bSource) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    thermo::FluidThermo& gas = unburnt ? *uThermo14_ : *bThermo14_;
    gas.updateEnergyBoundaries();
    fv::volScalarField& h = gas.he();
    const std::string hn = h.name();
    TimeLevels<scalar>& h0 = unburnt ? hu0_14_ : hb0_14_;
    h0.ensure0(h.internal(), h.boundary());
    const fv::surfaceScalarField& alphaPhi = unburnt ? *alphaPhiu14_ : *alphaPhib14_;
    // bc = b (unburnt) or c = 1 - b, cells and boundary; its old level.
    const fv::volScalarField& b = *b14_;
    Array<scalar> bcC(nc), bcB(nb), bc0(nc);
    {
        const scalar* pb = b.internal().data();
        const scalar* pbb = b.boundary().data();
        const scalar* p0 = b0_14_.c0.data();
        scalar* o = bcC.data();
        scalar* ob = bcB.data();
        scalar* o0 = bc0.data();
        const bool u = unburnt;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                o[c] = u ? pb[c] : 1 - pb[c];
                o0[c] = u ? p0[c] : 1 - p0[c];
            });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = u ? pbb[i] : 1 - pbb[i]; });
    }
    // D = rho (nut + nu) of the gas (laminar: no nut).
    fv::volScalarField D = calcField14(ctx, unburnt ? "Du" : "Db");
    {
        const scalar* r = rho_->internal().data();
        const scalar* rbnd = rho_->boundary().data();
        const scalar* mu = gas.mu().internal().data();
        const scalar* mub = gas.mu().boundary().data();
        const scalar* rg = gas.rhoField()->internal().data();
        const scalar* rgb = gas.rhoField()->boundary().data();
        scalar* o = D.internal().data();
        scalar* ob = D.boundary().data();
        const fv::volScalarField* nutF = nut14();
        const scalar* nt = nutF ? nutF->internal().data() : nullptr;
        const scalar* ntb = nutF ? nutF->boundary().data() : nullptr;
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = r[c] * ((nt ? nt[c] : scalar(0)) + mu[c] / rg[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = rbnd[i] * ((ntb ? ntb[i] : scalar(0)) + mub[i] / rgb[i]); });
        D.updateGhosts();
    }
    const std::string hBase = unburnt ? "h.u" : "h.b";
    const std::string phiName = unburnt ? "alphaPhi.u" : "alphaPhi.b";
    const fv::DivScheme ds = schemes_.div("div(" + phiName + "," + hBase + ")");
    fv::fvScalarMatrix E = fv::fvm::div(alphaPhi, h, ds, schemes_.grad("grad(" + hBase + ")"));
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    addEulerDdt14(ctx, E, rDeltaT, bcC.data(), bc0.data(), rho_->internal().data(), rho0_.c0.data(), h0.c0.data());
    E += stabMatrix14(stab, D, h, h0);
    // fvc::ddt(bc, rho, K) + fvc::div(alphaPhi, K) + (bc + stab) rho/rho_gas (-dpdt)
    {
        K0_.ensure0(K_->internal(), K_->boundary());
        const fv::DivScheme ks = schemes_.div("div(" + phiName + ",K)");
        const fv::volScalarField divK =
            fv::fvc::div(alphaPhi, *K_, ks, schemes_.grad(ks.interp.gradName.empty() ? "grad(K)" : ks.interp.gradName));
        Array<scalar> a(nc);
        const scalar* bcp = bcC.data();
        const scalar* bc0p = bc0.data();
        const scalar* r = rho_->internal().data();
        const scalar* r0 = rho0_.c0.data();
        const scalar* K = K_->internal().data();
        const scalar* K0 = K0_.c0.data();
        const scalar* vk = divK.internal().data();
        const scalar* st = stab.data();
        const scalar* rt = thermo_->rhoField()->internal().data();
        const scalar* rg = gas.rhoField()->internal().data();
        const scalar* dp = dpdt_ ? dpdt_->internal().data() : nullptr;
        scalar* pa = a.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar ddtK = rDeltaT * ((bcp[c] * r[c]) * K[c] - (bc0p[c] * r0[c]) * K0[c]);
                const scalar pw = ((bcp[c] + st[c]) * (rt[c] / rg[c])) * (dp ? -dp[c] : scalar(0));
                pa[c] = (ddtK + vk[c]) + pw;
            });
        E.addSource(a, -1);
    }
    // Diffusive transport: -laplacian(alpha_gas kappa/Cp, h), alpha_gas the
    // ubRhoThermo phase fraction rho b/rho_u (c/rho_b).
    {
        fv::volScalarField G = calcField14(ctx, "(alpha*alphahe)");
        const scalar* al = (unburnt ? alphau14_ : alphab14_).data();
        const scalar* ah = gas.alpha().internal().data();
        const scalar* ahb = gas.alpha().boundary().data();
        scalar* o = G.internal().data();
        scalar* ob = G.boundary().data();
        // alphaEff = kappa/Cp + alphat (RAS: the gas's alphat).
        const fv::volScalarField* atF = unburnt ? alphatU14_.get() : alphatB14_.get();
        const scalar* atc = atF ? atF->internal().data() : nullptr;
        const scalar* atb = atF ? atF->boundary().data() : nullptr;
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = al[c] * (ah[c] + (atc ? atc[c] : scalar(0))); });
        // The phase fraction's boundary values: rho b/rho_gas on the faces.
        const scalar* rtb = thermo_->rhoField()->boundary().data();
        const scalar* rgb = gas.rhoField()->boundary().data();
        const scalar* bb = bcB.data();
        parallel_for(nb, VELA_LAMBDA(label i) {
            ob[i] = ((rtb[i] * bb[i]) / rgb[i]) * (ahb[i] + (atb ? atb[i] : scalar(0)));
        });
        G.updateGhosts();
        const std::string ln = "laplacian((alpha." + std::string(unburnt ? "u" : "b") + "*alphahe)," + hBase + ")";
        E -= fv::fvm::laplacian(G, h, schemes_.laplacian(ln), schemes_.grad("grad(" + hBase + ")"));
    }
    if (unburnt) {
        // == fvm::Sp(bSource, h.u)
        Array<scalar> sp(nc);
        const scalar* s = bSource.data();
        scalar* o = sp.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = -s[c]; });
        E.addSp(sp);
    } else {
        // == -bSource (h.u + hf_u - hf_b)
        Array<scalar> su(nc);
        const scalar* s = bSource.data();
        const scalar* hu = uThermo14_->he().internal().data();
        const scalar hfu = uThermo14_->properties().Hf, hfb = bThermo14_->properties().Hf;
        scalar* o = su.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = -(s[c] * ((hu[c] + hfu) - hfb)); });
        E.addSource(su, 1);
    }
    const double rf = fv::relaxFactor(case_.fvSolution(), "equations", hn, finalIter);
    if (rf > 0) E.relax(static_cast<scalar>(rf));
    logSolve(E.solve(linearSolver(finalIter ? hn + "Final" : hn)));
}

void XiSolver::burn14(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nFaces = ctx.nFaces();
    const scalar rDeltaT = scalar(1) / static_cast<scalar>(time_->deltaT());
    fv::volScalarField& b = *b14_;
    const fv::volScalarField& rhou = *uThermo14_->rhoField();
    const fv::GradScheme gradB = schemes_.grad("grad(b)");

    // n = grad(b), mgb = max(|n|, dMgb).
    fv::volVectorField n = fv::fvc::grad(b, gradB);
    fv::volScalarField mgb = calcField14(ctx, "mgb");
    {
        const Vec3* pc = n.internal().data();
        const Vec3* pb = n.boundary().data();
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] = mag(pc[c]); });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = mag(pb[i]); });
    }
    scalar dMgb;
    {
        const scalar* bc = b.internal().data();
        const scalar* mc = mgb.internal().data();
        scalar sums[3];
        sums[0] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * ((bc[c] * (1 - bc[c])) * mc[c]); });
        sums[1] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c] * (bc[c] * (1 - bc[c])); });
        sums[2] = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return m.V[c]; });
        parallel::sum(sums, 3);
        dMgb = (mgbCoeff14_ * (sums[0] / sums[2])) / ((sums[1] / sums[2]) + kSmall14) + kSmall14;
    }
    {
        scalar* mc = mgb.internal().data();
        scalar* mb = mgb.boundary().data();
        const scalar d = dMgb;
        parallel_for(nc, VELA_LAMBDA(label c) { mc[c] = maxS(mc[c], d); });
        parallel_for(nb, VELA_LAMBDA(label i) { mb[i] = maxS(mb[i], d); });
        mgb.updateGhosts();
    }
    fv::surfaceScalarField nf(ctx, "nf", scalar(0));
    {
        const fv::surfaceVectorField nfI = fv::fvc::interpolate(n);
        const fv::surfaceScalarField sn = fv::fvc::snGrad(b, schemes_.snGrad("snGrad(b)"), gradB);
        const Vec3* pi = nfI.values().data();
        const scalar* ps = sn.values().data();
        scalar* o = nf.values().data();
        const scalar d = dMgb;
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    o[f] = 0;
                    return;
                }
                const Vec3 Sh = m.Sf[f] / m.magSf[f];
                Vec3 w = pi[f];
                w = w + Sh * (ps[f] - dot(Sh, w));
                w = w / maxS(mag(w), d);
                o[f] = dot(m.Sf[f], w);
            });
    }
    // phiSt = interpolate(rhou Su Xi) nf; alphaPhiu = phi + phiSt.
    fv::surfaceScalarField phiSt(ctx, "phiSt", scalar(0));
    {
        fv::volScalarField F = calcField14(ctx, "rhouSuXi");
        const scalar* rc = rhou.internal().data();
        const scalar* rb = rhou.boundary().data();
        const scalar* sc = Su_->internal().data();
        const scalar* sb = Su_->boundary().data();
        const scalar* xc = Xi_->internal().data();
        const scalar* xb = Xi_->boundary().data();
        scalar* oc = F.internal().data();
        scalar* ob = F.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = (rc[c] * sc[c]) * xc[c]; });
        parallel_for(nb, VELA_LAMBDA(label i) { ob[i] = (rb[i] * sb[i]) * xb[i]; });
        F.updateGhosts();
        const fv::surfaceScalarField Fi = fv::fvc::interpolate(F);
        const scalar* pf = Fi.values().data();
        const scalar* pn = nf.values().data();
        scalar* o = phiSt.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = v.active(f) ? pf[f] * pn[f] : scalar(0); });
    }
    const scalar mgbStab = ((2 * dMgb) / bMin14_) / mgbCoeff14_;
    {
        scalar* a = alphaPhiu14_->values().data();
        const scalar* p = phi_->values().data();
        const scalar* s = phiSt.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { a[f] = p[f] + s[f]; });
    }

    // Bounded implicit b predictor (upwind on alphaPhiu).
    const Array<scalar> w = upwindWeights14(ctx, *alphaPhiu14_);
    fv::surfaceScalarField phiUD(ctx, "bPhiUD", scalar(0)), phiStUD(ctx, "bPhiStUD", scalar(0)),
        lapPhi(ctx, "bLaplacianPhi", scalar(0));
    std::unique_ptr<fv::surfaceScalarField> lapPhiCorr;
    Array<scalar> Su(nc), Sp(nc);
    {
        fv::volScalarField Db = calcField14(ctx, "Db");  // XiModel Db(): rho nut (laminar: 0)
        if (const fv::volScalarField* nut = nut14()) {
            for (const bool cells : {true, false}) {
                const label n = cells ? nc : ctx.nBoundaryFaces();
                const scalar* r = cells ? rho_->internal().data() : rho_->boundary().data();
                const scalar* nt = cells ? nut->internal().data() : nut->boundary().data();
                scalar* o = cells ? Db.internal().data() : Db.boundary().data();
                parallel_for(n, VELA_LAMBDA(label i) { o[i] = r[i] * nt[i]; });
            }
            Db.updateGhosts();
        }
        fv::fvScalarMatrix lap = fv::fvm::laplacian(Db, b, schemes_.laplacian("laplacian(Db,b)"), gradB);
        linalg::fill(lap.source().span(), scalar(0));
        fv::fvScalarMatrix bPhi = fv::fvm::div(*phi_, b, w);
        fv::fvScalarMatrix bPhiSt = fv::fvm::div(phiSt, b, w);
        const fv::volScalarField divPhiSt = fv::fvc::div(phiSt);
        // bSource = -fvm::Sp(rhou Su Xi mgbStab max(bMin - b, 0), b): its
        // diagonal -(V x), Sp() = diag/V.
        Array<scalar> srcDiag(nc);
        {
            const scalar* rc = rhou.internal().data();
            const scalar* sc = Su_->internal().data();
            const scalar* xc = Xi_->internal().data();
            const scalar* bc = b.internal().data();
            const scalar bMin = bMin14_, ms = mgbStab;
            scalar* o = srcDiag.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    o[c] = -(m.V[c] * ((((rc[c] * sc[c]) * xc[c]) * ms) * maxS(bMin - bc[c], scalar(0))));
                });
        }
        b0_14_.ensure0(b.internal(), b.boundary());
        rho0_.ensure0(rho_->internal(), rho_->boundary());
        fv::fvScalarMatrix eqn = fv::fvm::div(*phi_, b, w);
        addEulerDdt14(ctx, eqn, rDeltaT, nullptr, nullptr, rho_->internal().data(), rho0_.c0.data(), b0_14_.c0.data());
        eqn += bPhiSt;
        eqn -= lap;
        {
            // - bSource - fvm::Sp(divPhiSt, b)
            scalar* d = eqn.ldu().diag().data();
            const scalar* sd = srcDiag.data();
            const scalar* dv = divPhiSt.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { d[c] = (d[c] - sd[c]) - m.V[c] * dv[c]; });
        }
        fvOptions_->addSup(eqn);
        const double a = fv::relaxFactor(case_.fvSolution(), "equations", "b", finalIter);
        if (a > 0) eqn.relax(static_cast<scalar>(a));
        fvOptions_->constrain(eqn);
        logSolve(eqn.solve(linearSolver(finalIter ? "bFinal" : "b")));
        fvOptions_->correct(b);
        phiUD = bPhi.flux();
        phiStUD = bPhiSt.flux();
        {
            const fv::surfaceScalarField lf = lap.flux();
            const scalar* pl = lf.values().data();
            scalar* o = lapPhi.values().data();
            parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = -pl[f]; });
        }
        if (lap.hasFaceFluxCorrection()) {
            lapPhiCorr = std::make_unique<fv::surfaceScalarField>(ctx, "bLaplacianPhiCorr", scalar(0));
            const scalar* pc = lap.faceFluxCorrectionPtr()->data();
            scalar* o = lapPhiCorr->values().data();
            parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = -pc[f]; });
        }
        // Su = bSource.Su() + divPhiSt b (b of the predictor), Sp = bSource.Sp().
        const scalar* sd = srcDiag.data();
        const scalar* dv = divPhiSt.internal().data();
        const scalar* bc = b.internal().data();
        scalar* osu = Su.data();
        scalar* osp = Sp.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                osu[c] = 0 + dv[c] * bc[c];
                osp[c] = sd[c] / m.V[c];
            });
    }

    // MULES corrector with the div(phi,b) scheme's face values.
    const fv::DivScheme divB = schemes_.div("div(phi,b)");
    const fv::surfaceScalarField bf = fv::fvc::interpolate(*alphaPhiu14_, b, divB.interp, gradB);
    fv::surfaceScalarField bPhiCorr(ctx, "bPhiCorr", scalar(0)), bPhiStCorr(ctx, "bPhiStCorr", scalar(0)),
        phiCorr(ctx, "phiCorr", scalar(0)), phiBD(ctx, "phiBD", scalar(0));
    {
        const scalar* p = phi_->values().data();
        const scalar* s = phiSt.values().data();
        const scalar* pf = bf.values().data();
        const scalar* ud = phiUD.values().data();
        const scalar* sud = phiStUD.values().data();
        const scalar* lc = lapPhiCorr ? lapPhiCorr->values().data() : nullptr;
        scalar* o1 = bPhiCorr.values().data();
        scalar* o2 = bPhiStCorr.values().data();
        scalar* o3 = phiCorr.values().data();
        scalar* o4 = phiBD.values().data();
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                o1[f] = p[f] * pf[f] - ud[f];
                if (lc) o1[f] += lc[f];
                o2[f] = s[f] * pf[f] - sud[f];
                o3[f] = o1[f] + o2[f];
                o4[f] = ud[f] + sud[f];
            });
    }
    {
        fv::mules::Controls mc = fv::mules::readFoundationControls(io::solverDict(case_.fvSolution(), "b"));
        mc.foundation = true;
        mc.foundationRho = true;
        log_ << "MULES: Correcting b\n";
        Array<scalar> lambda;
        fv::mules::correct(b, rDeltaT, phiBD, phiCorr, scalar(1), scalar(0), mc, nullptr, Sp.data(), nullptr,
                           rho_->internal().data(), &lambda);
        const scalar* lam = lambda.data();
        scalar* o1 = bPhiCorr.values().data();
        scalar* o2 = bPhiStCorr.values().data();
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                o1[f] *= lam[f];
                o2[f] *= lam[f];
            });
    }
    // XiModel correct() with the new b (SuModel: constant).
    correctXi14();
    // alphaPhiu = phiUD + laplacian flux + bPhiCorr; alphaPhib = phi - alphaPhiu.
    {
        scalar* au = alphaPhiu14_->values().data();
        scalar* ab = alphaPhib14_->values().data();
        const scalar* p = phi_->values().data();
        const scalar* ud = phiUD.values().data();
        const scalar* lp = lapPhi.values().data();
        const scalar* pc = bPhiCorr.values().data();
        parallel_for(
            nFaces, VELA_LAMBDA(label f) {
                au[f] = (ud[f] + lp[f]) + pc[f];
                ab[f] = p[f] - au[f];
            });
    }
    // bSource = Su + Sp b - div(phiStUD + bPhiStCorr); bStab, cStab.
    Array<scalar> bSource(nc), bStab(nc), cStab(nc);
    {
        fv::surfaceScalarField fs(ctx, "phiStb", scalar(0));
        const scalar* s1 = phiStUD.values().data();
        const scalar* s2 = bPhiStCorr.values().data();
        scalar* o = fs.values().data();
        parallel_for(nFaces, VELA_LAMBDA(label f) { o[f] = s1[f] + s2[f]; });
        const fv::volScalarField dv = fv::fvc::div(fs);
        const scalar* pd = dv.internal().data();
        const scalar* su = Su.data();
        const scalar* sp = Sp.data();
        const scalar* bc = b.internal().data();
        const scalar bMin = bMin14_;
        scalar* ob = bSource.data();
        scalar* os = bStab.data();
        scalar* oc = cStab.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                ob[c] = (su[c] + sp[c] * bc[c]) - pd[c];
                os[c] = maxS(bMin - bc[c], scalar(0));
                oc[c] = maxS(bMin - (1 - bc[c]), scalar(0));
            });
    }
    solveH14(true, finalIter, bStab, bSource);
    solveH14(false, finalIter, cStab, bSource);
    profileMark("b equation");
}

void XiSolver::thermophysicalPredictor14(bool finalIter) {
    correctAlphat14();  // thermophysicalTransportPredictor()
    if (!ignited14_) {
        // bXiIgnited: ignited from the start. At ignition the burnt gas
        // takes h.b = h.u + hf_u - hf_b.
        ignited14_ = true;
        thermo::FluidThermo& u = *uThermo14_;
        thermo::FluidThermo& bt = *bThermo14_;
        const scalar dh = u.properties().Hf - bt.properties().Hf;
        Array<scalar> hc = u.he().internal().clone(), hb = u.he().boundary().clone();
        scalar* pc = hc.data();
        scalar* pb = hb.data();
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { pc[c] = pc[c] + dh; });
        parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label i) { pb[i] = pb[i] + dh; });
        assignField14(bt.he(), hc, hb);
        bt.correct();
    }
    burn14(finalIter);
    thermo_->correct();
    updateAlphaUb14();
}

void XiSolver::step14() {
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    storeOldTimesRho();
    b0_14_.advance(b14_->internal(), b14_->boundary());
    hu0_14_.advance(uThermo14_->he().internal(), uThermo14_->he().boundary());
    hb0_14_.advance(bThermo14_->he().internal(), bThermo14_->he().boundary());
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool simpleRho = d.getOrDefault<bool>("SIMPLErho", false);
    PressureCorrectorOptions o;
    o.transient = true;
    o.consistent = d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        storePrevIterRho();
        if (outer == 1 && !simpleRho) solveContinuity();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        thermophysicalPredictor14(final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureRho(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    rhoFromThermo();
}

}  // namespace vela::solvers
