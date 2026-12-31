// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// rhoCentralFoam equivalent: density-based solver with the central-upwind
// (Kurganov) and central (Tadmor) flux schemes. Written from Greenshields,
// Weller, Gasparini and Reese, "Implementation of semi-discrete,
// non-staggered central schemes in a colocated, polyhedral, finite volume
// framework, for high-speed viscous flows", IJNMF 63 (2010) 1-21, and
// checked against OpenFOAM v1912 (tests/compressible/rho_central_validation.sh).
#include "vela/solvers/rho_central.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvc_smooth.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers {

using thermo::ThermoProperties;

// Face states of one step (OpenFOAM's *_pos / *_neg fields).
struct RhoCentralSolver::FaceStates {
    Array<scalar> rhoP, rhoN, pP, pN, eP, eN;
    Array<Vec3> UP, UN, rhoUP, rhoUN;
    Array<scalar> aPos, aNeg, aSf, amaxSf, aphivP, aphivN;
};

namespace {

fv::volScalarField calcField(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// rPsi = 1/psi and c = sqrt(Cp/Cv*rPsi) on cells and boundary faces.
void soundSpeedKernel(label n, const scalar* psi, const scalar* p, const scalar* T, ThermoProperties tp, scalar* rPsi,
                      scalar* c) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar r = scalar(1) / psi[i];
            rPsi[i] = r;
            c[i] = std::sqrt(tp.Cp(p[i], T[i]) / tp.Cv(p[i], T[i]) * r);
        });
}

// Wave speeds and flux weights on every face (zero on empty faces).
// Moving: the volume fluxes are made relative to the mesh motion
// (meshPhi, rhoCentralDyMFoam).
template <bool Moving>
void waveSpeedKernel(const fv::FvView v, label nf, bool kurganov, const scalar* meshPhi, const scalar* rhoP,
                     const scalar* rhoN, const Vec3* rhoUP, const Vec3* rhoUN, const scalar* rPsiP, const scalar* rPsiN,
                     const scalar* cP, const scalar* cN, Vec3* UP, Vec3* UN, scalar* pP, scalar* pN, scalar* aPos,
                     scalar* aNeg, scalar* aSf, scalar* amaxSf, scalar* aphivP, scalar* aphivN) {
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            if (v.active(f) <= 0) {
                UP[f] = UN[f] = Vec3{0, 0, 0};
                pP[f] = pN[f] = aPos[f] = aNeg[f] = aSf[f] = amaxSf[f] = aphivP[f] = aphivN[f] = 0;
                return;
            }
            const Vec3 Sf = v.m.Sf[f];
            const scalar magSf = v.m.magSf[f];
            const Vec3 up = rhoUP[f] / rhoP[f];
            const Vec3 un = rhoUN[f] / rhoN[f];
            UP[f] = up;
            UN[f] = un;
            pP[f] = rhoP[f] * rPsiP[f];
            pN[f] = rhoN[f] * rPsiN[f];
            scalar phivP = dot(up, Sf);
            scalar phivN = dot(un, Sf);
            if (Moving) {  // not if constexpr: nvcc refuses first captures in it
                phivP -= meshPhi[f];
                phivN -= meshPhi[f];
            }
            const scalar cSfP = cP[f] * magSf;
            const scalar cSfN = cN[f] * magSf;
            const scalar ap = std::max(std::max(phivP + cSfP, phivN + cSfN), scalar(0));
            const scalar am = std::min(std::min(phivP - cSfP, phivN - cSfN), scalar(0));
            scalar aP = ap / (ap - am);
            const scalar amax = std::max(std::abs(am), std::abs(ap));
            scalar as = am * aP;
            if (!kurganov) {
                as = scalar(-0.5) * amax;
                aP = scalar(0.5);
            }
            const scalar aN = scalar(1) - aP;
            phivP *= aP;
            phivN *= aN;
            aPos[f] = aP;
            aNeg[f] = aN;
            aSf[f] = as;
            aphivP[f] = phivP - as;
            aphivN[f] = phivN + as;
            // For the Courant number: the largest flux speeds of the
            // central scheme (amaxSf reused, as rhoCentralFoam).
            amaxSf[f] = std::max(std::abs(phivP - as), std::abs(phivN + as));
        });
}

// a * b rounded on its own: nvcc contracts a * b + c into a fused
// multiply-add by default.
VELA_HD inline scalar mulRn(scalar a, scalar b) {
#if defined(__CUDA_ARCH__)
    if constexpr (sizeof(scalar) == sizeof(double))
        return __dmul_rn(a, b);
    else
        return __fmul_rn(a, b);
#else
    return a * b;
#endif
}

// Mass, momentum and energy fluxes. Moving: the pressure work is made
// absolute, phiEp += meshPhi*(a_pos p_pos + a_neg p_neg).
template <bool Moving>
void fluxKernel(const fv::FvView v, label nf, const RhoCentralSolver::FaceStates& s, const scalar* meshPhi, scalar* phi,
                Vec3* phiUp, scalar* phiEp) {
    const scalar *rhoP = s.rhoP.data(), *rhoN = s.rhoN.data(), *pP = s.pP.data(), *pN = s.pN.data();
    const scalar *eP = s.eP.data(), *eN = s.eN.data();
    const Vec3 *UP = s.UP.data(), *UN = s.UN.data(), *rhoUP = s.rhoUP.data(), *rhoUN = s.rhoUN.data();
    const scalar *aP = s.aPos.data(), *aN = s.aNeg.data(), *aSf = s.aSf.data();
    const scalar *avP = s.aphivP.data(), *avN = s.aphivN.data();
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            if (v.active(f) <= 0) {
                phi[f] = 0;
                phiUp[f] = Vec3{0, 0, 0};
                phiEp[f] = 0;
                return;
            }
            // Each product rounded on its own (no fused multiply-add): with equal
            // states on both sides (a wall, or a still outlet at the start) the
            // two terms cancel exactly, as on the CPU and in OpenFOAM. A fused
            // form leaves a 1e-19 residue whose sign an inletOutlet condition
            // reads as inflow.
            phi[f] = mulRn(avP[f], rhoP[f]) + mulRn(avN[f], rhoN[f]);
            phiUp[f] = (avP[f] * rhoUP[f] + avN[f] * rhoUN[f]) + (aP[f] * pP[f] + aN[f] * pN[f]) * v.m.Sf[f];
            phiEp[f] = avP[f] * (rhoP[f] * (eP[f] + scalar(0.5) * magSqr(UP[f])) + pP[f]) +
                       avN[f] * (rhoN[f] * (eN[f] + scalar(0.5) * magSqr(UN[f])) + pN[f]) + aSf[f] * pP[f] -
                       aSf[f] * pN[f];
            if (Moving) phiEp[f] += meshPhi[f] * (aP[f] * pP[f] + aN[f] * pN[f]);
        });
}

// Per-cell sum of amaxSf over the cell's faces (fvc::surfaceSum).
void faceSumKernel(const FvMeshView m, const scalar* a, scalar* out) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label q = m.cellFaceOffsets[c]; q < m.cellFaceOffsets[c + 1]; ++q) s += a[m.cellFaces[q]];
            out[c] = s;
        });
}

// Explicit update of a conserved cell value: solve(ddt(x) + div(flux) [- div(extra)])
// with the diagonal solver, as OpenFOAM's Euler fvMatrix: diag = V/dt,
// source = x0*V/dt - V*div(flux) [+ V*div(extra)].
// + V*div(extra) for the energy (sigmaDotU); nothing for vectors.
VELA_HD inline void addExtra(scalar& src, scalar V, const scalar* extra, label c) {
    if (extra) src = src + V * (extra[c] / V);
}
VELA_HD inline void addExtra(Vec3&, scalar, const scalar*, label) {}

// Largest value of a cell array on this rank (-1 when empty).
scalar localMax(label n, const scalar* x) {
    return parallel_max<scalar>(n, VELA_LAMBDA(label c) { return x[c]; }, scalar(-1));
}

// rDtCells: the per-cell reciprocal time step of localEuler (else rDt).
// V0: the old cell volumes (the current ones on a static mesh).
template <class T>
void explicitUpdateKernel(const FvMeshView m, scalar rDtU, const scalar* rDtCells, const scalar* V0, const T* x0,
                          const T* sum, const scalar* sumExtra, T* x) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            const scalar rDt = rDtCells ? rDtCells[c] : rDtU;
            T src = rDt * x0[c] * V0[c] - V * (sum[c] / V);
            addExtra(src, V, sumExtra, c);
            x[c] = src / (rDt * V);
        });
}

// U = rhoU/rho (cells).
void velocityKernel(label n, const Vec3* rhoU, const scalar* rho, Vec3* U) {
    parallel_for(n, VELA_LAMBDA(label c) { U[c] = rhoU[c] / rho[c]; });
}

// rhoU = rho*U on boundary faces (and cells with `cells`).
void rhoUKernel(label n, const scalar* rho, const Vec3* U, Vec3* rhoU) {
    parallel_for(n, VELA_LAMBDA(label i) { rhoU[i] = rho[i] * U[i]; });
}

// rhoE = rho*(e + 0.5|U|^2).
void rhoEKernel(label n, const scalar* rho, const scalar* e, const Vec3* U, scalar* rhoE) {
    parallel_for(n, VELA_LAMBDA(label i) { rhoE[i] = rho[i] * (e[i] + scalar(0.5) * magSqr(U[i])); });
}

// e = rhoE/rho - 0.5|U|^2 (cells).
void internalEnergyKernel(label n, const scalar* rhoE, const scalar* rho, const Vec3* U, scalar* e) {
    parallel_for(n, VELA_LAMBDA(label c) { e[c] = rhoE[c] / rho[c] - scalar(0.5) * magSqr(U[c]); });
}

// p = rho/psi (cells).
void pressureKernel(label n, const scalar* rho, const scalar* psi, scalar* p) {
    parallel_for(n, VELA_LAMBDA(label c) { p[c] = rho[c] / psi[c]; });
}

// rho = psi*p (boundary faces).
void rhoBoundaryKernel(label n, const scalar* psi, const scalar* p, scalar* rho) {
    parallel_for(n, VELA_LAMBDA(label b) { rho[b] = psi[b] * p[b]; });
}

// tauMC = muEff*dev2(T(grad(U))) on cells and boundary faces.
void tauMCKernel(label n, const scalar* mu, const Tensor* G, Tensor* tau) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            Tensor t = transpose(G[i]);
            const scalar d = scalar(2) / scalar(3) * tr(t);
            t.xx -= d;
            t.yy -= d;
            t.zz -= d;
            tau[i] = mu ? mu[i] * t : t;  // mu null: dev2(T(grad(U))) alone
        });
}

// sigmaDotU = (muEff_f |Sf| snGrad(U) + Sf.tauMC_f) . (a_pos U_pos + a_neg U_neg),
// tauMC_f linearly interpolated (boundary faces: the boundary value).
// split (OpenFOAM 13's devTau flux): tau is dev2(T(grad(U))) and the face
// stress is muf*(magSf snGrad(U) + Sf & tau_f). negLapFlux (OpenFOAM 13):
// the flux of the solved -laplacian(muEff, U) matrix in place of
// muf magSf snGrad(U), so boundary faces use the patch coefficients.
void sigmaDotUKernel(const fv::FvView v, label nf, const scalar* muf, const Vec3* snGradU, const Tensor* tauC,
                     const Tensor* tauB, const scalar* aP, const scalar* aN, const Vec3* UP, const Vec3* UN,
                     scalar* out, bool split, const Vec3* negLapFlux) {
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            if (v.active(f) <= 0) {
                out[f] = 0;
                return;
            }
            Tensor tf;
            if (f < v.m.nInternalFaces) {
                const scalar w = v.m.weights[f];
                tf = w * tauC[v.m.owner[f]] + (1 - w) * tauC[v.m.neighbour[f]];
            } else {
                tf = tauB[f - v.m.nInternalFaces];
            }
            const Vec3 sigma = negLapFlux ? muf[f] * dot(v.m.Sf[f], tf) - negLapFlux[f]
                               : split    ? muf[f] * (v.m.magSf[f] * snGradU[f] + dot(v.m.Sf[f], tf))
                                          : muf[f] * v.m.magSf[f] * snGradU[f] + dot(v.m.Sf[f], tf);
            out[f] = dot(sigma, aP[f] * UP[f] + aN[f] * UN[f]);
        });
}

// fvm::ddt(rho, psi) - fvc::ddt(rho, psi) (Euler or localEuler): diag += rDt*rho*V,
// source += rDt*rho0*psi0*V + V*rDt*(rho*psi - rho0*psi0).
template <class T>
void viscousDdtKernel(const FvMeshView m, scalar rDtU, const scalar* rDtCells, const scalar* rho, const scalar* rho0,
                      const T* psi, const T* psi0, scalar* diag, T* src) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            const scalar rDt = rDtCells ? rDtCells[c] : rDtU;
            diag[c] += rDt * rho[c] * V;
            src[c] += rDt * rho0[c] * psi0[c] * V;
            src[c] += V * (rDt * (rho[c] * psi[c] - rho0[c] * psi0[c]));
        });
}

// The same on a moving mesh (Euler): source += rDt*rho0*psi0*V0 +
// V*rDt*(rho*psi - rho0*psi0*V0/V).
template <class T>
void viscousDdtMovingKernel(const FvMeshView m, scalar rDt, const scalar* rho, const scalar* rho0, const T* psi,
                            const T* psi0, scalar* diag, T* src) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            const scalar V0 = m.V0[c];
            diag[c] += rDt * rho[c] * V;
            src[c] += rDt * rho0[c] * psi0[c] * V0;
            src[c] += V * (rDt * (rho[c] * psi[c] - rho0[c] * psi0[c] * V0 / V));
        });
}

// OpenFOAM 13 relaxes the equation of a field when a factor is given for it
// (fvMatrix::relax; 1 still enforces diagonal dominance), with the field's
// values when the matrix was built: old, the fields at the start of the
// corrector (Vela solves for the explicit update's result).
template <class T>
void relaxFromOld(const io::Dictionary& fvSolution, fv::FvMatrix<T>& M, fv::VolField<T>& psi, const Array<T>& old,
                  const std::string& name, bool final) {
    const double alpha = fv::relaxFactor(fvSolution, "equations", name, final);
    if (!(alpha > 0)) return;
    Array<T> now = psi.internal().clone();
    psi.internal() = old.clone();
    M.relax(static_cast<scalar>(alpha));
    psi.internal() = std::move(now);
}

// source += V*f (an explicit cell field on the right-hand side).
void addVolumeSourceKernel(const FvMeshView m, const Vec3* f, Vec3* src) {
    parallel_for(m.nCells, VELA_LAMBDA(label c) { src[c] += m.V[c] * f[c]; });
}

// muEff = mu + rho*nut (compressible turbulenceModel::muEff = mut + mu).
void muEffKernel(label n, const scalar* mu, const scalar* rho, const scalar* nut, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = rho[i] * nut[i] + mu[i]; });
}

// OpenFOAM 13: rho*nuEff = rho*(nut + mu/rhoThermo) (nut null: laminar).
void foundationMuEffKernel(label n, const scalar* mu, const scalar* rho, const scalar* rhoThermo, const scalar* nut,
                           scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = rho[i] * ((nut ? nut[i] : scalar(0)) + mu[i] / rhoThermo[i]); });
}

// The correctBoundaryConditions() that ends OpenFOAM's solve of a field
// whose patches are calculated apart from the constraint ones (rho): the
// calculated patches keep their values, the constraint patches (wedge,
// symmetry, ...) take the new cell values.
template <class T>
void evaluateConstraintPatches(fv::VolField<T>& f) {
    for (label i = 0; i < f.nPatches(); ++i) {
        fv::PatchField<T>& p = f.patchField(i);
        if (p.size() == 0 || dynamic_cast<const fv::MixedPatchField<T>*>(&p)) continue;
        p.evaluate(f.internal().data(), f.boundary().data());
    }
}

template <class T>
fv::SurfaceField<T> directed(const fv::surfaceScalarField& dir, const fv::VolField<T>& vf, const fv::InterpScheme& s,
                             const fv::GradScheme& g) {
    return fv::fvc::interpolate(dir, vf, s, g);
}

}  // namespace

// ============================================================== set-up

RhoCentralSolver::RhoCentralSolver(const std::string& caseDir, std::ostream& log, bool movingMesh)
    : CompressibleSolver(caseDir, log, "central", false, "", true, movingMesh), faces_(std::make_unique<FaceStates>()) {
    const fv::FvContext& ctx = *ctx_;
    // OpenFOAM 13/14 shockFluid writes its mass flux phi (AUTO_WRITE);
    // v1912's rhoCentralFoam does not.
    writePhi_ = io::foundationDialect();
    dynamicMesh_ = movingMesh;
    // rhoCentralDyMFoam has no correctPhi and no face momentum.
    writeDivRhoU_ = false;
    writeFaceVelocity_ = false;
    dpdt_.reset();  // no dp/dt term (nor its field) in rhoCentralFoam
    foundation_ = io::foundationCompressibleForms();
    lazyK0_ = foundation_;
    moveKeepsUBoundary_ = foundation_;
    alphatAtPredict_ = foundation_;
    if (io::foundationDialect()) {
        // OpenFOAM Foundation shockFluid runs in foamRun's PIMPLE loop.
        if (const io::Dictionary* pimple = case_.fvSolution().findDict("PIMPLE"))
            nOuterCorrectors_ = std::max(1, pimple->getOrDefault<int>("nOuterCorrectors", 1));
    }
    const ThermoProperties& tp = thermo_->properties();
    if (!thermo_->psiThermo())
        io::refuse("thermophysicalProperties", "rhoCentralFoam needs type hePsiThermo (the density is psi*p)");
    if (tp.energy != ThermoProperties::sensibleInternalEnergy)
        io::refuse("thermophysicalProperties",
                   "rhoCentralFoam solves for the internal energy: give energy "
                   "sensibleInternalEnergy");

    // The viscous terms below use muEff = mu + rho nut.
    if (turbulence_ && turbulence_->modelStress())
        io::refuse("turbulenceProperties", "rhoCentralFoam with Reynolds-stress models (" + turbulence_->type() +
                                               ") is not implemented (the eddy-viscosity models are)");

    // fluxScheme (fvSchemes, default Kurganov).
    std::string flux = "Kurganov";
    schemes_.dict().readIfPresent("fluxScheme", flux);
    if (flux != "Kurganov" && flux != "Tadmor")
        throw std::runtime_error("fvSchemes/fluxScheme: " + flux + " is not Kurganov or Tadmor");
    kurganov_ = flux == "Kurganov";

    // inviscid when the largest cell viscosity is zero (all ranks).
    {
        const scalar mx = localMax(ctx.nCells(), thermo_->mu().internal().data());
        inviscid_ = !(parallel::max(mx) > 0);
    }
    // Euler, or localEuler (local time stepping) for every term.
    for (const char* term : {"ddt(rho)", "ddt(rhoU)", "ddt(rhoE)", "ddt(rho,U)", "ddt(rho,e)"}) {
        const fv::DdtScheme::Kind want = lts_ ? fv::DdtScheme::Kind::localEuler : fv::DdtScheme::Kind::Euler;
        if (schemes_.ddt(term).kind != want)
            io::refuse("ddtSchemes", std::string("rhoCentralFoam supports the Euler time derivative, or localEuler "
                                                 "for every term with a localEuler default (") +
                                         term + ")");
    }
    // OpenFOAM v1912's rhoCentralFoam applies no fvOptions to rho, U and e
    // (only the turbulence model equations use them) and never reads
    // MRFProperties.
    // Both behave exactly as in OpenFOAM, so they are logged, and listed as
    // unused entries (not -strict errors).
    const auto unused = [&](const std::string& file, const std::string& message) {
        log_ << "Note: " << message << "\n";
        io::notices().add(io::Notice{io::NoticeKind::unread, file, "", message, true});
    };
    if (!fvOptions_->empty())
        unused("constant/fvOptions",
               "rhoCentralFoam applies fvOptions only to the turbulence model equations, not to rho, U or e "
               "(as OpenFOAM v1912)");
    if (std::filesystem::exists(std::filesystem::path(caseDir) / "constant" / "MRFProperties"))
        unused("constant/MRFProperties", "rhoCentralFoam does not use MRF zones (as OpenFOAM v1912)");

    // The conserved variables are updated explicitly (OpenFOAM solves them
    // with their fvSolution entries, normally "diagonal"; any solver gives
    // the same answer for a diagonal matrix).
    for (const std::string n : {"rho", "rhoU", "rhoE"}) {
        const io::Dictionary& d = io::solverDict(case_.fvSolution(), n);
        for (const io::Entry* en : d.entries()) en->markUsed();
    }
    // Inviscid runs do not solve for U and e (OpenFOAM does not read their
    // solver entries either).
    if (inviscid_) {
        for (const std::string& n : {U_->name(), thermo_->he().name()}) {
            if (const io::Dictionary* sd = case_.fvSolution().findDict("solvers")) {
                if (sd->findEntry(n) && sd->findEntry(n)->isDict())
                    for (const io::Entry* en : sd->findEntry(n)->dict().entries()) en->markUsed();
            }
        }
    }
    // cycleWrite appears in the v1912 tutorials but no OpenFOAM code reads it.
    if (const io::Entry* en = case_.control().dict.findEntry("cycleWrite")) en->markUsed();

    rhoU_ = std::make_unique<fv::volVectorField>(ctx, "rhoU", Vec3{}, "calculated");
    rhoE_ = std::make_unique<fv::volScalarField>(calcField(ctx, "rhoE"));
    // tauMC = muEff dev2(T(grad(U))), registered for maxwellSlipU (zero
    // when inviscid).
    tauMC_ = std::make_unique<fv::volTensorField>(ctx, "tauMC", Tensor{}, "calculated");
    ctx_->registry().add(*tauMC_);
    if (foundation_ && !inviscid_) {
        tauMCMu_ = std::make_unique<fv::volScalarField>(calcField(ctx, "tauMC:muEff"));
        ctx_->registry().add(*tauMCMu_);
    }
    conservedFromPrimitive();
    log_ << "fluxScheme: " << flux << "\n\n";
}

RhoCentralSolver::~RhoCentralSolver() {
    if (tauMC_) ctx_->registry().remove("tauMC");
    if (tauMCMu_) ctx_->registry().remove("tauMC:muEff");
}

void RhoCentralSolver::conservedFromPrimitive() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    rhoUKernel(nc, rho_->internal().data(), U_->internal().data(), rhoU_->internal().data());
    rhoUKernel(nb, rho_->boundary().data(), U_->boundary().data(), rhoU_->boundary().data());
    const fv::volScalarField& e = thermo_->he();
    rhoEKernel(nc, rho_->internal().data(), e.internal().data(), U_->internal().data(), rhoE_->internal().data());
    rhoEKernel(nb, rho_->boundary().data(), e.boundary().data(), U_->boundary().data(), rhoE_->boundary().data());
    rhoU_->updateGhosts();
    rhoE_->updateGhosts();
}

void RhoCentralSolver::logDiagonal(const std::string& name, bool vector) {
    static const char* cmpt[] = {"x", "y", "z"};
    for (int d = 0; d < (vector ? 3 : 1); ++d) {
        if (vector && !ctx_->solveDirection(d)) continue;
        log_ << "diagonal:  Solving for " << name << (vector ? cmpt[d] : "")
             << ", Initial residual = 0, Final residual = 0, No Iterations 0\n";
    }
}

// ============================================================== face states

void RhoCentralSolver::reconstruct() {
    const fv::FvContext& ctx = *ctx_;
    const label nf = ctx.nFaces(), nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const fv::FvView v = ctx.view();
    FaceStates& s = *faces_;
    // OpenFOAM 13 builds rho*U afresh (with the rho boundary values set by
    // the last pressure update); v1912's rhoU keeps the boundary values of
    // its own solve.
    if (foundation_) {
        rhoUKernel(nc, rho_->internal().data(), U_->internal().data(), rhoU_->internal().data());
        rhoUKernel(nb, rho_->boundary().data(), U_->boundary().data(), rhoU_->boundary().data());
        rhoU_->updateGhosts();
    }

    const fv::surfaceScalarField pos(ctx, "pos", scalar(1));
    const fv::surfaceScalarField neg(ctx, "neg", scalar(-1));
    const auto scheme = [&](const std::string& name) {
        return fv::parseDivScheme("Gauss " + schemes_.entry("interpolationSchemes", "reconstruct(" + name + ")"))
            .interp;
    };
    const fv::InterpScheme sRho = scheme("rho"), sU = scheme(U_->name()), sT = scheme(thermo_->T().name());
    if (sRho.skewCorrected || sU.skewCorrected || sT.skewCorrected)
        io::refuse("interpolationSchemes", "skewCorrected reconstruct schemes");

    fv::volScalarField rPsi = calcField(ctx, "rPsi");
    fv::volScalarField c = calcField(ctx, "c");
    {
        const ThermoProperties tp = thermo_->properties();
        const fv::volScalarField& psi = thermo_->psi();
        const fv::volScalarField& T = thermo_->T();
        soundSpeedKernel(nc, psi.internal().data(), p_->internal().data(), T.internal().data(), tp,
                         rPsi.internal().data(), c.internal().data());
        soundSpeedKernel(nb, psi.boundary().data(), p_->boundary().data(), T.boundary().data(), tp,
                         rPsi.boundary().data(), c.boundary().data());
        rPsi.updateGhosts();
        c.updateGhosts();
    }
    const auto g = [&](const std::string& n) { return schemes_.grad("grad(" + n + ")"); };
    auto rhoP = directed(pos, *rho_, sRho, g(rho_->name()));
    auto rhoN = directed(neg, *rho_, sRho, g(rho_->name()));
    auto rhoUP = directed(pos, *rhoU_, sU, g(rhoU_->name()));
    auto rhoUN = directed(neg, *rhoU_, sU, g(rhoU_->name()));
    auto rPsiP = directed(pos, rPsi, sT, g(rPsi.name()));
    auto rPsiN = directed(neg, rPsi, sT, g(rPsi.name()));
    const fv::volScalarField& e = thermo_->he();
    auto eP = directed(pos, e, sT, g(e.name()));
    auto eN = directed(neg, e, sT, g(e.name()));
    auto cP = directed(pos, c, sT, g(c.name()));
    auto cN = directed(neg, c, sT, g(c.name()));

    s.rhoP = std::move(rhoP.values());
    s.rhoN = std::move(rhoN.values());
    s.rhoUP = std::move(rhoUP.values());
    s.rhoUN = std::move(rhoUN.values());
    s.eP = std::move(eP.values());
    s.eN = std::move(eN.values());
    for (Array<scalar>* a : {&s.pP, &s.pN, &s.aPos, &s.aNeg, &s.aSf, &s.amaxSf, &s.aphivP, &s.aphivN})
        if (a->size() != nf) *a = Array<scalar>(nf);
    for (Array<Vec3>* a : {&s.UP, &s.UN})
        if (a->size() != nf) *a = Array<Vec3>(nf);
    const auto waveSpeeds = meshMoving() ? waveSpeedKernel<true> : waveSpeedKernel<false>;
    waveSpeeds(v, nf, kurganov_, meshMoving() ? meshPhi_.data() : nullptr, s.rhoP.data(), s.rhoN.data(), s.rhoUP.data(),
               s.rhoUN.data(), rPsiP.values().data(), rPsiN.values().data(), cP.values().data(), cN.values().data(),
               s.UP.data(), s.UN.data(), s.pP.data(), s.pN.data(), s.aPos.data(), s.aNeg.data(), s.aSf.data(),
               s.amaxSf.data(), s.aphivP.data(), s.aphivN.data());
}

void RhoCentralSolver::courantNumberCentral(scalar& mean, scalar& max) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.mesh().view();
    Array<scalar> sum(ctx.nCells());
    faceSumKernel(m, faces_->amaxSf.data(), sum.data());
    const scalar* s = sum.data();
    const scalar mx =
        parallel::max(parallel_max<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return s[c] / m.V[c]; }, scalar(0)));
    const scalar sumS = parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return s[c]; }));
    const scalar sumV = parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return m.V[c]; }));
    const scalar dt = static_cast<scalar>(time_->deltaT());
    max = scalar(0.5) * mx * dt;
    mean = scalar(0.5) * (sumS / sumV) * dt;
}

void RhoCentralSolver::setDeltaTCentral(scalar co, bool initial) {
    const io::ControlDict& c = case_.control();
    if (!c.dict.getOrDefault<bool>("adjustTimeStep", false)) return;
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    if (foundation_) {
        // OpenFOAM 13 foamRun: min(maxCo/Co deltaT, maxDeltaT), capped by
        // the current deltaT before the first step and by deltaTFactor (1.2)
        // times it afterwards.
        const double dt = time_->deltaT();
        double lim = maxDeltaT;
        if (co > 1e-15) lim = std::min(lim, maxCo / co * dt);
        const double cap = initial ? dt : c.dict.getOrDefault<double>("deltaTFactor", 1.2) * dt;
        time_->setDeltaT(std::min(cap, lim));
        if (!initial) log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        return;
    }
    if (initial) return;
    const double maxFact = maxCo / (co + 1e-15);
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * time_->deltaT(), maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

// OpenFOAM 13 shockFluid::setRDeltaT: controls from PIMPLE (maxCo 0.8,
// rDeltaTSmoothingCoeff 0.02, maxDeltaT and minDeltaT clips only when given;
// maxDeltaT is required if some rDeltaT < rootVSmall), the time scales
// logged before and after the smoothing.
void RhoCentralSolver::setRDeltaTFoundation() {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.mesh().view();
    const label nc = ctx.nCells();
    static const io::Dictionary none;
    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    const io::Dictionary& d = pd ? *pd : none;
    const scalar maxCo = static_cast<scalar>(d.getOrDefault<double>("maxCo", 0.8));
    const scalar smoothingCoeff = static_cast<scalar>(d.getOrDefault<double>("rDeltaTSmoothingCoeff", 0.02));
    Array<scalar> sum(nc);
    faceSumKernel(m, faces_->amaxSf.data(), sum.data());
    scalar* rd = rDeltaT_.data();
    const scalar* sm = sum.data();
    parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = sm[c] / ((2 * maxCo) * m.V[c]); });
    const scalar big = std::numeric_limits<scalar>::max();
    constexpr scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    scalar minRDeltaT = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -rd[c]; }, -big));
    if (d.found("maxDeltaT") || minRDeltaT < rootVSmall) {
        const scalar clip = static_cast<scalar>(1 / d.get<double>("maxDeltaT"));
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = rd[c] > clip ? rd[c] : clip; });
        minRDeltaT = minRDeltaT > clip ? minRDeltaT : clip;
    }
    if (d.found("minDeltaT")) {
        const scalar clip = static_cast<scalar>(1 / d.get<double>("minDeltaT"));
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = rd[c] < clip ? rd[c] : clip; });
        minRDeltaT = minRDeltaT < clip ? minRDeltaT : clip;
    }
    const scalar mn0 = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -(1 / rd[c]); }, -big));
    log_ << "Flow time scale min/max = " << num(mn0) << ", " << num(1 / minRDeltaT) << "\n";
    // correctBoundaryConditions (extrapolatedCalculated: owner values), then
    // fvc::smooth, which ends with the same.
    const label nInt = m.nInternalFaces;
    rDeltaTField_->setInternal(rDeltaT_);
    {
        scalar* ob = rDeltaTField_->boundary().data();
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rd[m.owner[nInt + b]]; });
        rDeltaTField_->evaluateCoupled();
    }
    std::vector<scalar> h = rDeltaT_.toHost();
    if (parallel::nRanks() > 1 || ctx.nGhosts() > 0)
        fv::fvc::smooth(*polyMesh_, h, smoothingCoeff, ltsProcs_, &ctx.mesh().couplings());
    else
        fv::fvc::smooth(*polyMesh_, h, smoothingCoeff);
    rDeltaT_.assign(h);
    const scalar* rs = rDeltaT_.data();
    rDeltaTField_->setInternal(rDeltaT_);
    rDeltaTField_->updateGhosts();
    {
        scalar* ob = rDeltaTField_->boundary().data();
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rs[m.owner[nInt + b]]; });
        rDeltaTField_->evaluateCoupled();
    }
    const scalar mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -(1 / rs[c]); }, -big));
    const scalar mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return 1 / rs[c]; }, -big));
    log_ << "Smoothed flow time scale min/max = " << num(mn) << ", " << num(mx) << "\n";
}

// Local time stepping (rhoCentralFoam's setRDeltaT.H): rDeltaT =
// max(1/maxDeltaT, surfaceSum(amaxSf)/((2 maxCo) V)); the boundary takes the
// owner values (extrapolatedCalculated) before the smoothing, which changes
// only the cells.
void RhoCentralSolver::setRDeltaTCentral() {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.mesh().view();
    const label nc = ctx.nCells();
    const io::ControlDict& cd = case_.control();
    if (foundation_) {
        setRDeltaTFoundation();
        return;
    }
    const scalar maxCo = static_cast<scalar>(cd.dict.getOrDefault<double>("maxCo", 1.0));
    const double maxDeltaT = cd.dict.getOrDefault<double>("maxDeltaT", 1e15);
    const scalar smoothingCoeff = static_cast<scalar>(cd.dict.getOrDefault<double>("rDeltaTSmoothingCoeff", 0.02));
    Array<scalar> sum(nc);
    faceSumKernel(m, faces_->amaxSf.data(), sum.data());
    {
        scalar* rd = rDeltaT_.data();
        const scalar* sm = sum.data();
        const scalar rMaxDeltaT = static_cast<scalar>(1.0 / maxDeltaT);
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar x = sm[c] / ((2 * maxCo) * m.V[c]);
                rd[c] = rMaxDeltaT > x ? rMaxDeltaT : x;
            });
        rDeltaTField_->setInternal(rDeltaT_);
        scalar* ob = rDeltaTField_->boundary().data();
        const label nInt = m.nInternalFaces;
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rd[m.owner[nInt + b]]; });
        // Coupled faces interpolate across the coupling.
        rDeltaTField_->evaluateCoupled();
    }
    if (smoothingCoeff < 1) {
        std::vector<scalar> h = rDeltaT_.toHost();
        if (parallel::nRanks() > 1 || ctx.nGhosts() > 0)
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff, ltsProcs_, &ctx.mesh().couplings());
        else
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff);
        rDeltaT_.assign(h);
    }
    // v1912 smooth ends with correctBoundaryConditions (extrapolatedCalculated).
    rDeltaTField_->setInternal(rDeltaT_);
    rDeltaTField_->updateGhosts();
    {
        const scalar* rd = rDeltaT_.data();
        scalar* ob = rDeltaTField_->boundary().data();
        const label nInt = m.nInternalFaces;
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rd[m.owner[nInt + b]]; });
        rDeltaTField_->evaluateCoupled();
    }
    const scalar* rd = rDeltaT_.data();
    const scalar big = std::numeric_limits<scalar>::max();
    const scalar mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return 1 / rd[c]; }, -big));
    const scalar mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -(1 / rd[c]); }, -big));
    log_ << "Flow time scale min/max = " << num(mn) << ", " << num(mx) << "\n";
}

// ============================================================== time step

void RhoCentralSolver::step() {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();
    const fv::FvView v = ctx.view();
    const FvMeshView m = v.m;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* rDtC = lts_ ? rDeltaT_.data() : nullptr;  // localEuler
    const FaceStates& s = *faces_;
    fv::volVectorField& U = *U_;
    fv::volScalarField& e = thermo_->he();
    fv::volScalarField& rho = *rho_;
    clearSolverRecords();

    // Old-time levels (also those of the turbulence model equations).
    storeOldTimesRho();
    rho0_.ensure0(rho.internal(), rho.boundary());
    const Array<scalar> rho0 = rho.internal().clone();
    const Array<Vec3> rhoU0 = rhoU_->internal().clone();
    Array<scalar> rhoE0 = rhoE_->internal().clone();
    const Array<Vec3> U0 = U.internal().clone();
    const Array<scalar> e0 = e.internal().clone();

    // OpenFOAM Foundation shockFluid: PIMPLE outer correctors rebuild the
    // fluxes from the latest fields and solve again from the old time level.
    const fv::volScalarField* nut = turbulence_ ? turbulence_->findField("nut") : nullptr;
    for (int outer = 0; outer < nOuterCorrectors_; ++outer) {
        // OpenFOAM 13's PIMPLE loop selects the <field>Final solver controls on
        // the last outer corrector; v1912's rhoCentralFoam has no such loop.
        const auto finalName = [&](const std::string& name) {
            return foundation_ && outer + 1 == nOuterCorrectors_ ? name + "Final" : name;
        };
        if (outer > 0) reconstruct();
        // Fluxes.
        fv::surfaceScalarField phi(ctx, "phi", scalar(0));
        fv::surfaceVectorField phiUp(ctx, "phiUp", Vec3{});
        fv::surfaceScalarField phiEp(ctx, "phiEp", scalar(0));
        const bool moving = meshMoving();
        if (moving)
            fluxKernel<true>(v, nf, s, meshPhi_.data(), phi.values().data(), phiUp.values().data(),
                             phiEp.values().data());
        else
            fluxKernel<false>(v, nf, s, nullptr, phi.values().data(), phiUp.values().data(), phiEp.values().data());
        // fvm::ddt on a moving mesh takes the old volumes on the old level.
        const scalar* V0 = moving ? m.V0 : m.V;
        phi_->values() = phi.values().clone();

        // --- continuity: solve(ddt(rho) + div(phi))
        const auto solveContinuity = [&] {
            const Array<scalar> sum = fv::fvc::surfaceIntegrate(phi);
            explicitUpdateKernel<scalar>(m, rDt, rDtC, V0, rho0.data(), sum.data(), nullptr, rho.internal().data());
            // OpenFOAM solves the density equation, which evaluates its
            // patches: processor patches read (or mapped by a mesh change)
            // without values stop holding their own cells' values here.
            if (rho.ghostsHeldAtOwn() && !std::getenv("VELA_RHO_CENTRAL_HELD_RHO")) rho.thawGhosts();
            rho.updateGhosts();
            evaluateConstraintPatches(rho);
            logDiagonal("rho");
            // OpenFOAM 13: alphat from the latest nut and density when the
            // transport is predicted (first outer corrector), not after the
            // turbulence update.
            if (alphatAtPredict_ && alphat_ && outer == 0) updateAlphat();
        };
        // OpenFOAM 13 (prePredictor) updates the density before the stress is
        // built from it; v1912 builds the stress first.
        if (foundation_) solveContinuity();

        // muEff = mu + rho*nut (laminar: mu) and tauMC = muEff*dev2(T(grad(U))).
        // OpenFOAM 13: rho*nuEff = rho*(nut + mu/rhoThermo), rhoThermo = psi p.
        std::unique_ptr<fv::volScalarField> muEffT;
        if (foundation_ && !inviscid_) {
            muEffT = std::make_unique<fv::volScalarField>(calcField(ctx, "muEff"));
            fv::volScalarField rhoThermo(calcField(ctx, "thermo:rho"));
            thermo_->rho(rhoThermo);
            foundationMuEffKernel(nc, thermo_->mu().internal().data(), rho.internal().data(),
                                  rhoThermo.internal().data(), nut ? nut->internal().data() : nullptr,
                                  muEffT->internal().data());
            foundationMuEffKernel(nb, thermo_->mu().boundary().data(), rho.boundary().data(),
                                  rhoThermo.boundary().data(), nut ? nut->boundary().data() : nullptr,
                                  muEffT->boundary().data());
            muEffT->updateGhosts();
            const scalar* src = muEffT->boundary().data();
            scalar* dst = tauMCMu_->boundary().data();
            parallel_for(nb, VELA_LAMBDA(label b) { dst[b] = src[b]; });
    } else if (nut) {
        muEffT = std::make_unique<fv::volScalarField>(calcField(ctx, "muEff"));
        muEffKernel(nc, thermo_->mu().internal().data(), rho.internal().data(), nut->internal().data(),
                    muEffT->internal().data());
        muEffKernel(nb, thermo_->mu().boundary().data(), rho.boundary().data(), nut->boundary().data(),
                    muEffT->boundary().data());
        muEffT->updateGhosts();
    }
    const fv::volScalarField& muEff = muEffT ? *muEffT : thermo_->mu();
    fv::volTensorField* tauMC = inviscid_ ? nullptr : tauMC_.get();
    if (!inviscid_) {
        const auto gradU = fv::fvc::grad(U, schemes_.grad("grad(" + U.name() + ")"));
        // OpenFOAM 13 interpolates muEff and dev2(T(grad(U))) apart.
        tauMCKernel(nc, foundation_ ? nullptr : muEff.internal().data(), gradU.internal().data(),
                    tauMC->internal().data());
        tauMCKernel(nb, foundation_ ? nullptr : muEff.boundary().data(), gradU.boundary().data(),
                    tauMC->boundary().data());
    }

    if (!foundation_) solveContinuity();
    // OpenFOAM 13 builds one momentum matrix (and one energy matrix) from
    // the fields at the start of the corrector: the laplacian's explicit
    // parts (wedge and symmetry rotations, non-orthogonal correction) see
    // the old U, and its patches are updated then (a moving wall takes its
    // new velocity). v1912 assembles after the explicit update.
    std::unique_ptr<fv::fvVectorMatrix> UVisc;
    if (foundation_ && !inviscid_) {
        // The matrix constructor's updateCoeffs: a patch that sets its value
        // there (a moving wall) takes it now; the others (mixed far fields)
        // keep their face values until the solve evaluates them.
        U.updateCoeffs();
        UVisc = std::make_unique<fv::fvVectorMatrix>(fv::fvm::laplacian(
            muEff, U, schemes_.laplacian("laplacian(muEff," + U.name() + ")"), schemes_.grad("grad(U)")));
    }
    // OpenFOAM 13: devTau = divDevTau->flux() of the solved momentum matrix.
    std::unique_ptr<fv::surfaceVectorField> negLapFlux;
    // --- momentum: solve(ddt(rhoU) + div(phiUp)), U = rhoU/rho
    {
        // OpenFOAM 13 solves its one momentum equation from the U at the
        // start of the corrector; with a tolerance-limited solver the result
        // depends on that starting guess.
        const Array<Vec3> UStart = foundation_ && !inviscid_ ? U.internal().clone() : Array<Vec3>();
        const Array<Vec3> sum = fv::fvc::surfaceIntegrate(phiUp);
        {
            // OpenFOAM solves the momentum matrix per valid component: the
            // empty directions of a 2-D or 1-D mesh keep their rhoU, where
            // the flux sum is only round-off (e.g. 1e-20 on warped cells).
            const bool keepX = !ctx.solveDirection(0), keepY = !ctx.solveDirection(1), keepZ = !ctx.solveDirection(2);
            Vec3* rU = rhoU_->internal().data();
            Array<Vec3> before;
            if (keepX || keepY || keepZ) before = rhoU_->internal().clone();
            explicitUpdateKernel<Vec3>(m, rDt, rDtC, V0, rhoU0.data(), sum.data(), nullptr, rU);
            if (keepX || keepY || keepZ) {
                const Vec3* b = before.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        if (keepX) rU[c].x = b[c].x;
                        if (keepY) rU[c].y = b[c].y;
                        if (keepZ) rU[c].z = b[c].z;
                    });
            }
        }
        logDiagonal("rhoU", true);
        // OpenFOAM 13 updates the U patches once, when its momentum matrix
        // is constructed, from the U and p at the start of the corrector
        // (a supersonicFreestream far field reads the old cells); the
        // solve's evaluation then keeps those coefficients.
        if (foundation_) U.updateCoeffs();
        velocityKernel(nc, rhoU_->internal().data(), rho.internal().data(), U.internal().data());
        if (foundation_ && !inviscid_)
            U.evaluateBoundaries();  // the viscous solve below evaluates (and clears) them
        else
            U.correctBoundaryConditions();
        rhoUKernel(nb, rho.boundary().data(), U.boundary().data(), rhoU_->boundary().data());
        if (!inviscid_) {
            // solve(fvm::ddt(rho, U) - fvc::ddt(rho, U) - fvm::laplacian(muEff, U) - fvc::div(tauMC))
            fv::fvVectorMatrix M =
                UVisc ? std::move(*UVisc)
                      : fv::fvm::laplacian(muEff, U, schemes_.laplacian("laplacian(muEff," + U.name() + ")"),
                                           schemes_.grad("grad(U)"));
            M.negate();
            if (moving)
                viscousDdtMovingKernel<Vec3>(m, rDt, rho.internal().data(), rho0.data(), U.internal().data(), U0.data(),
                                             M.ldu().diag().data(), M.source().data());
            else
                viscousDdtKernel<Vec3>(m, rDt, rDtC, rho.internal().data(), rho0.data(), U.internal().data(), U0.data(),
                                       M.ldu().diag().data(), M.source().data());
            const fv::volVectorField divTau = foundation_ ? fv::fvc::div(muEff, *tauMC) : fv::fvc::div(*tauMC);
            addVolumeSourceKernel(m, divTau.internal().data(), M.source().data());
            // OpenFOAM 13 UEqn.relax(): with a factor given (also 1, which
            // still makes the matrix diagonally dominant, the wedge and
            // symmetry rotations included), against the U before the step.
            if (foundation_) {
                relaxFromOld(case_.fvSolution(), M, U, UStart, "U", outer + 1 == nOuterCorrectors_);
                U.internal() = UStart.clone();
            }
            logSolve(M.solve(linearSolver(finalName(U.name()))));
            if (foundation_) negLapFlux = std::make_unique<fv::surfaceVectorField>(M.flux());
            rhoUKernel(nc, rho.internal().data(), U.internal().data(), rhoU_->internal().data());
            rhoUKernel(nb, rho.boundary().data(), U.boundary().data(), rhoU_->boundary().data());
        }
        rhoU_->updateGhosts();
    }
    // --- energy: solve(ddt(rhoE) + div(phiEp) - div(sigmaDotU))
    {
        // OpenFOAM 13: the energy laplacian from the old e and thermo (as
        // the momentum one above).
        std::unique_ptr<fv::fvScalarMatrix> eVisc;
        const Array<scalar> eStart = foundation_ && !inviscid_ ? e.internal().clone() : Array<scalar>();
        if (foundation_ && !inviscid_) {
            const fv::volScalarField alphaEff = alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
            thermo_->updateEnergyBoundaries();
            if (temperatureHeatFlux_) {
                // eddyDiffusivity / Fourier: divq(e) = -fvc::laplacian(kappaEff, T)
                // - fvm::laplacianCorrection(alphaEff, e), kappaEff = kappa +
                // Cp alphat (Cp, while alphaEff = kappa/Cv + alphat): held
                // here negated, as the laplacian below.
                thermo_->Cp(thermoCpCells_, thermoCpBoundary_);
                const Array<scalar> lapT = nonUnityLewisLaplacianT();
                fv::LaplacianScheme unc;
                unc.snGrad.kind = fv::SnGradScheme::Kind::uncorrected;
                eVisc = std::make_unique<fv::fvScalarMatrix>(fv::fvm::laplacian(alphaEff, e, unc));
                const Array<scalar> applied = eVisc->applyToPsi();
                eVisc->addSource(applied, 1);
                eVisc->addSource(lapT, -1);
            } else {
                eVisc = std::make_unique<fv::fvScalarMatrix>(
                    fv::fvm::laplacian(alphaEff, e, schemes_.laplacian("laplacian(alphaEff," + e.name() + ")"),
                                       schemes_.grad("grad(" + e.name() + ")")));
            }
        }
        std::unique_ptr<Array<scalar>> sumSigma;
        if (!inviscid_) {
            const fv::surfaceScalarField muf = fv::fvc::interpolate(muEff);
            const auto snGradU = fv::fvc::snGrad(U, schemes_.snGrad("snGrad(" + U.name() + ")"),
                                                 schemes_.grad("grad(" + U.name() + ")"));
            fv::surfaceScalarField sigmaDotU(ctx, "sigmaDotU", scalar(0));
            sigmaDotUKernel(v, nf, muf.values().data(), snGradU.values().data(), tauMC->internal().data(),
                            tauMC->boundary().data(), s.aPos.data(), s.aNeg.data(), s.UP.data(), s.UN.data(),
                            sigmaDotU.values().data(), foundation_, negLapFlux ? negLapFlux->values().data() : nullptr);
            sumSigma = std::make_unique<Array<scalar>>(fv::fvc::surfaceIntegrate(sigmaDotU));
        }
        // OpenFOAM Foundation's e equation, fvm::ddt(rho, e) + fvc::ddt(rho, K):
        // with the lazily created K_0 (= this step's K) of the first step of
        // a run, the old total energy is rho_0 (e_0 + K).
        if (lazyK0_) rhoEKernel(nc, rho0.data(), e0.data(), U.internal().data(), rhoE0.data());
        lazyK0_ = false;
        const Array<scalar> sum = fv::fvc::surfaceIntegrate(phiEp);
        explicitUpdateKernel<scalar>(m, rDt, rDtC, V0, rhoE0.data(), sum.data(), sumSigma ? sumSigma->data() : nullptr,
                                     rhoE_->internal().data());
        logDiagonal("rhoE");
        internalEnergyKernel(nc, rhoE_->internal().data(), rho.internal().data(), U.internal().data(),
                             e.internal().data());
        // OpenFOAM 13 solves one energy equation (the viscous terms with the
        // thermo of the previous step); v1912 corrects the thermo between
        // its inviscid and viscous parts.
        if (!foundation_ || inviscid_) {
            thermo_->updateEnergyBoundaries();
            e.correctBoundaryConditions();
            thermo_->correct();
        }
        rhoEKernel(nb, rho.boundary().data(), e.boundary().data(), U.boundary().data(), rhoE_->boundary().data());
        if (!inviscid_) {
            // solve(fvm::ddt(rho, e) - fvc::ddt(rho, e) - fvm::laplacian(alphaEff, e))
            const auto assemble = [&] {
                const fv::volScalarField alphaEff = alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
                // The energy patches are updated (with this step's psi) when
                // the matrix is assembled, as OpenFOAM's updateCoeffs().
                thermo_->updateEnergyBoundaries();
                return fv::fvm::laplacian(alphaEff, e, schemes_.laplacian("laplacian(alphaEff," + e.name() + ")"),
                                          schemes_.grad("grad(" + e.name() + ")"));
            };
            fv::fvScalarMatrix E = eVisc ? std::move(*eVisc) : assemble();
            E.negate();
            if (moving)
                viscousDdtMovingKernel<scalar>(m, rDt, rho.internal().data(), rho0.data(), e.internal().data(),
                                               e0.data(), E.ldu().diag().data(), E.source().data());
            else
                viscousDdtKernel<scalar>(m, rDt, rDtC, rho.internal().data(), rho0.data(), e.internal().data(),
                                         e0.data(), E.ldu().diag().data(), E.source().data());
            if (foundation_) {
                relaxFromOld(case_.fvSolution(), E, e, eStart, e.name(), outer + 1 == nOuterCorrectors_);
                e.internal() = eStart.clone();
            }
            logSolve(E.solve(linearSolver(finalName(e.name()))));
            thermo_->correct();
            rhoEKernel(nc, rho.internal().data(), e.internal().data(), U.internal().data(), rhoE_->internal().data());
            rhoEKernel(nb, rho.boundary().data(), e.boundary().data(), U.boundary().data(), rhoE_->boundary().data());
        }
        rhoE_->updateGhosts();
    }
    // --- p = rho/psi, rho_b = psi_b*p_b
    {
        const fv::volScalarField& psi = thermo_->psi();
        pressureKernel(nc, rho.internal().data(), psi.internal().data(), p_->internal().data());
        p_->correctBoundaryConditions();
        rhoBoundaryKernel(nb, psi.boundary().data(), p_->boundary().data(), rho.boundary().data());
        rho.updateGhosts();
    }
    }  // outer correctors
    updateK();
    // turbulence->correct() with this step's mass flux, then alphat.
    if (nut) {
        correctTurbulence(false);  // no PIMPLE loop: never the final iteration
        profileMark("turbulence");
    }
}

int RhoCentralSolver::run() {
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    // rhoCentralDyMFoam: the time step from the previous step's Courant
    // number (zero at the first step), then the mesh moves and the fluxes
    // are built on the moved mesh.
    scalar dymCo = 0;
    // OpenFOAM 13 shockFluid: the Courant number of the fluxes built last
    // (at the start of the previous step's last outer corrector, or from the
    // initial fields) sets the time step; the fluxes are then rebuilt.
    // A moving mesh the same: the fluxes built after the last motion; with
    // local time stepping, rDeltaT comes from those lagged fluxes too.
    const bool laggedCo = foundation_;
    // (Rebuilt on the next mesh by meshToMesh: the step's time step is set
    // already; the fluxes are rebuilt after the motion.)
    if (laggedCo && !resuming_) {
        reconstruct();
        if (!lts_) {
            scalar mean = 0, co = 0;
            courantNumberCentral(mean, co);
            setDeltaTCentral(co, true);
        }
    }
    while (resuming_ || time_->running()) {
        // Rebuilt on the next mesh (meshToMesh): the time step goes on.
        const bool resumed = resuming_;
        resuming_ = false;
        if (!resumed) {
            if (laggedCo && lts_) {
                setRDeltaTCentral();
            } else if (laggedCo) {
                scalar mean = 0, co = 0;
                courantNumberCentral(mean, co);
                log_ << "Mean and max Courant Numbers = " << num(mean) << " " << num(co) << "\n";
                setDeltaTCentral(co);
            } else if (dynamicMesh_) {
                setDeltaTCentral(dymCo);
            } else {
                reconstruct();
                profileMark("reconstruction");
                scalar mean = 0, co = 0;
                courantNumberCentral(mean, co);
                log_ << "Mean and max Courant Numbers = " << num(mean) << " " << num(co) << "\n";
                if (lts_)
                    setRDeltaTCentral();
                else
                    setDeltaTCentral(co);
            }
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            // OpenFOAM 13 swaps meshes before the step (shockFluid preSolve).
            if (changeMeshToMesh()) return 0;  // rebuilt on the new mesh
        }
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        if (laggedCo && !dynamicMesh_) {
            reconstruct();
            profileMark("reconstruction");
        }
        if (dynamicMesh_) {
            if (meshMoving()) {
                moveMesh(false, false);  // no PIMPLE loop: never the final iteration
                profileMark("mesh motion");
            }
            reconstruct();
            profileMark("reconstruction");
            scalar mean = 0;
            courantNumberCentral(mean, dymCo);
            log_ << "Mean and max Courant Numbers = " << num(mean) << " " << num(dymCo) << "\n";
        }
        step();
        profileMark("update");
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFieldsRho(); })) break;
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
