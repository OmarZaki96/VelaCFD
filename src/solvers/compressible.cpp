// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Pressure-based compressible solvers (OpenFOAM rhoSimpleFoam and
// rhoPimpleFoam): momentum with the density-weighted time derivative and
// viscous stress, the energy equation in h or e, the compressible pressure
// equation (with the transonic form and SIMPLEC), the continuity equation
// for rho, and OpenFOAM's pressure limits. Every field operation is a device
// kernel; the floating-point operations follow OpenFOAM's order so that
// results agree to round-off.
#include "vela/solvers/compressible.hpp"
#include "vela/solvers/reacting.hpp"
#include "vela/solvers/fire.hpp"
#include "vela/solvers/reacting_parcel.hpp"
#include "vela/solvers/buoyant.hpp"

#include <typeinfo>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <limits>
#include <optional>
#include <ostream>
#include <set>
#include <stdexcept>
#include <type_traits>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/jump_cyclic.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvc_smooth.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/linalg/vector_ops.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/pimple_residual_control.hpp"
#include "vela/solvers/steady_residual_notice.hpp"

namespace vela::solvers {

namespace {
// VELA_FOUNDATION_READ_DPDT=1 (a gate's control): an OpenFOAM 13/14 case
// writes and reads dpdt on a moving mesh as v1912/v2412 do (Vela up to
// 0.12.1).
bool foundationReadDpdt() {
    const char* v = std::getenv("VELA_FOUNDATION_READ_DPDT");
    return v && std::string(v) == "1";
}

// Boundary arrays for OpenFOAM 13's specieTransfer conditions (kernels kept
// out of the constructor: nvcc's extended lambdas need an addressable parent).
void specieTransferCopy(label n, const scalar* src, scalar* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

void specieTransferKappaEff(label n, const scalar* cp, const scalar* a, const scalar* at, scalar* o) {
    if (at)
        parallel_for(n, VELA_LAMBDA(label b) { o[b] = cp[b] * (a[b] + at[b]); });
    else
        parallel_for(n, VELA_LAMBDA(label b) { o[b] = cp[b] * a[b]; });
}

void specieTransferEnthalpy(label n, const thermo::ThermoProperties* sp, label k, bool hs, const scalar* pb,
                            const scalar* Tb, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label b) { o[b] = hs ? sp[k].Hs(pb[b], Tb[b]) : sp[k].HE(pb[b], Tb[b]); });
}

constexpr scalar kSmall = 1e-15;    // OpenFOAM SMALL
constexpr scalar kGreat = 1e15;     // OpenFOAM GREAT
constexpr double kVSmall = 1e-300;  // OpenFOAM VSMALL

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

// dev2(T(g)) scaled, as the incompressible viscous stress.
VELA_HD inline Tensor muDev2T(scalar mu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return mu * t;
}

std::string fmt(const char* f, double a) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), f, a);
    return buf;
}

// Re-evaluates the constraint patches (coupled, symmetry, wedge) of a
// field whose cells changed, as OpenFOAM does when the field is solved for
// or assigned from an expression; other patches keep their values.
void evaluateConstraintPatches(fv::volScalarField& f) {
    f.evaluateCoupled();
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = f.patchField(i);
        const std::string t = pf.type();
        if (pf.size() > 0 && (t == "symmetryPlane" || t == "symmetry" || t == "wedge"))
            pf.evaluate(f.internal().data(), f.boundary().data());
    }
    f.updateGhosts();
}

// A field written by the caller on every cell and boundary face.
fv::volScalarField scalarTemp(const fv::FvContext& ctx, const std::string& name) {
    return fv::volScalarField(ctx, name, scalar(0), "calculated");
}

// out = a*b on cells and boundary faces.
void product(fv::volScalarField& out, const fv::volScalarField& a, const fv::volScalarField& b) {
    const label nc = out.context().nCells(), nb = out.context().nBoundaryFaces();
    const scalar* ac = a.internal().data();
    const scalar* bc = b.internal().data();
    const scalar* ab = a.boundary().data();
    const scalar* bb = b.boundary().data();
    scalar* oc = out.internal().data();
    scalar* ob = out.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = ac[c] * bc[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = ab[b] * bb[b]; });
}

// sum_c V_c f_c (OpenFOAM fvc::domainIntegrate), all ranks.
scalar domainIntegrate(const fv::FvContext& ctx, const scalar* f) {
    const FvMeshView m = ctx.mesh().view();
    return parallel::sum(parallel_sum<scalar>(ctx.nCells(), VELA_LAMBDA(label c) { return f[c] * m.V[c]; }));
}

// dst = src on the cells and boundary faces, the storage kept (it can hold
// halo or stitched-couple entries past the cells), ghosts updated.
template <class T>
void copyCellAndBoundaryValues(const fv::FvContext& ctx, fv::VolField<T>& dst, const fv::VolField<T>& src) {
    mem::copyBackendToBackend(dst.internal().data(), src.internal().data(),
                              static_cast<std::size_t>(ctx.nCells()) * sizeof(T));
    mem::copyBackendToBackend(dst.boundary().data(), src.boundary().data(),
                              static_cast<std::size_t>(ctx.nBoundaryFaces()) * sizeof(T));
    dst.updateGhosts();
}

// out = rho*U, cells and boundary faces.
void rhoTimesU(const fv::FvContext& ctx, const fv::volScalarField& rho, const fv::volVectorField& U,
               fv::volVectorField& out) {
    const scalar* rc = rho.internal().data();
    const scalar* rb = rho.boundary().data();
    const Vec3* uc = U.internal().data();
    const Vec3* ub = U.boundary().data();
    Vec3* oc = out.internal().data();
    Vec3* ob = out.boundary().data();
    parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
    out.updateGhosts();
}

// phi = interpolate(rho*U) & Sf (compressibleCreatePhi.H).
void massFluxFromRhoU(const fv::FvContext& ctx, const fv::volScalarField& rho, const fv::volVectorField& U,
                      fv::surfaceScalarField& phi) {
    fv::volVectorField rhoU(ctx, "rhoU", Vec3{}, "calculated");
    {
        const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
        const scalar* rc = rho.internal().data();
        const scalar* rb = rho.boundary().data();
        const Vec3* uc = U.internal().data();
        const Vec3* ub = U.boundary().data();
        Vec3* oc = rhoU.internal().data();
        Vec3* ob = rhoU.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
    }
    const fv::surfaceVectorField rUf = fv::fvc::interpolate(rhoU);
    const fv::FvView v = ctx.view();
    const Vec3* uf = rUf.values().data();
    scalar* ph = phi.values().data();
    parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? dot(uf[f], v.m.Sf[f]) : scalar(0); });
}

// Largest and smallest boundary value of one patch (this rank).
void patchMinMax(const scalar* vals, label b0, label n, scalar& mx, scalar& mn) {
    mx = maxS(mx, parallel_max<scalar>(n, VELA_LAMBDA(label k) { return vals[b0 + k]; }, -kGreat));
    mn = minS(mn, -parallel_max<scalar>(n, VELA_LAMBDA(label k) { return -vals[b0 + k]; }, -kGreat));
}

// alphatJayatillekeWallFunction: thermal sublayer constant P(Pr/Prt)
// (Jayatilleke 1969) and the thermal sublayer edge y+ (Newton iteration
// on y+ = (ln(E y+)/kappa + P)/Prat from 11, at most 10 iterations, 0.01
// tolerance).
VELA_HD inline scalar jayatillekeP(scalar Prat) {
    return scalar(9.24) * (std::pow(Prat, scalar(0.75)) - scalar(1)) *
           (scalar(1) + scalar(0.28) * std::exp(scalar(-0.007) * Prat));
}
VELA_HD inline scalar jayatillekeYPlusTherm(scalar P, scalar Prat, scalar kappa, scalar E) {
    constexpr scalar vSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
    scalar ypt = 11;
    for (int i = 0; i < 10; ++i) {
        const scalar f = ypt - (std::log(E * ypt) / kappa + P) / Prat;
        const scalar df = scalar(1) - scalar(1) / (ypt * kappa * Prat);
        const scalar yptNew = ypt - f / df;
        if (yptNew < vSmall) return 0;
        if (std::abs(yptNew - ypt) < scalar(0.01)) return yptNew;
        ypt = yptNew;
    }
    return ypt;
}

// Crank-Nicolson ddt0 update: d = a*(r0*x0 - r00*x00) - oc*d (r0, r00
// null: 1). On a moving mesh (V0 given):
// d = (a*(V0*r0*x0 - V00*r00*x00) - V00*oc*d)/V0.
template <class T>
void cnAdvance(Array<T>& d, label n, scalar a, scalar oc, const scalar* r0, const T* x0, const scalar* r00,
               const T* x00, const scalar* V0 = nullptr, const scalar* V00 = nullptr) {
    T* o = d.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const T now = r0 ? r0[i] * x0[i] : x0[i];
            const T old = r00 ? r00[i] * x00[i] : x00[i];
            if (V0)
                o[i] = (a * (V0[i] * now - V00[i] * old) - V00[i] * oc * o[i]) / V0[i];
            else
                o[i] = a * (now - old) - oc * o[i];
        });
}

}  // namespace

// ============================================================== set-up

CompressibleSolver::CompressibleSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm,
                                       bool buoyant, const std::string& region, bool rhoIO, bool movingMesh,
                                       bool premixed, bool overset, bool engineMesh, bool crankNicolsonMotion,
                                       bool buoyantLts, bool validateTurbulence)
    : IncompressibleSolver(caseDir, log, algorithm, [&] {
          Setup s{buoyant ? "p_rgh" : "p", false, true, region};
          s.movingMesh = movingMesh || engineMesh;
          s.overset = overset;
          s.engineMesh = engineMesh;
          // OpenFOAM 13 non-conformal couples stitched again at every move
          // (fluid).
          s.stitchMovingCouples = movingMesh && !engineMesh && !buoyant && !overset;
          // reactingParcelFoam (pressureControl with pRefRequired false):
          // the transient p_rgh equation gets no reference cell.
          s.noPressureReference = buoyant && !rhoIO && !overset;
          // rhoPimpleFoam refines meshes too (dynamicRefineFvMesh).
          s.refiningMesh = movingMesh && !engineMesh && !premixed && algorithm == "PIMPLE" &&
                           (!buoyant || (io::foundationDialect() && !overset && !region.size()));
          // OpenFOAM 13 shockFluid (rhoCentralDyMFoam), fluid and XiFluid
          // (PIMPLE) swap meshes with the meshToMesh topology changer.
          s.meshToMesh = movingMesh && (algorithm == "central" || (algorithm == "PIMPLE" && io::foundationDialect() &&
                                                                   !buoyant && !engineMesh && !overset));
          return s;
      }()) {
    transient_ = algorithm_ != "SIMPLE";
    // OpenFOAM 13 (Foundation) cases: its viscous stress form and, for e,
    // its pressure work div(phi, p/rho).
    foundationStress_ = foundationPressureWork_ = io::foundationCompressibleForms();
    // OpenFOAM 13 isothermalFluid: no energy equation (thermophysicalPredictor
    // is thermo.correct()).
    if (io::foundationDialect() && region.empty()) {
        try {
            isothermal_ = io::readDictionary(caseDir + "/system/controlDict").getOrDefault<std::string>("solver", "") ==
                          "isothermalFluid";
        } catch (const std::exception&) {
        }
    }
    // Legacy applications on OpenFOAM 13 cases: OpenFOAM 13's momentum
    // transport library (its stress form), with the application's own
    // energy equation.
    // (OpenFOAM 14's legacy applications the same: library-only.)
    if (io::foundationLegacy() || io::foundationLibraryOnly()) foundationStress_ = true;
    buoyant_ = buoyant;
    cnMotion_ = crankNicolsonMotion;
    rhoIO_ = rhoIO;
    const fv::FvContext& ctx = *ctx_;
    ctx_->registry().setMassFlux("phi");  // kg/s

    log_ << "Reading thermophysical properties\n\n";
    if (buoyant_) {
        // The thermodynamic pressure p is read with the thermo (the solved
        // pressure is p_rgh).
        ptData_ = case_.readField("p", startTimeName_);
        pStatic_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, ptData_));
        ctx_->registry().add(*pStatic_);
        pt_ = pStatic_.get();
    } else {
        pt_ = p_.get();
    }
    if (premixed && io::foundationVersion() >= 14)
        makeUbThermo14();
    else
        thermo_ = std::make_unique<thermo::FluidThermo>(ctx, case_, startTimeName_, *pt_);
    // OpenFOAM 13: alphaEff = kappa/Cpv + alphat (v1912 scales alphat by Cp/Cv too).
    // (A thermophysical transport library rule: legacy applications on
    // OpenFOAM 13 cases too.)
    thermo_->setUnscaledAlphat(foundationPressureWork_ || io::foundationLegacy() || io::foundationLibraryOnly());
    // Refinement is checked against v1912 for single-component flow,
    // laminar or with these RAS models.
    if (refinement_) {
        static const std::set<std::string> ras{"kEpsilon", "RNGkEpsilon", "realizableKE", "kOmega", "kOmegaSST"};
        const io::TurbulenceProperties& tp = *turbulenceProps_;
        if (tp.simulationType != "laminar" && !(tp.simulationType == "RAS" && ras.count(tp.model)))
            io::refuse("dynamicMesh", "dynamicRefineFvMesh in rhoPimpleFoam with the " + tp.model +
                                          " model is not supported yet (laminar, or RAS kEpsilon, RNGkEpsilon, "
                                          "realizableKE, kOmega and kOmegaSST so far)");
        if (thermo_->nSpecies() > 0)
            io::refuse("dynamicMesh", "dynamicRefineFvMesh with a multi-component mixture is not supported yet");
    }
    if (!uThermo14_ && thermo_->unburnt() != premixed)
        io::refuse("thermophysicalProperties",
                   premixed ? "XiFoam needs heheuPsiThermo" : "heheuPsiThermo is the thermo of XiFoam only");
    {
        const thermo::ThermoSettings& s = thermo_->settings();
        const io::Dictionary& tt = s.dict.subDict("thermoType");
        if (tt.found("properties")) {
            // (OpenFOAM prints the thermoType dictionary for liquidThermo)
            log_ << "Selecting thermodynamics package \n{\n";
            for (const char* k : {"type", "mixture", "properties", "energy"})
                log_ << "    " << k << std::string(16 - std::strlen(k), ' ') << tt.get<std::string>(k) << ";\n";
            log_ << "}\n\n";
        } else {
            log_ << "Selecting thermodynamics package {" << s.type << ", " << tt.get<std::string>("mixture") << ", "
                 << tt.get<std::string>("transport") << ", " << tt.get<std::string>("thermo") << ", "
                 << tt.get<std::string>("equationOfState") << ", " << tt.get<std::string>("specie") << ", "
                 << tt.get<std::string>("energy") << "}\n\n";
        }
    }
    ctx_->registry().add(thermo_->T());
    ctx_->registry().add(thermo_->psi());  // totalPressure with psi
    ctx_->registry().add(thermo_->mu());   // maxwellSlipU, smoluchowskiJumpT
    // OpenFOAM Foundation names the thermo fields without the "thermo:"
    // prefix (waveTransmissive's psi default is psi there too).
    if (io::foundationDialect()) {
        if (!ctx_->registry().scalarField("psi")) ctx_->registry().add("psi", thermo_->psi());
        if (!ctx_->registry().scalarField("mu")) ctx_->registry().add("mu", thermo_->mu());
    }
    ctx_->registry().setThermoDict(&thermo_->settings().dict);
    ctx_->registry().setBoundaryCp([this] { return thermo_->CpBoundary(); });
    // OpenFOAM 13/14 keep Cp as a field set when the thermo was last corrected;
    // its external walls take kappaEff = kappa + Cp alphat from that field.
    if (io::foundationDialect())
        for (label i = 0; i < thermo_->T().nPatches(); ++i)
            if (dynamic_cast<const fv::ExternalWallHeatFluxTemperaturePatchField*>(&thermo_->T().patchField(i)))
                keepThermoCp_ = true;
    if (keepThermoCp_) keepThermoCp();
    ctx_->registry().setBoundaryKappaEff([this] {
        if (!io::foundationDialect() || !keepsThermoCp() || thermoCpBoundary_.size() != ctx_->nBoundaryFaces())
            return thermo_->kappaEffBoundary(alphat_.get());
        Array<scalar> out(thermoCpBoundary_.size());
        specieTransferKappaEff(out.size(), thermoCpBoundary_.data(), thermo_->alpha().boundary().data(),
                               alphat_ ? alphat_->boundary().data() : nullptr, out.data());
        return out;
    });
    if (ctx_->registry().dataDir().empty()) ctx_->registry().setStartTime(case_.dataDir(), startTimeName_);
    ctx_->registry().setBoundaryMuEff([this] { return muEffBoundary(); });
    if (thermo_->nSpecies() > 0) {
        ctx_->registry().setSpeciesFields([this] {
            std::vector<const fv::volScalarField*> y;
            for (label i = 0; i < thermo_->nSpecies(); ++i) y.push_back(&thermo_->Y(i));
            return y;
        });
        fv::FieldRegistry::SpecieThermo st;
        st.index = [this](const std::string& n) -> label {
            const auto& sp = thermo_->settings().species;
            for (std::size_t i = 0; i < sp.size(); ++i)
                if (sp[i] == n) return static_cast<label>(i);
            return -1;
        };
        st.W = [this](label k) { return thermo_->settings().speciesProps[static_cast<std::size_t>(k)].W; };
        st.cellW = [this](label n, const label* cells, scalar* W) { thermo_->cellW(n, cells, W); };
        st.Hs = [this](label k, label n, const scalar* p, const scalar* T, scalar* Hs) {
            thermo_->specieHs(k, n, p, T, Hs);
        };
        ctx_->registry().setSpecieThermo(std::move(st));
        // OpenFOAM 13 specieTransfer conditions (membrane).
        if (io::foundationDialect()) {
            auto& reg = ctx_->registry();
            reg.add("thermo:he", thermo_->he());
            auto boundaryOf = [](const fv::volScalarField& f) {
                Array<scalar> b(f.boundary().size());
                specieTransferCopy(b.size(), f.boundary().data(), b.data());
                return b;
            };
            reg.setBoundaryArray("DEff", [this, boundaryOf](label) { return boundaryOf(speciesDiffusivity()); });
            reg.setBoundaryArray("alphaEff", [this, boundaryOf](label) {
                // specieTransferTemperature's heat flux is that of
                // nonUnityLewisEddyDiffusivity.
                if (!(Sct_ > 0) || !alphat_)
                    io::refuse("specieTransferTemperature",
                               "needs the nonUnityLewisEddyDiffusivity thermophysical transport model");
                return boundaryOf(alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe());
            });
            // kappa + Cp alphat with OpenFOAM 13's stored Cp (set when the
            // thermo was last corrected).
            reg.setBoundaryArray("kappaEff", [this](label) {
                if (!keepsThermoCp() || thermoCpBoundary_.size() != ctx_->nBoundaryFaces())
                    return thermo_->kappaEffBoundary(alphat_.get());
                Array<scalar> out(thermoCpBoundary_.size());
                const scalar* cp = thermoCpBoundary_.data();
                const scalar* a = thermo_->alpha().boundary().data();
                const scalar* at = alphat_ ? alphat_->boundary().data() : nullptr;
                specieTransferKappaEff(out.size(), cp, a, at, out.data());
                return out;
            });
            for (const bool sensible : {false, true}) {
                reg.setBoundaryArray(sensible ? "hsi" : "hei", [this, sensible](label i) {
                    const label nb = ctx_->nBoundaryFaces();
                    Array<scalar> h(nb);
                    const thermo::ThermoProperties* sp = thermo_->mixtureView().species;
                    const scalar* pb = thermo_->p().boundary().data();
                    const scalar* Tb = thermo_->T().boundary().data();
                    specieTransferEnthalpy(nb, sp, i, sensible, pb, Tb, h.data());
                    return h;
                });
            }
        }
    }

    // Density: read if present (OpenFOAM READ_IF_PRESENT), else thermo.rho().
    // The v1912 buoyant solvers, XiFoam and coldEngineFoam never read it
    // (NO_READ); OpenFOAM 13's fluid modules always do (isothermalFluid's
    // rho, also on a restart, where it is the density the last step ended
    // with, not the thermo's of the written p and T).
    // (OpenFOAM 13/14 XiFluid is an isothermalFluid too.)
    // v1912 to v2606 rhoCentralFoam never read it either (NO_READ: thermo.rho()
    // of the read p and T), though they write it.
    const bool foundationRho = io::foundationCompressibleForms() && !engineMesh;
    const bool esiCentral = algorithm == "central" && !io::foundationDialect();
    if (((!buoyant_ && !premixed && !engineMesh && rhoIO_ && !esiCentral) || foundationRho) &&
        case_.hasField("rho", startTimeName_)) {
        rhoData_ = case_.readField("rho", startTimeName_);
        rho_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, rhoData_));
        rhoFromFile_ = true;
    } else {
        rho_ = std::make_unique<fv::volScalarField>(scalarTemp(ctx, "rho"));
        rhoFromThermo();
    }
    ctx_->registry().add(*rho_);
    // Old-time boundary values of p and U (outletMachNumberPressure).
    ctx_->registry().setOldTimeBoundary([this](const std::string& name) -> const void* {
        if (name == p_->name()) {
            p0_.ensure0(p_->internal(), p_->boundary());
            return p0_.b0.data();
        }
        if (name == U_->name()) {
            U0_.ensure0(U_->internal(), U_->boundary());
            return U0_.b0.data();
        }
        return nullptr;
    });
    // A massFlowRate condition with no stored value: OpenFOAM evaluates it
    // at construction with the density field (not the rhoInlet or rhoOutlet
    // guess), which exists only now here.
    {
        fv::PatchUpdateArgs args;
        args.internal = U_->internal().data();
        args.boundary = U_->boundary().data();
        for (label i = 0; i < U_->nPatches(); ++i) {
            fv::PatchField<Vec3>* fr = &U_->patchField(i);
            const auto* inlet = dynamic_cast<const fv::FlowRateInletVelocityPatchField*>(fr);
            if (!fr->startsFromDensity() && !(inlet && inlet->massFlow())) continue;
            // A stored value is kept (OpenFOAM evaluates only without one).
            if (Udata_.patches[static_cast<std::size_t>(i)].dict.found("value")) continue;
            fr->update(args);
            fr->clearUpdated();
            fr->evaluate(U_->internal().data(), U_->boundary().data());  // this patch only
        }
    }

    // Mass flux phi = interpolate(rho*U) & Sf unless read from the case.
    if (!case_.hasField("phi", startTimeName_)) {
        massFluxFromRhoU(ctx, *rho_, *U_, *phi_);
    }

    K_ = std::make_unique<fv::volScalarField>(scalarTemp(ctx, "K"));
    updateK();
    // Rebuilt after a refinement or a mesh swap (meshToMesh): the mapped K
    // (a merged cell's is the mean of its children's, not that of the mean
    // U), the thermo's own mapped fields and divrhoU.
    if (io::caseOverlay() && (refinement_ || meshToMesh_)) {
        if (case_.hasField("K", startTimeName_)) {
            const auto k = makeVolField<scalar>(ctx, case_.readField("K", startTimeName_));
            copyCellAndBoundaryValues(ctx, *K_, k);
        }
        for (const char* n : {"he", "psi", "mu", "alpha", "rho", "heu"}) {
            fv::volScalarField* f = thermo_->mappedField(n);
            const std::string file = std::string("thermoMapped_") + n;
            if (!f || !case_.hasField(file, startTimeName_)) continue;
            const auto m = makeVolField<scalar>(ctx, case_.readField(file, startTimeName_));
            copyCellAndBoundaryValues(ctx, *f, m);
        }
        if (case_.hasField("divrhoU", startTimeName_)) {
            const auto dv = makeVolField<scalar>(ctx, case_.readField("divrhoU", startTimeName_));
            divRhoU_ = Array<scalar>(ctx.nCells());
            divRhoU_.assign(dv.internalToHost());
            divRhoUMapped_ = true;
        }
    }
    if (transient_) {
        dpdt_ = std::make_unique<fv::volScalarField>(scalarTemp(ctx, "dpdt"));
        // createDpdt.H: on a dynamic mesh read when present (written with the
        // fields, so a restart continues with the previous step's dp/dt); on
        // a static mesh never read nor written. OpenFOAM 13/14 fluid modules
        // never read nor write it (a restart starts with dp/dt = 0); only a
        // topology change maps it (the rebuilt solver's overlay).
        if (meshDynamic() && thermo_->dpdt() && case_.hasField("dpdt", startTimeName_) &&
            (!io::foundationCompressibleForms() || io::caseOverlay() || foundationReadDpdt())) {
            const auto r = makeVolField<scalar>(ctx, case_.readField("dpdt", startTimeName_));
            dpdt_->setInternal(r.internalToHost());
            dpdt_->boundary().assign(r.boundaryToHost());
        }
        // createDpdt.H takes fvc::ddt(p), which creates p's old level (the
        // buoyant solvers do it once p has its reference level).
        if (!buoyant_) p0_.ensure0(p_->internal(), p_->boundary());
    }

    // Unsupported combinations.
    fvOptions_->setDensity(rho_.get(), &thermo_->mu(), thermo_.get(), &schemes_, [this]() -> const fv::volScalarField* {
        return turbulence_ ? turbulence_->findField("nut") : nullptr;
    });
    fvOptions_->setOldDensity([this]() -> const scalar* { return rho0_.has0 ? rho0_.c0.data() : nullptr; });
    flowMassSources_ = fvOptions_->hasMassSources();
    if (transient_) {
        // Local time stepping: ddtSchemes default localEuler (OpenFOAM
        // fv::localEulerDdt::enabled); then every term must be localEuler.
        lts_ = schemes_.ddt("default").kind == fv::DdtScheme::Kind::localEuler;
        for (const char* term :
             {"ddt(rho,U)", "ddt(rho,h)", "ddt(rho,e)", "ddt(rho,K)", "ddt(rho)", "ddt(p)", "ddt(p_rgh)"}) {
            const fv::DdtScheme s = schemes_.ddt(term);
            // The buoyant solvers: Euler, backward and (buoyantPimpleFoam
            // itself) CrankNicolson.
            const bool buoyantCn = s.kind == fv::DdtScheme::Kind::CrankNicolson && crankNicolsonMotion;
            if (buoyant_ && !(buoyantLts && lts_) && s.kind != fv::DdtScheme::Kind::Euler &&
                s.kind != fv::DdtScheme::Kind::backward && !buoyantCn)
                io::refuse("ddtSchemes", std::string("buoyantPimpleFoam cases support Euler, backward and "
                                                     "CrankNicolson time derivatives (the other buoyant solvers "
                                                     "Euler and backward) (") +
                                             term + ")");
            const bool ok = lts_ ? s.kind == fv::DdtScheme::Kind::localEuler
                                 : (s.kind == fv::DdtScheme::Kind::Euler || s.kind == fv::DdtScheme::Kind::backward ||
                                    s.kind == fv::DdtScheme::Kind::CrankNicolson);
            if (!ok)
                io::refuse("ddtSchemes", std::string("compressible solvers support Euler, backward and "
                                                     "CrankNicolson time derivatives, or localEuler for every term "
                                                     "with a localEuler default (") +
                                             term + ")");
        }
        if (lts_) {
            if (parallel::nRanks() > 1) ltsProcs_ = parallel::processorPatches(*polyMesh_, case_.meshExtras());
            log_ << "Using LTS\n";
            fillArray(rDeltaT_, ctx.nCells(), scalar(1));
            rDeltaTField_ = std::make_unique<fv::volScalarField>(ctx, "rDeltaT", scalar(1), "calculated");
            // READ_IF_PRESENT: a restart continues from the stored time scale
            // (it matters for rDeltaTDampingCoeff).
            if (case_.hasField("rDeltaT", startTimeName_)) {
                const auto r = makeVolField<scalar>(ctx, case_.readField("rDeltaT", startTimeName_));
                rDeltaT_.assign(r.internalToHost());
                rDeltaTField_->setInternal(r.internalToHost());
                rDeltaTField_->boundary().assign(r.boundaryToHost());
            }
            ctx_->registry().add(*rDeltaTField_);
            rDeltaTf_ = fv::fvc::interpolate(*rDeltaTField_).values().clone();
            startTimeIndex_ = time_->timeIndex();
        }
        // createDpdt.H evaluates fvc::ddt(p) before the time loop, so a
        // Crank-Nicolson ddt0(p) starts one step before the others (its
        // coefficient is 1 + ocCoeff from the first step on).
        // OpenFOAM 13/14's fluid modules have no createDpdt.H (dpdt is set
        // after each pressure solve), so their ddt0(p) starts in step 1.
        if (crankNicolson("ddt(p)") && (!io::foundationCompressibleForms() || io::foundationCnV1912()))
            cnScalar("ddt0(p)", ctx.nBoundaryFaces());
    }
    // pressureControl (rhoSimpleFoam: reference level required when p has
    // no fixed level; rhoPimpleFoam and buoyantPimpleFoam: never;
    // buoyantSimpleFoam has none).
    const io::Dictionary& d = algorithmDict();
    transonic_ = !buoyant_ && d.getOrDefault<bool>("transonic", false);
    if (transient_ || buoyant_) {
        rhoMax_ = d.found("rhoMax") ? fv::options_detail::readDimensionedScalar(d, "rhoMax") : scalar(kGreat);
        rhoMin_ = d.found("rhoMin") ? fv::options_detail::readDimensionedScalar(d, "rhoMin") : scalar(0);
    }
    // OpenFOAM 13/14: a limitPressure fvConstraint (translated to pMin/pMax)
    // acts in steady buoyant fluid runs too.
    const bool foundationLimits = io::foundationCompressibleForms();
    if (transient_ || !buoyant_ || foundationLimits) {
        bool pLimits = false;
        scalar pMax = -kGreat, pMin = kGreat;
        if (!transient_ && p_->needReference() && !foundationLimits) {
            pLimits = true;
            pMax = pRefValue_;
            pMin = pRefValue_;
        }
        if (d.found("pMax") && d.found("pMin")) {
            pMax_ = static_cast<scalar>(d.get<double>("pMax"));
            pMin_ = static_cast<scalar>(d.get<double>("pMin"));
            limitMaxP_ = limitMinP_ = true;
        } else {
            scalar rhoRefMax = -kGreat, rhoRefMin = kGreat;
            bool rhoLimits = false;
            const scalar* pb = pt_->boundary().data();
            const scalar* rb = rho_->boundary().data();
            for (label i = 0; i < pt_->nPatches(); ++i) {
                const fv::PatchField<scalar>& pf = pt_->patchField(i);
                // OpenFOAM 13/14 limitPressure: calculated patches count too.
                const bool counts = pf.fixesValue() || (foundationLimits && pf.type() == "calculated");
                if (!counts || pf.isEmpty() || pf.coupled()) continue;
                pLimits = true;
                rhoLimits = true;
                if (pf.size() == 0) continue;
                const label b0 = pf.boundaryStart();
                patchMinMax(pb, b0, pf.size(), pMax, pMin);
                patchMinMax(rb, b0, pf.size(), rhoRefMax, rhoRefMin);
            }
            rhoLimits = parallel::min(static_cast<scalar>(rhoLimits ? 1 : 0)) > 0;
            if (rhoLimits) {
                pMax = parallel::max(pMax);
                pMin = parallel::min(pMin);
                rhoRefMax = parallel::max(rhoRefMax);
                rhoRefMin = parallel::min(rhoRefMin);
            }
            const std::string where = case_.fvSolution().sourceName() + " " + algorithm_;
            if (d.readIfPresent("pMax", pMax_)) {
                limitMaxP_ = true;
            } else if (d.found("pMaxFactor")) {
                if (!pLimits)
                    throw std::runtime_error(where +
                                             ": 'pMaxFactor' given but the reference pressure cannot be "
                                             "evaluated from the boundary conditions; give pMax instead");
                pMax_ = pMax * static_cast<scalar>(d.get<double>("pMaxFactor"));
                limitMaxP_ = true;
            } else if (d.found("rhoMax")) {
                if (!pLimits || !rhoLimits)
                    throw std::runtime_error(where +
                                             ": 'rhoMax' given but the reference pressure or density cannot "
                                             "be evaluated from the boundary conditions; give pMax instead");
                pMax_ = maxS(fv::options_detail::readDimensionedScalar(d, "rhoMax") / rhoRefMax, scalar(1)) * pMax;
                limitMaxP_ = true;
            }
            if (d.readIfPresent("pMin", pMin_)) {
                limitMinP_ = true;
            } else if (d.found("pMinFactor")) {
                if (!pLimits)
                    throw std::runtime_error(where +
                                             ": 'pMinFactor' given but the reference pressure cannot be "
                                             "evaluated from the boundary conditions; give pMin instead");
                pMin_ = pMin * static_cast<scalar>(d.get<double>("pMinFactor"));
                limitMinP_ = true;
            } else if (d.found("rhoMin")) {
                if (!pLimits || !rhoLimits)
                    throw std::runtime_error(where +
                                             ": 'rhoMin' given but the reference pressure or density cannot "
                                             "be evaluated from the boundary conditions; give pMin instead");
                pMin_ = minS(fv::options_detail::readDimensionedScalar(d, "rhoMin") / rhoRefMin, scalar(1)) * pMin;
                limitMinP_ = true;
            }
        }
        if (limitMaxP_ || limitMinP_) {
            log_ << "pressureControl\n";
            if (limitMaxP_) log_ << "    pMax " << num(pMax_) << "\n";
            if (limitMinP_) log_ << "    pMin " << num(pMin_) << "\n";
            log_ << "\n";
        }
    }
    initialMass_ = domainIntegrate(ctx, rho_->internal().data());

    // Momentum transport model ("Creating turbulence model"), then the
    // turbulent thermal diffusivity alphat of RAS models.
    log_ << "Creating turbulence model\n\n";
    // chtMultiRegionFoam from v2112 (createFluidFields.H) constructs each fluid
    // region's UEqn matrix before validating its turbulence model: the
    // fvMatrix constructor updates U's boundary coefficients
    // (pressureInletOutletVelocity's value fraction from phi), which the
    // validation's grad(U) sees. (v1912 has no such matrix.)
    if (!case_.region().empty() && io::esiSince(2112) && U_) U_->updateCoeffs();
    createTurbulence(nullptr, validateTurbulence);
    // OpenFOAM 13 eddyDiffusivity / Fourier heat flux in T (see
    // addNonUnityLewisHeatFlux); unityLewis models stay fvm::laplacian(alphaEff, he).
    temperatureHeatFlux_ = foundationPressureWork_ && turbulenceProps_->temperatureGradientHeatFlux;
    if (temperatureHeatFlux_) thermo_->Cp(thermoCpCells_, thermoCpBoundary_);
    // OpenFOAM 14 XiFluid: each gas has its own alphat (XiSolver).
    if (turbulence_->findField("nut") && !uThermo14_) {
        alphatData_ = case_.readField("alphat", startTimeName_);
        alphat_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, alphatData_));
        double prt = 1.0;
        turbulenceProps_->coeffs.readIfPresent("Prt", prt);
        Prt_ = static_cast<scalar>(prt);
        Sct_ = static_cast<scalar>(turbulenceProps_->Sct);
        // OpenFOAM 13 thermo Cp is a stored field, set by thermo.correct():
        // nonUnityLewisEddyDiffusivity's kappaEff uses it with the mass fractions
        // of the last correct, not those of the species solve before the energy.
        if (Sct_ > 0) thermo_->Cp(thermoCpCells_, thermoCpBoundary_);
        std::vector<scalar> wallPrt(static_cast<std::size_t>(ctx.nBoundaryFaces()), 0);
        for (label i = 0; i < alphat_->nPatches(); ++i) {
            const io::PatchFieldData& pd = alphatData_.patches[static_cast<std::size_t>(i)];
            // OpenFOAM Foundation tutorials name the nut field in alphat
            // wall functions; OpenFOAM 13 does not read the entry either.
            if (io::foundationDialect() && pd.type.rfind("compressible::alphat", 0) == 0)
                if (const io::Entry* nut = pd.dict.findEntry("nut")) nut->markUsed();
            if (pd.type == "compressible::alphatWallFunction") {
                const scalar prtw = static_cast<scalar>(pd.dict.getOrDefault<double>("Prt", 0.85));
                if (!(prtw > 0))
                    throw std::runtime_error("alphat patch " + ctx.patches()[i].name +
                                             ": compressible::alphatWallFunction needs Prt > 0");
                const fv::PatchField<scalar>& pf = alphat_->patchField(i);
                for (label j = 0; j < pf.size(); ++j) wallPrt[static_cast<std::size_t>(pf.boundaryStart() + j)] = prtw;
            } else if (pd.type == "compressible::alphatJayatillekeWallFunction") {
                if (!isWallPatchType(ctx.patches()[i].type))
                    throw std::runtime_error("alphat patch " + ctx.patches()[i].name +
                                             ": compressible::alphatJayatillekeWallFunction needs a patch of type "
                                             "wall, not " +
                                             ctx.patches()[i].type);
                JayatillekePatch jp{i, 0.85, 0.41, 9.8};
                jp.Prt = static_cast<scalar>(pd.dict.getOrDefault<double>("Prt", 0.85));
                jp.kappa = static_cast<scalar>(pd.dict.getOrDefault<double>("kappa", 0.41));
                jp.E = static_cast<scalar>(pd.dict.getOrDefault<double>("E", 9.8));
                jayatilleke_.push_back(jp);
            } else if (pd.type == "alphatFilmWallFunction") {
                const io::Dictionary& d = pd.dict;
                if (const std::string f = d.getOrDefault<std::string>("filmRegion", "surfaceFilmProperties");
                    f != "surfaceFilmProperties")
                    io::refuse("alphatFilmWallFunction", "patch " + pd.name + ": filmRegion " + f +
                                                             " (the surfaceFilmProperties film only)");
                AlphatFilmPatch fp{i, 5.5, 11.05, 0.09, 0.41, 0.85};
                fp.B = static_cast<scalar>(d.getOrDefault<double>("B", 5.5));
                fp.yPlusCrit = static_cast<scalar>(d.getOrDefault<double>("yPlusCrit", 11.05));
                fp.Cmu = static_cast<scalar>(d.getOrDefault<double>("Cmu", 0.09));
                fp.kappa = static_cast<scalar>(d.getOrDefault<double>("kappa", 0.41));
                fp.Prt = static_cast<scalar>(d.getOrDefault<double>("Prt", 0.85));
                alphatFilm_.push_back(fp);
            } else if (pd.type.find("alphat") != std::string::npos) {
                io::refuse("bc", "alphat patch " + ctx.patches()[i].name + ": " + pd.type +
                                     " is not implemented (compressible::alphatWallFunction, "
                                     "compressible::alphatJayatillekeWallFunction and alphatFilmWallFunction are)");
            }
        }
        alphatWallPrt_.assign(wallPrt);
        if (!jayatilleke_.empty() || !alphatFilm_.empty()) {
            wallY_.assign(models::nearWallDistance(*polyMesh_, ctx.mesh().hostGeometry().cellCentres));
            yPlusB_.resize(ctx.nBoundaryFaces());
        }
        // OpenFOAM 13/14 keep alphat as read until the transport model's
        // first predict(), which comes before any equation uses it; only
        // a function object at the start time sees the read values.
        if (foundationStress_)
            alphatAsRead_ = true;
        else
            updateAlphat();
    }
    baffles_ = ThermalBaffles1D::New(ctx, case_, *thermo_, log_);
    baffleRegion_ = ThermalBaffleRegion::New(ctx, case_, *polyMesh_, *thermo_, transient_, startTimeName_, log_);
    if (meshDynamic()) {
        if (baffles_ || baffleRegion_)
            io::refuse("dynamicMesh", "thermal baffles on a moving mesh are not supported yet");
        setupMeshMotionRho();
    }
    // Read now so that the unread-keyword scan sees them.
    if (!buoyant_) d.getOrDefault<bool>("SIMPLErho", false);
    reportNotices(false);
    mem::synchronize();
}

CompressibleSolver::~CompressibleSolver() { ctx_->registry().setOldTimeBoundary(nullptr); }

const io::Dictionary& CompressibleSolver::algorithmDict() const {
    static const io::Dictionary empty;
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    return d ? *d : empty;
}

const fv::volScalarField* CompressibleSolver::findExtraScalarField(const std::string& name) const {
    if (name == "rho" && rho_) return rho_.get();
    if (buoyant_ && pt_ && name == pt_->name()) return pt_;
    if (thermo_ && name == thermo_->T().name()) return &thermo_->T();
    if (thermo_ && name == thermo_->he().name()) return &thermo_->he();
    if (name == "K" && K_) return K_.get();
    if (alphat_ && name == alphat_->name()) return alphat_.get();
    if (thermo_)
        for (label i = 0; i < thermo_->nSpecies(); ++i)
            if (thermo_->Y(i).name() == name) return &thermo_->Y(i);
    if (radiation_ && name == "qr") return &radiation_->qr();
    if (radiation_ && name == "G") return radiation_->G();
    if (name == "Qdot" && Qdot_) return Qdot_.get();
    return nullptr;
}


DdtCoeffs CompressibleSolver::ddtCoeffs(const std::string& term) const {
    DdtCoeffs k;
    const scalar dt = static_cast<scalar>(time_->deltaT());
    k.rDt = scalar(1) / dt;
    const fv::DdtScheme s = schemes_.ddt(term);
    if (lts_) {
        k.rDtCells = rDeltaT_.data();
        k.rDtFaces = rDeltaTf_.data();
    }
    if (s.kind == fv::DdtScheme::Kind::backward) {
        k.backward = true;
        // backwardDdtScheme::deltaT0_(vf): GREAT on the first time step
        // (time index 1). After a restart the step is backward: the old-old
        // level is the restart's <field>_0, or a copy of the old one.
        const scalar dt0 = time_->timeIndex() < 2 ? kGreat : static_cast<scalar>(time_->deltaT0());
        k.c = 1 + dt / (dt + dt0);
        k.c00 = dt * dt / (dt0 * (dt + dt0));
        k.c0 = k.c + k.c00;
    }
    return k;
}

namespace {
// OpenFOAM 13: fvm::ddt builds its matrix first, whose constructor updates
// the field's conditions; an advective one's backward form reads (so
// makes) the old-old level before deltaT0_(vf) is taken.
template <class T>
bool hasAdvectivePatch(const fv::VolField<T>& f) {
    for (label i = 0; i < f.nPatches(); ++i) {
        const std::string& t = f.patchField(i).type();
        if (t == "advective" || t == "waveTransmissive" || t == "acousticWaveTransmissive") return true;
    }
    return false;
}
}  // namespace

DdtCoeffs CompressibleSolver::ddtCoeffs(const std::string& term, const void* vf,
                                        std::initializer_list<const void*> touched, bool fieldSeen) const {
    DdtCoeffs k = ddtCoeffs(term);
    if (!k.backward || !io::foundationDialect() || !io::foundationCompressibleForms() || lts_) return k;
    const long long ti = time_->timeIndex();
    if (ti != bwSeenStep13_) {
        bwSeen13_.clear();
        bwSeenStep13_ = ti;
    }
    // The first step of a restart is time step 1 again for a field with no
    // <field>_0 file (deltaT0_(vf) is GREAT while it has fewer than two old
    // levels), but with Time's deltaT0 once its old-old level exists.
    const bool restartFirst = ti >= 2 && ti == time_->startTimeIndex() + 1 &&
                              std::find(restartLazy13_.begin(), restartLazy13_.end(), vf) != restartLazy13_.end();
    if (restartFirst) {
        const bool seen = fieldSeen || std::find(bwSeen13_.begin(), bwSeen13_.end(), vf) != bwSeen13_.end();
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar dt0 = seen ? static_cast<scalar>(time_->deltaT0()) : kGreat;
        k.c = 1 + dt / (dt + dt0);
        k.c00 = dt * dt / (dt0 * (dt + dt0));
        k.c0 = k.c + k.c00;
    }
    // A field read with its <field>_0 has both levels on the run's first
    // step, also where the start has no time index (a decomposed case's
    // processor directories have no uniform/time): Time's deltaT0.
    const bool readOld = ti < 2 && ti == time_->startTimeIndex() + 1 &&
                         std::find(restartRead13_.begin(), restartRead13_.end(), vf) != restartRead13_.end();
    if (readOld) {
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar dt0 = static_cast<scalar>(time_->deltaT0());
        k.c = 1 + dt / (dt + dt0);
        k.c00 = dt * dt / (dt0 * (dt + dt0));
        k.c0 = k.c + k.c00;
    } else if (ti < 2 && (fieldSeen || std::find(bwSeen13_.begin(), bwSeen13_.end(), vf) != bwSeen13_.end())) {
        // The field has its old-old level (a copy of the old one): backward
        // with Time's deltaT0, controlDict's deltaT on the first step.
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar dt0 = static_cast<scalar>(time_->deltaT0());
        k.c = 1 + dt / (dt + dt0);
        k.c00 = dt * dt / (dt0 * (dt + dt0));
        k.c0 = k.c + k.c00;
    }
    for (const void* t : touched)
        if (std::find(bwSeen13_.begin(), bwSeen13_.end(), t) == bwSeen13_.end()) bwSeen13_.push_back(t);
    return k;
}

const fv::volScalarField* CompressibleSolver::laminarViscosityField() const {
    if (!foundationStress_ || !thermo_) return nullptr;
    if (!nuThermo13_) nuThermo13_ = std::make_unique<fv::volScalarField>(*ctx_, "nu", scalar(0), "calculated");
    fv::volScalarField& nu = *nuThermo13_;
    thermo_->rho(nu);  // psi p (heRhoThermo: its rho)
    const fv::volScalarField& mu = thermo_->mu();
    const scalar* mc = mu.internal().data();
    const scalar* mb = mu.boundary().data();
    scalar* nc = nu.internal().data();
    scalar* nb = nu.boundary().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { nc[c] = mc[c] / nc[c]; });
    parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { nb[b] = nb[b] != 0 ? mb[b] / nb[b] : scalar(0); });
    nu.updateGhosts();
    return nuThermo13_.get();
}

void CompressibleSolver::rhoFromThermo() {
    // rho = thermo.rho() assigns the processor values too, so processor
    // values the field held since a decomposed v2412 overset solve (the
    // hole copy keeps them until the next evaluation) take the thermo's.
    static const bool keepHeld = [] {
        const char* e = std::getenv("VELA_RHO_THERMO_HELD");  // "1": gate control, keep them
        return e && std::string(e) == "1";
    }();
    if (!keepHeld && rho_->ghostsHeldAtOwn()) rho_->thawGhosts();
    thermo_->rho(*rho_);
}

void CompressibleSolver::makeUbThermo14() {
    // OpenFOAM 14 XiFluid's ubRhoThermo: the regress variable b, the
    // unburnt (physicalProperties.u, T.u, h.u) and burnt (.b) gas thermos
    // and their mixture (thermo_): rho = 1/(b/rho_u + c/rho_b), psi alike,
    // mu = b mu_u + c mu_b.
    const fv::FvContext& ctx = *ctx_;
    b14Data_ = case_.readField("b", startTimeName_);
    b14_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, b14Data_));
    // uHomogeneous/bHomogeneous: one gas (reactants, products).
    // uInhomogeneous: species {fu}, mixture(fu) of fuel and oxidant;
    // bInhomogeneous: species {ft}, mixture(ft) of fuel, oxidant and
    // products; both with the stoichiometric air-fuel mass ratio.
    const auto readUb = [&](const std::string& phase, bool& inhomogeneous) {
        const std::string file = case_.constantDir() + "/physicalProperties." + phase;
        if (!io::fileExists(file))
            io::refuse("physicalProperties", "XiFluid: constant/physicalProperties." + phase + " not found");
        io::Dictionary d = io::readDictionary(file, case_.parseOptions());
        const io::Dictionary& tt = d.subDict("thermoType");
        const std::string type = tt.get<std::string>("type"), mix = tt.get<std::string>("mixture");
        const bool u = phase == "u";
        const std::string wantType = u ? "uRhoThermo" : "bRhoThermo";
        const std::string homo = u ? "uHomogeneous" : "bHomogeneous", inhomo = u ? "uInhomogeneous" : "bInhomogeneous";
        const bool egr = u && mix == "uInhomogeneousEGR";
        if (type != wantType || (mix != homo && mix != inhomo && !egr))
            io::refuse("physicalProperties", file + ": OpenFOAM 14 XiFluid: only " + wantType + " with the " + homo +
                                                 (u ? ", uInhomogeneous or uInhomogeneousEGR" : " or " + inhomo) +
                                                 " mixture is supported yet (not " + type + " " + mix + ")");
        if (tt.get<std::string>("energy") != "sensibleEnthalpy")
            io::refuse("physicalProperties", file + ": OpenFOAM 14 XiFluid needs sensibleEnthalpy");
        inhomogeneous = mix == inhomo || egr;
        return d;
    };
    // The pure-mixture settings of one gas of the file.
    const auto pureSettings = [&](io::Dictionary d, const std::string& gasName, const std::string& file) {
        io::Dictionary& tt = d.subDict("thermoType");
        tt.setText("type", "heRhoThermo");
        tt.setText("mixture", "pureMixture");
        io::Dictionary gas = d.subDict(gasName);
        d.set("mixture", std::move(gas));
        return thermo::parseThermoSettings(std::move(d), file, &case_);
    };
    const auto settingsOf = [&](const std::string& phase, bool shell) {
        const std::string file = case_.constantDir() + "/physicalProperties." + phase;
        bool inhomogeneous = false;
        const io::Dictionary d = readUb(phase, inhomogeneous);
        const bool u = phase == "u";
        if (!inhomogeneous) return pureSettings(d, u ? "reactants" : "products", file);
        const bool egr = u && d.subDict("thermoType").get<std::string>("mixture") == "uInhomogeneousEGR";
        const std::vector<std::string> parts = u && !egr ? std::vector<std::string>{"fuel", "oxidant"}
                                                         : std::vector<std::string>{"fuel", "oxidant", "products"};
        thermo::ThermoSettings s = pureSettings(d, parts.front(), file);
        if (shell) return s;  // the ub mixture's shell thermo: one gas
        for (const std::string& n : parts) s.speciesProps.push_back(pureSettings(d, n, file).props);
        s.premixed = egr ? thermo::uInhomogeneousEGR14 : u ? thermo::uInhomogeneous14 : thermo::bInhomogeneous14;
        s.species = egr ? std::vector<std::string>{"fu", "egr"} : std::vector<std::string>{u ? "fu" : "ft"};
        s.stoicRatio = static_cast<scalar>(d.get<double>("stoichiometricAirFuelMassRatio"));
        return s;
    };
    const auto make = [&](const std::string& phase) {
        const io::FieldData td = case_.readField("T." + phase, startTimeName_);
        thermo::ThermoSettings s = settingsOf(phase, false);
        std::vector<io::FieldData> Y;
        for (const std::string& n : s.species) Y.push_back(case_.readField(n + "." + phase, startTimeName_));
        auto t = std::make_unique<thermo::FluidThermo>(ctx, std::move(s), td, *pt_, std::move(Y));
        t->he().setName("h." + phase);
        for (label i = 0; i < t->nSpecies(); ++i)
            t->Y(i).setName(t->settings().species[static_cast<std::size_t>(i)] + "." + phase);
        return t;
    };
    uThermo14_ = make("u");
    bThermo14_ = make("b");
    io::FieldData tm = uThermo14_->TwriteData();
    tm.name = "T";
    thermo_ = std::make_unique<thermo::FluidThermo>(ctx, settingsOf("u", true), std::move(tm), *pt_);
    thermo_->setUbMixture(*uThermo14_, *bThermo14_, *b14_);
    ctx_->registry().add(uThermo14_->T());
    ctx_->registry().add(bThermo14_->T());
    ctx_->registry().add(*b14_);
    for (thermo::FluidThermo* t : {uThermo14_.get(), bThermo14_.get()})
        for (label i = 0; i < t->nSpecies(); ++i) ctx_->registry().add(t->Y(i));
}

bool CompressibleSolver::keepsOldTime(const std::string& name) const {
    // rho, p, the energy and K have time derivatives in the equations.
    if (IncompressibleSolver::keepsOldTime(name) || name == "rho" || name == p_->name() || name == "K") return true;
    return thermo_ && name == thermo_->he().name();
}

void CompressibleSolver::snapshotExtraData(std::vector<io::FieldData>& data) const {
    // As OpenFOAM maps them: T (the thermo recomputes he, psi, mu and alpha
    // from it), rho, K, dpdt, alphat, the mass fractions, and divrhoU of
    // the mesh before the change (rhoPimpleFoam takes it before
    // mesh.update()).
    data.push_back(thermo_->TwriteData());
    // The thermo's own fields, mapped as they are (a merged cell's psi is
    // the mean of its children's, not psi of the mean T).
    for (const char* n : {"he", "psi", "mu", "alpha", "rho", "heu"}) {
        auto* f = const_cast<thermo::FluidThermo&>(*thermo_).mappedField(n);
        if (!f) continue;
        fv::volScalarField copy(*ctx_, std::string("thermoMapped_") + n, scalar(0), "calculated");
        copy.internal().assign(f->internal().toHost());
        copy.boundary().assign(f->boundary().toHost());
        data.push_back(toFieldData(copy, dimensions(0, 0, 0)));
    }
    if (rhoIO_) data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));
    // (p_rgh solvers: p is mapped as it is, not re-formed from p_rgh.)
    if (buoyant_ && refinement_) data.push_back(toFieldData(thermo_->p(), dimensions(1, -1, -2)));
    // OpenFOAM 13 isothermalFluid's netForce is a registered field: mapped
    // with the others (a refined child keeps its parent's force).
    if (buoyant_ && refinement_ && netForce_ && io::foundationDialect()) {
        fv::volVectorField nf(*ctx_, "netForce", Vec3{}, "calculated");
        nf.internal().assign(netForce_->internal().toHost());
        nf.boundary().assign(netForce_->boundary().toHost());
        data.push_back(toFieldData(nf, dimensions(1, -2, -2)));
    }
    data.push_back(toFieldData(*K_, dimensions(0, 2, -2)));
    if (dpdt_) data.push_back(toFieldData(*dpdt_, dimensions(1, -1, -3)));
    if (alphat_) data.push_back(toFieldData(*alphat_, alphatData_));
    for (label i = 0; i < thermo_->nSpecies(); ++i)
        if (!chemistry_ || chemistry_->reducedActive(i)) data.push_back(toFieldData(thermo_->Y(i), thermo_->Ydata(i)));
    // OpenFOAM 13 meshToMesh: isothermalFluid::preSolve stores rhoU = rho*U,
    // mapped with the fields; the new rhoUf is interpolate(mapped rhoU).
    // (The refiner too: preSolve stores rhoU whenever the mesh can change
    // topology; refineUfs/unrefineUfs interpolate it on the faces they
    // touch.)
    if ((meshToMesh_ || (refinement_ && io::foundationDialect())) && momentumUf_) {
        fv::volVectorField rhoU(*ctx_, "rhoU", Vec3{}, "calculated");
        rhoTimesU(*ctx_, *rho_, *U_, rhoU);
        data.push_back(toFieldData(rhoU, dimensions(1, -2, -1)));
    }
    if (meshDynamic() && writeDivRhoU_ &&
        (algorithmDict().getOrDefault<bool>("correctPhi", true) || foundationTopoChanging())) {
        auto& self = const_cast<CompressibleSolver&>(*this);
        self.storeDivRhoU();
        fv::volScalarField div(*ctx_, "divrhoU", scalar(0), "calculated");
        div.internal().assign(divRhoU_.toHost());
        data.push_back(toFieldData(div, dimensions(1, -3, -1)));
    }
}

void CompressibleSolver::oldTimeLevelNames(std::vector<std::string>& names) const {
    if (rho0_.has0) names.push_back("rho_0");
    if (K0_.has0) names.push_back("K_0");
    if (he0_.has0) names.push_back("he_0");
    if (p0_.has0) names.push_back("p_0");
    if (psi0_.has0) names.push_back("psi_0");
    if (pt0_.has0) names.push_back("pt_0");
    if (U0_.has0) names.push_back("U_0");
    if (hasPhi0_) names.push_back("phi_0");
}

void CompressibleSolver::restoreOldTimeLevels(const std::vector<std::string>& names) {
    // OpenFOAM stored them at the time increment and mapped them with the
    // fields: at the start of the step they equal the mapped values.
    const auto has = [&](const char* n) { return std::find(names.begin(), names.end(), n) != names.end(); };
    if (has("rho_0")) rho0_.ensure0(rho_->internal(), rho_->boundary());
    if (has("K_0")) K0_.ensure0(K_->internal(), K_->boundary());
    if (has("he_0")) he0_.ensure0(thermo_->he().internal(), thermo_->he().boundary());
    if (has("p_0")) p0_.ensure0(p_->internal(), p_->boundary());
    if (has("psi_0")) psi0_.ensure0(thermo_->psi().internal(), thermo_->psi().boundary());
    if (has("pt_0") && pt_) pt0_.ensure0(pt_->internal(), pt_->boundary());
    if (has("U_0")) U0_.ensure0(U_->internal(), U_->boundary());
    if (has("phi_0")) {
        phi0_ = phi_->values().clone();
        hasPhi0_ = true;
    }
}

namespace {
// A restart's <field>_0 file as the old levels of `levels`.
template <class T>
bool seedLevels(const fv::FvContext& ctx, const io::Case& c, const std::string& t, TimeLevels<T>& levels,
                const fv::VolField<T>& field) {
    const std::string n = field.name() + "_0";
    if (!c.hasField(n, t)) return false;
    const fv::VolField<T> f0 = makeOldTimeField<T>(ctx, c.readField(n, t));
    levels.seed(f0.internal(), f0.boundary());
    ctx.registry().setRestartOldBoundary(field.name(), std::make_shared<const Array<T>>(f0.boundary().clone()));
    return true;
}

Array<scalar> halfMagSqr(const Array<Vec3>& u) {
    const label n = static_cast<label>(u.size());
    Array<scalar> k(n);
    const Vec3* pu = u.data();
    scalar* pk = k.data();
    parallel_for(n, VELA_LAMBDA(label i) { pk[i] = scalar(0.5) * magSqr(pu[i]); });
    return k;
}

// out = f*(a - b) on the first n entries.
void scaledDifference(scalar f, const Array<scalar>& a, const Array<scalar>& b, label n, Array<scalar>& out) {
    const scalar* pa = a.data();
    const scalar* pb = b.data();
    scalar* po = out.data();
    parallel_for(n, VELA_LAMBDA(label i) { po[i] = f * (pa[i] - pb[i]); });
}

template <class T>
io::FieldData oldLevelData(const fv::FvContext& ctx, const TimeLevels<T>& levels, const std::string& name,
                           const io::FieldData& written, bool ghostsHeld = false) {
    const fv::VolField<T> f(ctx, name, T{}, "calculated");
    return toOldTimeFieldData(f, written, levels.c0, levels.b0, ghostsHeld);
}
}  // namespace

void CompressibleSolver::readExtraRestartOldTimes() {
    const std::string& t = startTimeName_;
    readCrankNicolsonMaps();
    // A Crank-Nicolson restart on a moving mesh (fvcDdtUfCorr): OpenFOAM
    // writes rhoUf's old level (rhoUf_0, once it keeps an old-old one) and
    // ddtCorrDdt0(rhoUf); the first step's store makes rhoUf_0 the old-old
    // level. Without them the restart starts both afresh (VELA_CN_RHOUF_RESTART=0).
    const char* rhoUfRestart = std::getenv("VELA_CN_RHOUF_RESTART");
    if (meshDynamic() && Uf_.size() == ctx_->nFaces() && crankNicolson("ddt(rho,U)") &&
        !(rhoUfRestart && std::string(rhoUfRestart) == "0")) {
        if (case_.hasField("rhoUf_0", t)) {
            // Read with its writing on (OpenFOAM's readOldTimeIfPresent).
            UfOld_.assign(readSurfaceVectorValues(*ctx_, case_.readField("rhoUf_0", t)));
            rhoUfOldOldAsked_ = rhoUfOldWrite_ = true;
        }
        if (case_.hasField("ddtCorrDdt0(rhoUf)", t))
            cnRhoUf_.assign(readSurfaceVectorValues(*ctx_, case_.readField("ddtCorrDdt0(rhoUf)", t)));
    }
    // OpenFOAM writes <specie>_0 for the species it solves with a backward
    // or Crank-Nicolson ddt (v1912/v2412 multiComponentMixture and the
    // reactingFoam family, OpenFOAM 13/14 multicomponent and XiFluid's b, ft,
    // fu, ...): the species are read fields, so a restart reads it as the old
    // level, as for the other fields.
    {
        for (label i = 0; i < thermo_->nSpecies(); ++i) {
            fv::volScalarField& Y = thermo_->Y(i);
            if (case_.hasField(Y.name() + "_0", t)) seedOldTime(Y, case_.readField(Y.name() + "_0", t));
        }
    }
    const bool hasU0 = seedLevels(*ctx_, case_, t, U0_, *U_);
    // U_0 keeps its written processor values, also where U itself is evaluated
    // before the first step (OpenFOAM 13/14 with MRF zones).
    if (hasU0 && dist::active() && !io::v2412Dialect()) U0Held_ = true;
    // (OpenFOAM 13/14: K makes its old level lazily, as K itself when the
    // energy equation first asks for it.)
    // (chtMultiRegionFoam's fluid regions have no createK.H: K is created
    // from U alone, its old level made at its first use.)
    if (hasU0 && K_ && !io::foundationCompressibleForms() && setup_.region.empty()) {
        // createK.H: K's old levels are 0.5*magSqr of U's (both U_0 here).
        K0_.seed(halfMagSqr(U0_.c0), halfMagSqr(U0_.b0));
    }
    const bool hasP0 = seedLevels(*ctx_, case_, t, p0_, *p_);
    // rho_0 is read only with rho itself (READ_IF_PRESENT): a solver whose
    // rho is NO_READ (v1912 buoyant, reactingParcelFoam, coalChemistryFoam)
    // copies the thermo's density, old level included, and never reads it.
    const bool hasRho0 = rhoFromFile_ && readsRestartOldTime(rho_->name()) && seedLevels(*ctx_, case_, t, rho0_, *rho_);
    const bool hasPt0 = buoyant_ && pt_ ? seedLevels(*ctx_, case_, t, pt0_, *pt_) : hasP0;
    restartRead13_.clear();
    if (hasU0) restartRead13_.push_back(U_.get());
    if (hasP0) restartRead13_.push_back(p_.get());
    if (hasRho0) restartRead13_.push_back(rho_.get());
    if (hasPt0 && pt_) restartRead13_.push_back(pt_);
    // (and the registered fields read with theirs: k_0, omega_0, ...)
    for (const auto& [name, f] : ctx_->registry().scalarFields())
        if (f && f->hasRestartOldTime()) restartRead13_.push_back(f);
    if (time_->timeIndex() >= 1) {
        restartLazy13_ = {&thermo_->he(), K_.get()};
        // XiFluid's unburnt energy is not written either (heheuPsiThermo).
        if (thermo_->unburnt()) restartLazy13_.push_back(&thermo_->heu());
        if (!hasU0) restartLazy13_.push_back(U_.get());
        if (!hasP0) restartLazy13_.push_back(p_.get());
        if (!hasRho0) restartLazy13_.push_back(rho_.get());
        if (!hasPt0 && pt_) restartLazy13_.push_back(pt_);
    }
    // v1912/v2412 hePsiThermo, likewise: its constructor computes psi's old
    // levels when p (or T) has them on reading (calculate(..., doOldTimes)),
    // so psi keeps an old level from the start and the first step's
    // fvm::ddt(psi, p) (reactingFoam, fireFoam, PDRFoam) takes psi as it was
    // before the step's energy solve. Without the _0 files the old level is
    // created at that first use, after it. (psi of the old p and T: equal to
    // psi for a perfect gas.)
    // (fireFoam solves for p_rgh: its thermodynamic pressure's p_0 counts, not
    // p_rgh_0.)
    if (!io::foundationDialect() && !thermo_->rhoField() && (legacyPressure_ || buoyant_) &&
        (hasPt0 || case_.hasField(thermo_->T().name() + "_0", t)))
        psi0_.seed(thermo_->psi().internal(), thermo_->psi().boundary());
    // The thermo computes its old levels from p_0 and T_0 when p_0 is read
    // (heThermo::init, heRhoThermo::calculate); without T_0, T's old level
    // is T. T then has old levels, so the run writes T_0, and the next
    // restart reads it. A density not read from a file is a copy of the
    // thermo's, old levels included. (OpenFOAM 13/14 have no such rule.)
    if (hasPt0 && !io::foundationDialect()) {
        const fv::volScalarField& T = thermo_->T();
        if (!seedLevels(*ctx_, case_, t, T0_, T)) T0_.seed(T.internal(), T.boundary());
        const TimeLevels<scalar>& l = ptLevels();
        Array<scalar> hc, hb;
        thermo_->heAt(l.c0, l.b0, T0_.c0, T0_.b0, hc, hb);
        he0_.seed(hc, hb);
    }
    if (!hasRho0 && !rhoFromFile_ && hasPt0 && thermo_->rhoField()) {
        const TimeLevels<scalar>& l = ptLevels();
        Array<scalar> rc, rb;
        if (T0_.has0)
            thermo_->rhoAt(l.c0, l.b0, T0_.c0, T0_.b0, rc, rb);
        else
            thermo_->rhoAt(l.c0, l.b0, rc, rb);
        rho0_.seed(rc, rb);
    }
    // createDpdt.H: dpdt = fvc::ddt(p) at creation, a backward derivative on
    // a restart whose old-old level is a copy of p_0, so rDt*c*(p - p_0)
    // with Time's deltaT0 from uniform/time; from a run of one step (time
    // index 1, deltaT0_(vf) GREAT) c is 1: (p - p_0)/dt. (A fluid region
    // of a multi-region case has no createDpdt.H.)
    // OpenFOAM 13/14's fluid modules create dpdt as 0 and set it only after
    // each pressure solve, so a restart's first step has dpdt = 0 there.
    const bool createDpdt = !io::foundationCompressibleForms();
    if (createDpdt && transient_ && dpdt_ && thermo_->dpdt() && !meshDynamic() && hasPt0 && setup_.region.empty() &&
        time_->timeIndex() >= 1 &&
        (ddtCoeffs("ddt(p)").backward || (!lts_ && schemes_.ddt("ddt(p)").kind == fv::DdtScheme::Kind::Euler))) {
        // (Euler, with p_0 read, e.g. written for another term's backward
        // scheme: (p - p_0)/dt.)
        const bool bwDpdt = ddtCoeffs("ddt(p)").backward;
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar dt0 = static_cast<scalar>(restartDeltaT0_ > 0 ? restartDeltaT0_ : time_->deltaT());
        const scalar f =
            !bwDpdt || time_->timeIndex() < 2 ? scalar(1) / dt : (1 + dt / (dt + dt0)) / dt;
        const TimeLevels<scalar>& l = ptLevels();
        scaledDifference(f, pt_->internal(), l.c0, ctx_->nCells(), dpdt_->internal());
        scaledDifference(f, pt_->boundary(), l.b0, ctx_->nBoundaryFaces(), dpdt_->boundary());
    }
    // Crank-Nicolson: dpdt = rDtCoef*(p - p_0) - oc*ddt0(p) at creation, no
    // advance of ddt0(p) in the start step (a read ddt0(p) is off-centred).
    if (createDpdt && transient_ && dpdt_ && thermo_->dpdt() && !meshDynamic() && setup_.region.empty() &&
        crankNicolson("ddt(p)") && (hasPt0 || case_.hasField("ddt0(p)", t))) {
        const CnDdt0<scalar>& z = cnScalar("ddt0(p)", ctx_->nBoundaryFaces());
        const CnStep st = cnStep("ddt(p)", z, false);
        const TimeLevels<scalar>& l = ptLevels();
        const bool old = hasPt0;
        const auto set = [&](const Array<scalar>& x, const Array<scalar>& x0, const Array<scalar>& d0, label n,
                             Array<scalar>& out) {
            const scalar* px = x.data();
            const scalar* p0 = old ? x0.data() : px;
            const scalar* pd = d0.size() >= n ? d0.data() : nullptr;
            scalar* po = out.data();
            const scalar a = st.rDtCoef, oc = st.oc;
            parallel_for(n, VELA_LAMBDA(label i) { po[i] = a * (px[i] - p0[i]) - (pd ? oc * pd[i] : scalar(0)); });
        };
        set(pt_->internal(), l.c0, z.c, ctx_->nCells(), dpdt_->internal());
        set(pt_->boundary(), l.b0, z.b, ctx_->nBoundaryFaces(), dpdt_->boundary());
    }
    if (case_.hasField(phi_->name() + "_0", t)) {
        phi0_ = makeSurfaceField(*ctx_, case_.readField(phi_->name() + "_0", t)).values().clone();
        phi00_ = phi0_.clone();
        hasPhi0_ = hasPhi00_ = true;
    }
}

namespace {
// Dimensions of a Crank-Nicolson state "ddt0(a)", "ddt0(a,b)" or
// "ddtCorrDdt0(...)": the product of its arguments' dimensions per second.
io::DimensionSet cnDimensions(const std::string& key, const std::vector<io::FieldData>& data) {
    const std::size_t a = key.find('('), e = key.rfind(')');
    const std::string args = key.substr(a + 1, e - a - 1);
    const auto of = [&](const std::string& name) {
        for (const io::FieldData& d : data)
            if (d.name == name) return d.dimensions;
        if (name == "rho") return dimensions(1, -3, 0);
        if (name == "K" || name == "h" || name == "e") return dimensions(0, 2, -2);
        if (name == "phi") return dimensions(1, 0, -1);
        if (name == "U") return dimensions(0, 1, -1);
        if (name == "p") return dimensions(1, -1, -2);
        if (name == "thermo:psi" || name == "psi") return dimensions(0, -2, 2);
        return io::DimensionSet{};
    };
    io::DimensionSet out;
    std::size_t b = 0;
    while (b <= args.size()) {
        std::size_t c = args.find(',', b);
        if (c == std::string::npos) c = args.size();
        const io::DimensionSet d = of(args.substr(b, c - b));
        for (std::size_t i = 0; i < out.exponents.size(); ++i) out.exponents[i] += d.exponents[i];
        b = c + 1;
    }
    out.exponents[2] -= 1;
    return out;
}
}  // namespace

void CompressibleSolver::appendCrankNicolsonMaps(std::vector<io::FieldData>& data) const {
    // DDt0Field: AUTO_WRITE from its creation (OpenFOAM writes the boundary
    // values too; those Vela does not track are written as zero: they are
    // not read back by either code). These replace any generic ddt0 entry
    // of the same name (a field seeded from a file but never advanced).
    const std::vector<io::FieldData> base = data;
    const auto put = [&](io::FieldData d) {
        for (io::FieldData& x : data)
            if (x.name == d.name) {
                x = std::move(d);
                return;
            }
        data.push_back(std::move(d));
    };
    for (const auto& [key, z] : cnScalar_) {
        if (key == "ddtCorrDdt0(phi)") {
            fv::surfaceScalarField d(*ctx_, key);
            d.values() = z.c.clone();
            put(toFieldData(d, cnDimensions(key, base)));
        } else {
            put(cellFieldData<scalar>(*ctx_, key, cnDimensions(key, base), z.c.toHost(), z.b.toHost()));
        }
    }
    for (const auto& [key, z] : cnVector_) {
        std::vector<Vec3> b = z.b.toHost();
        if (key == "ddtCorrDdt0(rho,U)" && dist::active()) {
            // The flux correction interpolates it across processor faces:
            // OpenFOAM reads these values back.
            std::vector<Vec3> g;
            if (cnUGhostSet_) {
                g = cnUGhost_.toHost();
            } else {
                std::vector<Vec3> x = z.c.toHost();
                x.resize(static_cast<std::size_t>(ctx_->nCellsWithGhosts()));
                Array<Vec3> a(x);
                ctx_->fillGhosts(a.data());
                x = a.toHost();
                g.assign(x.begin() + ctx_->nCells(), x.end());
            }
            b.resize(static_cast<std::size_t>(ctx_->nBoundaryFaces()));
            const auto& patches = ctx_->patches();
            for (std::size_t i = 0; i < patches.size(); ++i) {
                if (patches[i].type != "processor" && patches[i].type != "processorCyclic") continue;
                const label g0 = ctx_->mesh().couplings().patchGhostStart[i];
                for (label f = 0; f < patches[i].size; ++f)
                    b[static_cast<std::size_t>(patches[i].start - ctx_->nInternalFaces() + f)] =
                        g[static_cast<std::size_t>(g0 + f)];
            }
        }
        put(cellFieldData<Vec3>(*ctx_, key, cnDimensions(key, base), z.c.toHost(), b));
    }
    // Moving mesh (fvcDdtUfCorr): ddtCorrDdt0(rhoUf), and rhoUf's old level
    // once it keeps an old-old one (OpenFOAM's rhoUf_0).
    if (meshDynamic() && cnRhoUf_.size() == ctx_->nFaces()) {
        put(toFieldData(*ctx_, "ddtCorrDdt0(rhoUf)", cnRhoUf_, dimensions(1, -2, -2)));
        if (rhoUfOldWrite_ && UfOld_.size() == ctx_->nFaces())
            put(toFieldData(*ctx_, "rhoUf_0", UfOld_, dimensions(1, -2, -1)));
    }
}

void CompressibleSolver::readCrankNicolsonMaps() {
    // A DDt0Field read on a restart: off-centred from the first step (start
    // -2), advanced at every use except in the start step itself.
    const std::string& t = startTimeName_;
    const long long run = time_->startTimeIndex();
    std::vector<std::string> scalars = {"ddt0(rho)",   "ddt0(p)",     "ddt0(rho,K)",
                                        "ddt0(rho,h)", "ddt0(rho,e)", "ddtCorrDdt0(phi)"};
    // correctPhi's ddt(psi,pcorr): zero values, but read it is no longer a
    // first Crank-Nicolson step (its coefficient is 1 + ocCoeff).
    scalars.push_back("ddt0(" + psiName() + ",pcorr)");
    // fvm::ddt(psi, p) of reactingFoam/fireFoam/PDRFoam.
    scalars.push_back("ddt0(" + thermo_->psi().name() + "," + p_->name() + ")");
    // fireFoam's fvc::ddt(psi, rho) and fvc::ddt(psi).
    scalars.push_back("ddt0(" + psiName() + "," + rho_->name() + ")");
    scalars.push_back("ddt0(" + psiName() + ")");
    if (p_->name() != "p") scalars.push_back("ddt0(" + p_->name() + ")");
    for (const auto& [name, f] : ctx_->registry().scalarFields())
        if (f && f->name() == name) scalars.push_back("ddt0(rho," + name + ")");
    // The species (multicomponent thermo), which are not in the registry.
    for (label i = 0; i < thermo_->nSpecies(); ++i) {
        const std::string key = "ddt0(rho," + thermo_->Y(i).name() + ")";
        if (std::find(scalars.begin(), scalars.end(), key) == scalars.end()) scalars.push_back(key);
    }
    for (const std::string& key : scalars) {
        if (!case_.hasField(key, t)) continue;
        CnDdt0<scalar>& z = cnScalar_[key];
        if (key == "ddtCorrDdt0(phi)") {
            z.c = makeSurfaceField(*ctx_, case_.readField(key, t)).values().clone();
        } else {
            std::vector<scalar> c, b;
            readCellFieldValues<scalar>(*ctx_, case_.readField(key, t), c, b);
            z.c.assign(c);
            // Only ddt0(p) and ddt0(p_rgh) keep boundary values.
            if (key == "ddt0(p)" || key == "ddt0(" + p_->name() + ")") {
                z.b.assign(b);
            } else {
                z.b = Array<scalar>();
            }
        }
        z.start = -2;
        z.index = run;
    }
    for (const char* key : {"ddt0(rho,U)", "ddtCorrDdt0(rho,U)"}) {
        if (!case_.hasField(key, t)) continue;
        CnDdt0<Vec3>& z = cnVector_[key];
        std::vector<Vec3> c, b;
        const io::FieldData data = case_.readField(key, t);
        readCellFieldValues<Vec3>(*ctx_, data, c, b);
        z.c.assign(c);
        z.b = Array<Vec3>();
        if (std::string(key) == "ddtCorrDdt0(rho,U)" && dist::active()) {
            // Its written processor values (Vela up to 0.12 wrote zero there).
            const fv::volVectorField f = makeOldTimeField<Vec3>(*ctx_, data);
            const std::vector<Vec3> x = f.internal().toHost();
            const std::vector<Vec3> g(x.begin() + ctx_->nCells(), x.end());
            scalar seen = 0;
            for (const Vec3& a : g) seen = std::max(seen, magSqr(a));
            if (parallel::max(seen) > 0) {
                cnUGhost_.assign(g);
                cnUGhostSet_ = true;
                cnUGhostStep_ = run;
            }
        }
        z.start = -2;
        z.index = run;
    }
}

void CompressibleSolver::appendOldTimeData(std::vector<io::FieldData>& data) const {
    IncompressibleSolver::appendOldTimeData(data);
    // The incompressible base writes phi_0 from its own old flux, which a
    // restart seeds from the read phi_0 and this solver never advances (it
    // keeps phi0_): its phi_0 here is the one below.
    data.erase(std::remove_if(data.begin(), data.end(),
                              [&](const io::FieldData& d) { return phi_ && d.name == phi_->name() + "_0"; }),
               data.end());
    const std::size_t n = data.size();
    const auto has = [&](const std::string& name) {
        for (const io::FieldData& d : data)
            if (d.name == name) return true;
        return false;
    };
    for (std::size_t i = 0; i < n; ++i) {
        const std::string name = data[i].name;
        if (has(name + "_0")) continue;
        if (name == U_->name()) {
            if (U0_.has00 && ddtBackward(name)) data.push_back(oldLevelData(*ctx_, U0_, name, data[i], U0Held_));
        } else if (name == p_->name()) {
            if (p0_.has00 && ddtBackward(name)) data.push_back(oldLevelData(*ctx_, p0_, name, data[i]));
        } else if (name == thermo_->T().name()) {
            if (T0_.has0) data.push_back(oldLevelData(*ctx_, T0_, name, data[i]));
        } else if (name == rho_->name()) {
            if (rho0_.has00 && ddtBackward(name)) data.push_back(oldLevelData(*ctx_, rho0_, name, data[i]));
        } else if (buoyant_ && pt_ && name == pt_->name()) {
            if (pt0_.has00 && ddtBackward(name)) data.push_back(oldLevelData(*ctx_, pt0_, name, data[i]));
        } else if (name == phi_->name() && hasPhi00_ && ddtBackward(U_->name())) {
            fv::surfaceScalarField phi0(*ctx_, name + "_0");
            phi0.values() = phi0_.clone();
            io::FieldData d = toFieldData(phi0, data[i].dimensions);
            d.name = name + "_0";
            data.push_back(std::move(d));
        }
    }
    {
        // <specie>_0 of the solved species: OpenFOAM 13/14 once the old
        // level exists, v1912/v2412 once the old-old level does (X_0 is
        // written when X_0_0 exists).
        const label inert = thermo_->inertIndex();
        const label need = io::foundationDialect() ? 1 : 2;
        for (label s = 0; s < thermo_->nSpecies(); ++s) {
            if (s == inert) continue;
            const fv::volScalarField& Y = thermo_->Y(s);
            // (ddt(rho,<Y>) as the schemes give it, regular expressions included)
            const fv::DdtScheme::Kind yk = schemes_.ddt("ddt(" + rho_->name() + "," + Y.name() + ")").kind;
            const bool twoLevels = yk == fv::DdtScheme::Kind::backward || yk == fv::DdtScheme::Kind::CrankNicolson;
            if (Y.nOldTimes() < need || !(twoLevels || ddtBackward(Y.name())) || has(Y.name() + "_0")) continue;
            for (std::size_t i = 0; i < n; ++i)
                if (data[i].name == Y.name()) {
                    data.push_back(toOldTimeFieldData(Y, data[i]));
                    break;
                }
        }
    }
    appendCrankNicolsonMaps(data);
}

void CompressibleSolver::reloadExtraFields(const std::string& t) {
    // T of time t, then he, psi, mu, alpha from it (as at the start of a
    // run); rho read if stored, else from the thermo; K from U.
    fv::volScalarField& T = thermo_->T();
    const auto Tt = makeVolField<scalar>(*ctx_, case_.readField(T.name(), t));
    T.setInternal(Tt.internalToHost());
    T.boundary().assign(Tt.boundaryToHost());
    thermo_->initEnergy();
    thermo_->calculate(false);
    if (case_.hasField("rho", t)) {
        const auto r = makeVolField<scalar>(*ctx_, case_.readField("rho", t));
        rho_->setInternal(r.internalToHost());
        rho_->boundary().assign(r.boundaryToHost());
    } else {
        rhoFromThermo();
    }
    if (K_) updateK();
    // alphat as stored (wall-function values included), else from the model.
    if (alphat_) {
        if (case_.hasField(alphat_->name(), t)) {
            const auto a = makeVolField<scalar>(*ctx_, case_.readField(alphat_->name(), t));
            alphat_->setInternal(a.internalToHost());
            alphat_->boundary().assign(a.boundaryToHost());
            alphatEvaluated_ = true;
        } else {
            updateAlphat();
        }
    }
}

namespace {
// OpenFOAM v2312+ overset mode (field results interpolated at the
// acceptors, GeometricField::correctLocalBoundaryConditions).
bool v2412OversetCtx(const fv::FvContext& ctx) {
    return io::esiSince(2312) && ctx.overset() && !ctx.overset()->solving();
}
// Overset patch faces take the (interpolated) value of their cell.
template <class T>
void oversetPatchCellValues(const fv::volVectorField& U, const T* cells, T* boundary) {
    const fv::FvView v = U.context().view();
    for (label i = 0; i < U.nPatches(); ++i) {
        const auto& pf = U.patchField(i);
        if (pf.size() == 0 || pf.type() != "overset") continue;
        const label start = pf.start();
        parallel_for(
            pf.size(), VELA_LAMBDA(label j) {
                const label f = start + j;
                boundary[f - v.m.nInternalFaces] = cells[v.m.owner[f]];
            });
    }
}
}  // namespace

void CompressibleSolver::updateK() {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const Vec3* uc = U_->internal().data();
    const Vec3* ub = U_->boundary().data();
    scalar* kc = K_->internal().data();
    scalar* kb = K_->boundary().data();
    if (v2412OversetCtx(*ctx_)) {
        // v2412 overset: magSqr(U) and 0.5*... are each interpolated at
        // the acceptors.
        parallel_for(nc, VELA_LAMBDA(label c) { kc[c] = dot(uc[c], uc[c]); });
        ctx_->overset()->interpolate(kc);
        parallel_for(nc, VELA_LAMBDA(label c) { kc[c] = scalar(0.5) * kc[c]; });
        ctx_->overset()->interpolate(kc);
    } else {
        parallel_for(nc, VELA_LAMBDA(label c) { kc[c] = scalar(0.5) * dot(uc[c], uc[c]); });
    }
    parallel_for(nb, VELA_LAMBDA(label b) { kb[b] = scalar(0.5) * dot(ub[b], ub[b]); });
    // OpenFOAM's K = 0.5*magSqr(U) gives constraint patches (symmetry,
    // wedge, ...) their own values: for a scalar, the cell value.
    evaluateConstraintPatches(*K_);
    // Processor values U keeps from its last evaluation (a constraint has
    // changed the cells since) give K's.
    K_->thawGhosts();
    if (U_->ghostsFrozen()) {
        U_->updateGhosts();
        const Vec3* u = U_->internal().data();
        scalar* k = K_->internal().data();
        parallel_for(
            ctx_->nCellsWithGhosts() - nc,
            VELA_LAMBDA(label g) { k[nc + g] = scalar(0.5) * dot(u[nc + g], u[nc + g]); });
        K_->holdProcessorGhostsAsComputed();
    }
}

void CompressibleSolver::relaxField(fv::volScalarField& f, const Array<scalar>& prevC, const Array<scalar>& prevB,
                                    scalar alpha) {
    const label nc = f.context().nCells(), nb = f.context().nBoundaryFaces();
    const scalar* pc = prevC.data();
    const scalar* pb = prevB.data();
    scalar* c = f.internal().data();
    scalar* b = f.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label i) { c[i] = pc[i] + alpha * (c[i] - pc[i]); });
    parallel_for(nb, VELA_LAMBDA(label i) { b[i] = pb[i] + alpha * (b[i] - pb[i]); });
    f.updateGhosts();
    // Jump cyclics keep the blend (v1912, Foundation); v2412 leaves the
    // plain cyclic interpolation without the jump (see jump_cyclic.hpp).
    if (io::v2412Dialect() && !io::foundationDialect()) {
        const std::vector<scalar> jumpValues = fv::saveJumpCyclicValues(f);
        if (!jumpValues.empty()) {
            f.evaluateCoupled();
            fv::restoreJumpCyclicValues(f, jumpValues, true);
        }
    }
}

void CompressibleSolver::storePrevIterRho() {
    storePrevIter();
    pPrevB_ = p_->boundary().clone();
    rhoPrevC_ = rho_->internal().clone();
    rhoPrevB_ = rho_->boundary().clone();
    if (buoyant_ && pt_) {
        ptPrevC_ = pt_->internal().clone();
        ptPrevB_ = pt_->boundary().clone();
    }
}

void CompressibleSolver::storeOldTimesRho() {
    rho0_.advance(rho_->internal(), rho_->boundary());
    K0_.advance(K_->internal(), K_->boundary());
    he0_.advance(thermo_->he().internal(), thermo_->he().boundary());
    p0_.advance(p_->internal(), p_->boundary());
    T0_.advance(thermo_->T().internal(), thermo_->T().boundary());
    psi0_.advance(thermo_->psi().internal(), thermo_->psi().boundary());
    if (buoyant_) pt0_.advance(pt_->internal(), pt_->boundary());
    // (An older level may be held while this one is not: its ghosts are read too.)
    if (dist::active()) U_->updateGhosts();
    U0_.advance(U_->internal(), U_->boundary());
    U00Held_ = U0Held_;
    // The same on every process: the correction then exchanges ghosts.
    U0Held_ = U_->ghostsFrozen();
    if (dist::active()) U0Held_ = parallel::max(U0Held_ ? scalar(1) : scalar(0)) > 0;
    if (meshDynamic()) {
        UfOldOld_ = std::move(UfOld_);
        UfOld_ = Uf_.clone();
        nOldUf_ = std::min(nOldUf_ + 1, 2);
        // OpenFOAM writes rhoUf_0 once rhoUf's old level keeps an old-old
        // one at a store, i.e. from the step after the old-old was first
        // asked for.
        if (rhoUfOldOldAsked_) rhoUfOldWrite_ = true;
    }
    if (hasPhi0_) {
        if (hasPhi00_) {
            phi00_ = std::move(phi0_);
        }
        phi0_ = phi_->values().clone();
    }
    turbulence_->storeOldTimes();
}

// ============================================================== momentum

fv::fvVectorMatrix CompressibleSolver::divDevRhoReff() {
    fv::volVectorField& U = *U_;
    // Reynolds-stress models: the model's rho-weighted stress term.
    if (turbulence_ && turbulence_->modelStress()) {
        // nu = mu/rho of the current thermo (OpenFOAM 13/14: the thermo's
        // density), not the one of the last turbulence correction.
        std::optional<fv::volScalarField> rhoThermo;
        if (foundationStress_) {
            rhoThermo.emplace(scalarTemp(*ctx_, "thermo:rho"));
            thermo_->rho(*rhoThermo);
        }
        turbulence_->refreshViscosity(rhoThermo ? &*rhoThermo : nullptr);
        return turbulence_->divDevReff(U);
    }
    const fv::FvContext& ctx = *ctx_;
    const auto v2412Overset = [&] { return v2412OversetCtx(ctx); };
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    // rho*nuEff with nuEff = nut + mu/rho (laminar Stokes: nut = 0).
    fv::volScalarField muEff = scalarTemp(ctx, "(rho*nuEff)");
    {
        const fv::volScalarField* nut = turbulence_ ? turbulence_->findField("nut") : nullptr;
        const scalar* tc = nut ? nut->internal().data() : nullptr;
        const scalar* tb = nut ? nut->boundary().data() : nullptr;
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* mc = thermo_->mu().internal().data();
        const scalar* mb = thermo_->mu().boundary().data();
        scalar* oc = muEff.internal().data();
        scalar* ob = muEff.boundary().data();
        // OpenFOAM 13: nu = mu/rho of the thermo (its density, not the
        // solver's continuity density), so rho*nuEff = rho*(nut + mu/rhoThermo).
        std::optional<fv::volScalarField> rhoThermo;
        if (foundationStress_) {
            rhoThermo.emplace(scalarTemp(ctx, "thermo:rho"));
            thermo_->rho(*rhoThermo);
        }
        const scalar* hc = rhoThermo ? rhoThermo->internal().data() : rc;
        const scalar* hb = rhoThermo ? rhoThermo->boundary().data() : rb;
        // v2412 laminar generalizedNewtonian: nuEff is the model's nu.
        const fv::volScalarField* gn = turbulence_ ? turbulence_->findField("generalizedNewtonian:nu") : nullptr;
        if (gn) {
            const scalar* gc = gn->internal().data();
            const scalar* gb = gn->boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * gc[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * gb[b]; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * (tc ? tc[c] + mc[c] / hc[c] : mc[c] / hc[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * (tb ? tb[b] + mb[b] / hb[b] : mb[b] / hb[b]); });
        }
        if (gn && v2412Overset()) io::refuse("overset", "a generalizedNewtonian viscosity on a v2412 overset mesh");
        if (v2412Overset()) {
            // v2412 overset: mu/rho, nut + nu and rho*nuEff are each field
            // results interpolated at the acceptors.
            const fv::Overset& ov = *ctx.overset();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = mc[c] / hc[c]; });
            ov.interpolateResult(oc);
            if (tc) {
                parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = tc[c] + oc[c]; });
                ov.interpolateResult(oc);
            }
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * oc[c]; });
            ov.interpolateResult(oc);
            oversetPatchCellValues(U, muEff.internal().data(), ob);
        }
        muEff.updateGhosts();
    }
    const fv::GradScheme gs = schemes_.grad("grad(" + U.name() + ")");
    const auto gradUp = fv::fvc::gradShared(U, gs);
    const fv::volTensorField& gradU = *gradUp;
    fv::volTensorField tau(ctx, "((rho*nuEff)*dev2(T(grad(U))))", Tensor{}, "calculated");
    {
        const scalar* mi = muEff.internal().data();
        const scalar* mb = muEff.boundary().data();
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        // v2412 overset: as IncompressibleMomentumTransport::divDevReff,
        // two more passes on grad(U), one on the stress, whose overset
        // patch value is then its cell value.
        Array<Tensor> gPassed;
        if (v2412Overset()) {
            gPassed = gradU.internal().clone();
            for (int pass = 0; pass < 2; ++pass) ctx.overset()->interpolate(gPassed.data());
            gi = gPassed.data();
        }
        Tensor* ti = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        const bool split = foundationStress_;
        parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = muDev2T(split ? scalar(1) : mi[c], gi[c]); });
        parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = muDev2T(split ? scalar(1) : mb[b], gb[b]); });
        if (v2412Overset()) {
            ctx.overset()->interpolate(ti);
            oversetPatchCellValues(U, ti, tb);
        }
    }
    auto divTau = foundationStress_ ? fv::fvc::div(muEff, tau) : fv::fvc::div(tau);
    if (v2412Overset()) ctx.overset()->interpolate(divTau.internal().data());
    fv::fvVectorMatrix M = -fv::fvm::laplacian(muEff, U, schemes_.viscousLaplacian("(rho*nuEff)", U.name()), gs);
    M.addSource(divTau.internal(), 1);
    return M;
}

std::unique_ptr<fv::fvVectorMatrix> CompressibleSolver::assembleMomentumRho(bool finalIter) {
    refreshMovingWallsCN(false);  // the fvMatrix constructor updates U's coefficients
    fv::volVectorField& U = *U_;
    if (!mrf_->empty()) mrf_->correctBoundaryVelocity(U);
    const fv::FvContext& ctx = *ctx_;
    const fv::DivScheme ds = schemes_.div("div(phi," + U.name() + ")");
    const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + U.name() + ")" : ds.interp.gradName);
    std::unique_ptr<fv::fvVectorMatrix> M;
    {
        const fv::fvc::GradReuse reuse({&U});
        M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*phi_, U, ds, dg));
        if (transient_) {
            // fvm::ddt(rho, U).
            U0_.ensure0(U.internal(), U.boundary());
            rho0_.ensure0(rho_->internal(), rho_->boundary());
            const DdtCoeffs k =
                ddtCoeffs("ddt(rho,U)", &U, {rho_.get(), &U}, U.backwardDdtSeen() || hasAdvectivePatch(U));
            const bool cn = crankNicolson("ddt(rho,U)");
            if (k.backward || cn) {
                U0_.ensure00();
                rho0_.ensure00();
            }
            const FvMeshView m = ctx.mesh().view();
            const scalar* r = rho_->internal().data();
            const scalar* r0 = rho0_.c0.data();
            const scalar* r00 = k.backward ? rho0_.c00.data() : r0;
            const Vec3* u0 = U0_.c0.data();
            const Vec3* u00 = k.backward ? U0_.c00.data() : u0;
            scalar* D = M->ldu().diag().data();
            Vec3* S = M->source().data();
            const bool bw = k.backward;
            const bool mvU = meshMoving();
            // Crank-Nicolson: D = rDtCoef*rho*V, S = (rDtCoef*rho0*U0 + oc*ddt0)*V.
            CnStep st;
            const Vec3* d0 = nullptr;
            if (cn) {
                CnDdt0<Vec3>& z = cnVector("ddt0(rho,U)", 0);
                st = cnStep("ddt(rho,U)", z);
                if (st.evaluate)
                    cnAdvance(z.c, ctx.nCells(), st.rDtCoef0, st.oc, r0, u0, rho0_.c00.data(), U0_.c00.data(), st.V0,
                              st.V00);
                d0 = z.c.data();
            }
            parallel_for(
                ctx.nCells(), VELA_LAMBDA(label c) {
                    const scalar V = m.V[c];
                    if (d0) {
                        D[c] += st.rDtCoef * r[c] * V;
                        S[c] += (st.rDtCoef * r0[c] * u0[c] + st.oc * d0[c]) * (st.V0 ? st.V0[c] : V);
                    } else if (bw && mvU) {
                        // Moving mesh: each old level fills its own volume.
                        D[c] += (k.c * k.cell(c)) * r[c] * V;
                        S[c] += k.cell(c) * (k.c0 * r0[c] * u0[c] * m.V0[c] - k.c00 * r00[c] * u00[c] * m.V00[c]);
                    } else if (bw) {
                        D[c] += (k.c * k.cell(c)) * r[c] * V;
                        S[c] += k.cell(c) * V * (k.c0 * r0[c] * u0[c] - k.c00 * r00[c] * u00[c]);
                    } else {
                        // Moving mesh: the old momentum fills the old volume.
                        D[c] += k.cell(c) * r[c] * V;
                        S[c] += k.cell(c) * r0[c] * u0[c] * m.V0[c];
                    }
                });
        }
        *M += divDevRhoReff();
    }
    if (!mrf_->empty()) mrf_->addCoriolis(*rho_, *M);  // + MRF.DDt(rho, U)
    addMomentumSource(*M);
    fvOptions_->addSup(*M);  // == fvOptions(rho, U)
    const double alpha =
        momentumRelax_ ? fv::relaxFactor(case_.fvSolution(), "equations", U.name(), transient_ && finalIter) : 0;
    if (alpha > 0) M->relax(static_cast<scalar>(alpha));
    addMomentumResistance(*M);
    fvOptions_->constrain(*M);
    return M;
}

// ============================================================== energy

bool CompressibleSolver::algorithmSwitch(const std::string& key) const {
    return algorithmDict().getOrDefault<bool>(key, false);
}

void CompressibleSolver::solveEnergy(bool finalIter) {
    // OpenFOAM 13 isothermalFluid: thermophysicalPredictor only corrects the
    // thermo (no energy equation).
    if (io::foundationIsothermal()) {
        thermo_->correct();
        if (keepsThermoCp()) thermo_->Cp(thermoCpCells_, thermoCpBoundary_);
        return;
    }
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    const FvMeshView m = ctx.mesh().view();
    if (baffles_) baffles_->update(alphat_.get(), keepsThermoCp() ? &thermoCpBoundary_ : nullptr);
    if (baffleRegion_)
        baffleRegion_->evolve(alphat_.get(), time_->deltaT(), time_->timeIndex(),
                              std::max(1, case_.control().writePrecision));
    // (fireFoam, reactingFoam: radiation corrected before the energy
    // equation; the coupled wall conditions updated with the equation see
    // its new qr.)
    if (radiation_ && radiationBeforeEnergy_) radiation_->correct(time_->timeIndex(), transient_ && finalIter);
    // OpenFOAM 13 builds the energy equation's left side first: its
    // fvm::ddt updates the energy conditions, which evaluate the (coupled)
    // temperature conditions; the radiation fvModel's source, which solves G
    // with those wall temperatures, comes after.
    if (beforeEnergy_) beforeEnergy_();
    thermo_->updateEnergyBoundaries();
    const bool nonUnityLewis = energyDiffusion_ && ((alphat_ && Sct_ > 0) || temperatureHeatFlux_);
    const Array<scalar> lapKappaEffT = nonUnityLewis ? nonUnityLewisLaplacianT() : Array<scalar>();
    if (radiation_ && radiationInEnergy_) {
        if (io::foundationDialect()) updateSemiImplicitQdot();
        radiation_->correct(time_->timeIndex(), transient_ && finalIter);
    }
    fv::volScalarField& he = thermo_->he();
    const std::string hn = he.name();
    const bool isE = hn == "e";
    const fv::DivScheme ds = heConvectionWeights_  ? fv::DivScheme{}
                             : heConvectionScheme_ ? *heConvectionScheme_
                                                   : schemes_.div("div(phi," + hn + ")");
    const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + hn + ")" : ds.interp.gradName);
    fv::fvScalarMatrix E = heConvectionWeights_ ? fv::fvm::div(*phi_, he, *heConvectionWeights_, ds.bounded)
                                                : fv::fvm::div(*phi_, he, ds, dg);

    const auto explicitConvection = [&](const fv::surfaceScalarField& flux, const fv::volScalarField& f,
                                        const std::string& scheme) {
        const fv::DivScheme s = schemes_.div(scheme);
        const fv::GradScheme g =
            schemes_.grad(s.interp.gradName.empty() ? "grad(" + f.name() + ")" : s.interp.gradName);
        return fv::fvc::div(flux, f, s, g);
    };

    // OpenFOAM 13's fluid (steady too): + fvc::div(phi, K) of the stored K,
    // + fvc::div(phi, p/rho) (e) or - dpdt (h).
    if (transient_ || frozenFlow_ || foundationPressureWork_) {
        if (transient_) {
            // fvm::ddt(rho, he)
            he0_.ensure0(he.internal(), he.boundary());
            rho0_.ensure0(rho_->internal(), rho_->boundary());
            K0_.ensure0(K_->internal(), K_->boundary());
            const std::string hTerm = "ddt(rho," + hn + ")";
            const DdtCoeffs k = ddtCoeffs(hTerm, &he, {rho_.get(), &he});
            const bool cn = crankNicolson(hTerm);
            if (k.backward || cn) {
                he0_.ensure00();
                rho0_.ensure00();
            }
            const bool bw = k.backward;
            const bool mvE = meshMoving();
            const scalar* r = rho_->internal().data();
            const scalar* r0 = rho0_.c0.data();
            const scalar* r00 = bw ? rho0_.c00.data() : r0;
            {
                const scalar* h0 = he0_.c0.data();
                const scalar* h00 = bw ? he0_.c00.data() : h0;
                scalar* D = E.ldu().diag().data();
                scalar* S = E.source().data();
                CnStep st;
                const scalar* d0 = nullptr;
                if (cn) {
                    CnDdt0<scalar>& z = cnScalar("ddt0(rho," + hn + ")", 0);
                    st = cnStep(hTerm, z);
                    if (st.evaluate)
                        cnAdvance(z.c, nc, st.rDtCoef0, st.oc, r0, h0, rho0_.c00.data(), he0_.c00.data(), st.V0,
                                  st.V00);
                    d0 = z.c.data();
                }
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar V = m.V[c];
                        if (d0) {
                            D[c] += st.rDtCoef * r[c] * V;
                            S[c] += (st.rDtCoef * r0[c] * h0[c] + st.oc * d0[c]) * (st.V0 ? st.V0[c] : V);
                        } else if (bw && mvE) {
                            D[c] += (k.c * k.cell(c)) * r[c] * V;
                            S[c] += k.cell(c) * (k.c0 * r0[c] * h0[c] * m.V0[c] - k.c00 * r00[c] * h00[c] * m.V00[c]);
                        } else if (bw) {
                            D[c] += (k.c * k.cell(c)) * r[c] * V;
                            S[c] += k.cell(c) * V * (k.c0 * r0[c] * h0[c] - k.c00 * r00[c] * h00[c]);
                        } else {
                            D[c] += k.cell(c) * r[c] * V;
                            S[c] += k.cell(c) * r0[c] * h0[c] * m.V0[c];
                        }
                    });
            }
            // + fvc::ddt(rho, K)
            {
                const DdtCoeffs kK = ddtCoeffs("ddt(rho,K)", K_.get(), {rho_.get(), K_.get()});
                const bool bwK = kK.backward;
                const bool cnK = crankNicolson("ddt(rho,K)");
                if (bwK) {
                    rho0_.ensure00();
                    K0_.ensure00();
                }
                const scalar* rr00 = bwK ? rho0_.c00.data() : r0;
                Array<scalar> ddtK(nc);
                scalar* o = ddtK.data();
                const scalar* K = K_->internal().data();
                const scalar* K0 = K0_.c0.data();
                CnStep st;
                const scalar* d0 = nullptr;
                if (cnK) {
                    // fvc form: the old-old levels are first needed (and
                    // created) when ddt0 is first advanced.
                    CnDdt0<scalar>& z = cnScalar("ddt0(rho,K)", 0);
                    st = cnStep("ddt(rho,K)", z);
                    if (st.evaluate) {
                        rho0_.ensure00();
                        K0_.ensure00();
                        cnAdvance(z.c, nc, st.rDtCoef0, st.oc, r0, K0, rho0_.c00.data(), K0_.c00.data(), st.V0, st.V00);
                    }
                    d0 = z.c.data();
                }
                const scalar* K00 = bwK ? K0_.c00.data() : K0;
                const bool moving = meshMoving();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        if (d0 && st.V0)  // moving: (rDtCoef (V rho K - V0 rho0 K0) - V00 oc ddt0)/V
                            o[c] = (st.rDtCoef * (m.V[c] * r[c] * K[c] - st.V0[c] * r0[c] * K0[c]) -
                                    st.V00[c] * (st.oc * d0[c])) /
                                   m.V[c];
                        else if (d0)
                            o[c] = st.rDtCoef * (r[c] * K[c] - r0[c] * K0[c]) - st.oc * d0[c];
                        else if (moving && bwK)
                            o[c] = kK.cell(c) * (kK.c * r[c] * K[c] - (kK.c0 * r0[c] * K0[c] * m.V0[c] -
                                                                       kK.c00 * rr00[c] * K00[c] * m.V00[c]) /
                                                                          m.V[c]);
                        else if (moving)
                            o[c] = kK.cell(c) * (r[c] * K[c] - r0[c] * K0[c] * m.V0[c] / m.V[c]);
                        else
                            o[c] = bwK ? kK.cell(c) *
                                             (kK.c * r[c] * K[c] - kK.c0 * r0[c] * K0[c] + kK.c00 * rr00[c] * K00[c])
                                       : kK.cell(c) * (r[c] * K[c] - r0[c] * K0[c]);
                    });
                E.addSource(ddtK, -1);
            }
        }
        // + fvc::div(phi, K)
        {
            const fv::volScalarField divK = explicitConvection(*phi_, *K_, "div(phi,K)");
            E.addSource(divK.internal(), -1);
        }
        // OpenFOAM 13 fluid: p/rho (cells and patches) for the pressure work.
        const auto pOverRho = [&] {
            fv::volScalarField pByRho = scalarTemp(ctx, "(p|rho)");
            {
                const scalar* pc = pt_->internal().data();
                const scalar* pb = pt_->boundary().data();
                const scalar* rc = rho_->internal().data();
                const scalar* rb = rho_->boundary().data();
                scalar* oc = pByRho.internal().data();
                scalar* ob = pByRho.boundary().data();
                parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = pc[c] / rc[c]; });
                parallel_for(
                    static_cast<label>(pByRho.boundary().size()),
                    VELA_LAMBDA(label b) { ob[b] = rb[b] != 0 ? pb[b] / rb[b] : scalar(0); });
                pByRho.updateGhosts();
            }
            return pByRho;
        };
        if (isE && foundationPressureWork_) {
            // OpenFOAM 13 fluid: + fvc::div(phi, p/rho) with the
            // div(phi,(p|rho)) scheme (v1912: div(phi/rho_f, p)).
            // With species: mvConvection->fvcDiv(phi, p/rho), the scheme
            // (and limiters) the species and the energy share.
            const fv::volScalarField pByRho = pOverRho();
            if (heConvectionWeights_) {
                const fv::volScalarField divp = fv::fvc::div(*phi_, pByRho, *heConvectionWeights_);
                E.addSource(divp.internal(), -1);
            } else {
                const fv::volScalarField divp = explicitConvection(*phi_, pByRho, "div(phi,(p|rho))");
                E.addSource(divp.internal(), -1);
            }
        } else if (isE) {
            // + fvc::div(phi/interpolate(rho), p, "div(phiv,p)")
            const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
            fv::surfaceScalarField phiv(ctx, "phiv", scalar(0));
            {
                const fv::FvView v = ctx.view();
                const scalar* ph = phi_->values().data();
                const scalar* rf = rhof.values().data();
                scalar* o = phiv.values().data();
                parallel_for(
                    ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? ph[f] / rf[f] : scalar(0); });
                // fvc::absolute(phiv, U) on a moving mesh.
                if (meshMoving()) {
                    const scalar* mp = ddtMeshPhi().data();  // fvc::meshPhi(U)
                    parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] += mp[f]; });
                }
            }
            const fv::volScalarField divp = explicitConvection(phiv, *pt_, "div(phiv,p)");
            E.addSource(divp.internal(), -1);
        } else {
            // - dpdt (zero in a steady run)
            if (dpdt_ && transient_) E.addSource(dpdt_->internal(), 1);
        }
        if (foundationPressureWork_ && meshMoving()) {
            const fv::volScalarField divp = meshPressureWork13();
            E.addSource(divp.internal(), -1);
        }
    } else {
        // Steady: + fvc::div(phi, Ekp) (e) or + fvc::div(phi, K) (h), with
        // K = 0.5|U|^2 and Ekp = K + p/rho.
        fv::volScalarField f = scalarTemp(ctx, isE ? "Ekp" : "K");
        {
            const Vec3* uc = U_->internal().data();
            const Vec3* ub = U_->boundary().data();
            const scalar* pc = pt_->internal().data();
            const scalar* pb = pt_->boundary().data();
            const scalar* rc = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            scalar* oc = f.internal().data();
            scalar* ob = f.boundary().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar K = scalar(0.5) * dot(uc[c], uc[c]);
                    oc[c] = isE ? K + pc[c] / rc[c] : K;
                });
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    const scalar K = scalar(0.5) * dot(ub[b], ub[b]);
                    ob[b] = isE ? K + pb[b] / rb[b] : K;
                });
        }
        if (v2412OversetCtx(ctx)) {
            // v2412 overset: magSqr(U), 0.5*() (and p/rho and the sum) are
            // each interpolated at the acceptors.
            const fv::Overset& ov = *ctx.overset();
            const Vec3* uc = U_->internal().data();
            const scalar* pc = pt_->internal().data();
            const scalar* rc = rho_->internal().data();
            scalar* oc = f.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = dot(uc[c], uc[c]); });
            ov.interpolateResult(oc);
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = scalar(0.5) * oc[c]; });
            ov.interpolateResult(oc);
            if (isE) {
                Array<scalar> q(nc);
                scalar* qp = q.data();
                parallel_for(nc, VELA_LAMBDA(label c) { qp[c] = pc[c] / rc[c]; });
                ov.interpolateResult(qp);
                parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = oc[c] + qp[c]; });
                ov.interpolateResult(oc);
            }
        }
        const fv::volScalarField divf = explicitConvection(*phi_, f, isE ? "div(phi,Ekp)" : "div(phi,K)");
        E.addSource(divf.internal(), -1);
    }
    // - fvm::laplacian(alphaEff, he); laminar alphaEff = thermo.alphahe(),
    // RAS thermo.alphaEff(alphat). OpenFOAM 13's eddyDiffusivity, Fourier and
    // nonUnityLewisEddyDiffusivity have their own heat flux.
    if (nonUnityLewis) {
        addNonUnityLewisHeatFlux(E, lapKappaEffT);
    } else if (energyDiffusion_) {
        fv::volScalarField alphaEff = alphat_ ? thermo_->alphaEff(*alphat_) : thermo_->alphahe();
        // v2412 overset: alpha + alphat is a field result, interpolated at
        // the acceptors.
        if (alphat_ && v2412OversetCtx(ctx)) ctx.overset()->interpolate(alphaEff.internal().data());
        E -= fv::fvm::laplacian(alphaEff, he, schemes_.laplacian("laplacian(" + alphaEff.name() + "," + hn + ")"),
                                schemes_.grad("grad(" + hn + ")"));
    }
    addEnergySource(E);
    if (radiation_) radiation_->addSh(E);  // == radiation->Sh(thermo, he)
    fvOptions_->addSup(E);                 // == fvOptions(rho, he)
    // rhoSimpleFoam, rhoPimpleFoam, sonicFoam and reactingFoam (with
    // rhoReactingFoam and rhoReactingBuoyantFoam, which share its EEqn) with
    // MRF zones: EEqn += fvc::div(MRF.phi(), p), the pressure work of the
    // frame flux. ESI added it in v2406; v1912-v2312, OpenFOAM 13/14 and the
    // fireFoam and parcel solvers (their own EEqn) have no such term.
    const bool reactingFoamEEqn = (dynamic_cast<const ReactingSolver*>(this) &&
                                   !dynamic_cast<const FireSolver*>(this) &&
                                   !dynamic_cast<const ReactingParcelSolver*>(this)) ||
                                  dynamic_cast<const RhoReactingBuoyantSolver*>(this);
    if (!mrf_->empty() && io::esiSince(2406) &&
        (dynamic_cast<const RhoSimpleSolver*>(this) || dynamic_cast<const RhoPimpleSolver*>(this) ||
         dynamic_cast<const SonicSolver*>(this) || reactingFoamEEqn)) {
        fv::surfaceScalarField phiMRF(ctx, "phiMRF", scalar(0));
        mrf_->makeAbsolute(phiMRF);
        const fv::volScalarField divp = explicitConvection(phiMRF, *pt_, "div(phiMRF,p)");
        E.addSource(divp.internal(), -1);
    }
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", hn, transient_ && finalIter);
    if (alpha > 0) E.relax(static_cast<scalar>(alpha));
    fvOptions_->constrain(E);
    profileMark("energy assembly");
    (void)nb;
    if (energySink_) {
        // Solved with the other regions' energies (finishEnergy follows).
        energySink_(std::move(E));
        return;
    }
    logSolve(E.solve(linearSolver(transient_ && finalIter ? hn + "Final" : hn)));
    finishEnergy(finalIter);
}

void CompressibleSolver::finishEnergy(bool finalIter) {
    fvOptions_->correct(thermo_->he());
    thermo_->correct();
    if (keepsThermoCp()) thermo_->Cp(thermoCpCells_, thermoCpBoundary_);
    if (radiation_ && !radiationBeforeEnergy_ && !radiationInEnergy_)
        radiation_->correct(time_->timeIndex(), transient_ && finalIter);
    profileMark("energy solve");
}

// ============================================================== continuity

const scalar* CompressibleSolver::flowMassSource() {
    const label nc = ctx_->nCells();
    if (flowMass_.size() != nc) flowMass_ = Array<scalar>(nc);
    scalar* z = flowMass_.data();
    parallel_for(nc, VELA_LAMBDA(label c) { z[c] = 0; });
    return fvOptions_->addMassSource(z) ? z : nullptr;
}

void CompressibleSolver::solveContinuity() {
    if (flowMassSources_) continuitySource_ = flowMassSource();
    // OpenFOAM's rhoEqn.solve() looks up solvers/rho(Final) and its diagonal
    // solver ignores the controls: they count as read.
    if (const io::Dictionary* sv = case_.fvSolution().findDict("solvers"))
        for (const char* n : {"rho", "rhoFinal"})
            if (const io::Entry* e = sv->findEntry(n); e && e->isDict())
                for (const io::Entry* x : e->dict().entries()) x->markUsed();
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const FvMeshView m = ctx.mesh().view();
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    const DdtCoeffs k = ddtCoeffs("ddt(rho)", rho_.get(), {rho_.get()});
    const bool cn = crankNicolson("ddt(rho)");
    if (k.backward || cn) rho0_.ensure00();
    const bool bw = k.backward;
    const fv::volScalarField divPhi = fv::fvc::div(*phi_);
    const scalar* dp = divPhi.internal().data();
    const scalar* r0 = rho0_.c0.data();
    const scalar* r00 = bw ? rho0_.c00.data() : r0;
    scalar* r = rho_->internal().data();
    const scalar* cs = continuitySource_;
    const scalar* csp = continuitySuSp_;
    // == fvOptions(rho): its diagonal and source.
    std::unique_ptr<fv::fvScalarMatrix> optM;
    if (continuityRhoOptions_) {
        optM = std::make_unique<fv::fvScalarMatrix>(*rho_);
        if (!fvOptions_->addSupNamed(*optM, rho_->name())) optM.reset();
    }
    const scalar* od = optM ? optM->ldu().diag().data() : nullptr;
    const scalar* os = optM ? optM->source().data() : nullptr;
    const bool semi13 = continuitySemi13_;
    const bool mvR = meshMoving();
    CnStep st;
    const scalar* d0 = nullptr;
    if (cn) {
        CnDdt0<scalar>& z = cnScalar("ddt0(rho)", 0);
        st = cnStep("ddt(rho)", z);
        if (st.evaluate)
            cnAdvance<scalar>(z.c, nc, st.rDtCoef0, st.oc, nullptr, r0, nullptr, rho0_.c00.data(), st.V0, st.V00);
        d0 = z.c.data();
    }
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            scalar D, S;
            if (d0) {
                D = st.rDtCoef * V;
                S = (st.rDtCoef * r0[c] + st.oc * d0[c]) * (st.V0 ? st.V0[c] : V);
            } else if (bw && mvR) {
                D = (k.c * k.cell(c)) * V;
                S = k.cell(c) * (k.c0 * r0[c] * m.V0[c] - k.c00 * r00[c] * m.V00[c]);
            } else if (bw) {
                D = (k.c * k.cell(c)) * V;
                S = k.cell(c) * V * (k.c0 * r0[c] - k.c00 * r00[c]);
            } else {
                D = k.cell(c) * V;
                S = k.cell(c) * r0[c] * m.V0[c];
            }
            S -= V * dp[c];
            // == SuSp(sp, rho) (moved over: diag -= V max(sp, 0), source
            // += V min(sp, 0) rho) or the explicit source.
            if (csp && semi13) {
                const scalar sc = csp[c];
                if (sc < 0) {
                    D -= V * (sc / r[c]);
                } else {
                    S += V * sc;
                }
            } else if (csp) {
                const scalar sp = csp[c] / r[c];
                D -= V * (sp > 0 ? sp : scalar(0));
                S -= -(V * (sp < 0 ? sp : scalar(0))) * r[c];
            }
            if (cs) S += cs[c];
            if (od) {
                D += od[c];
                S += os[c];
            }
            r[c] = S / D;
        });
    // fvMatrix::solve evaluates the boundary conditions: constraint
    // patches (symmetry, wedge, ...) take the new cell values, calculated
    // patches keep theirs.
    evaluateConstraintPatches(*rho_);
    linalg::SolverPerformance perf;
    perf.solverName = "diagonal";
    perf.fieldName = rho_->name();
    perf.converged = true;
    logSolve({perf});
}

// ============================================================== pressure

bool CompressibleSolver::adjustMassFlux(fv::surfaceScalarField& phiHbyA) {
    // OpenFOAM adjustPhi: scale the adjustable outflow so that the boundary
    // mass flux balances when p has no fixed level.
    if (!p_->needReference()) return false;
    const fv::FvView v = ctx_->view();
    const scalar* ph = phiHbyA.values().data();
    scalar massIn = 0, fixedOut = 0, adjOut = 0;
    for (label i = 0; i < U_->nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U_->patchField(i);
        if (pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        const label s0 = pf.start();
        const scalar in =
            parallel_sum<scalar>(pf.size(), VELA_LAMBDA(label k) { return ph[s0 + k] < 0 ? -ph[s0 + k] : scalar(0); });
        const scalar out =
            parallel_sum<scalar>(pf.size(), VELA_LAMBDA(label k) { return ph[s0 + k] > 0 ? ph[s0 + k] : scalar(0); });
        massIn += in;
        const bool fixed = pf.fixesValue() && pf.type() != "inletOutlet";
        (fixed ? fixedOut : adjOut) += out;
    }
    const double totalFlux = kVSmall + parallel::sum(parallel_sum<scalar>(
                                           ctx_->nFaces(), VELA_LAMBDA(label f) { return v.active(f) * absS(ph[f]); }));
    scalar sums[3] = {massIn, fixedOut, adjOut};
    parallel::sum(sums, 3);
    massIn = sums[0];
    fixedOut = sums[1];
    adjOut = sums[2];
    scalar massCorr = 1;
    const scalar magAdj = absS(adjOut);
    if (magAdj > kVSmall && magAdj / totalFlux > kSmall) {
        massCorr = (massIn - fixedOut) / adjOut;
    } else if (absS(fixedOut - massIn) / totalFlux > 1e-8) {
        throw std::runtime_error(
            "Continuity error cannot be removed by adjusting the outflow.\nPlease check the velocity boundary "
            "conditions and/or run potentialFoam to initialise the outflow.\nTotal flux: " +
            fmt("%g", totalFlux) + ", specified mass inflow: " + fmt("%g", massIn) +
            ", specified mass outflow: " + fmt("%g", fixedOut) + ", adjustable mass outflow: " + fmt("%g", adjOut));
    }
    scalar* pw = phiHbyA.values().data();
    for (label i = 0; i < U_->nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U_->patchField(i);
        if (pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
        const bool fixed = pf.fixesValue() && pf.type() != "inletOutlet";
        if (fixed) continue;
        const label s0 = pf.start();
        parallel_for(
            pf.size(), VELA_LAMBDA(label k) {
                if (pw[s0 + k] > 0) pw[s0 + k] *= massCorr;
            });
    }
    return true;
}

bool CompressibleSolver::limitPressure(bool* clipped) {
    if (clipped) *clipped = false;
    if (!limitMaxP_ && !limitMinP_) return false;
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    scalar* pc = pt_->internal().data();
    scalar* pb = pt_->boundary().data();
    const fv::FvView v = ctx_->view();
    if (limitMaxP_) {
        const scalar mc = parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return pc[c]; }, -kGreat);
        const scalar mb = parallel_max<scalar>(
            nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? pb[b] : -kGreat; }, -kGreat);
        const scalar pMax = parallel::max(maxS(mc, mb));
        if (pMax > pMax_) {
            log_ << (io::foundationCompressibleForms() ? "limitPressure: max " : "pressureControl: p max ") << num(pMax)
                 << "\n";
            if (clipped) *clipped = true;
            const scalar lim = pMax_;
            parallel_for(nc, VELA_LAMBDA(label c) { pc[c] = minS(pc[c], lim); });
            parallel_for(nb, VELA_LAMBDA(label b) { pb[b] = minS(pb[b], lim); });
        }
    }
    if (limitMinP_) {
        const scalar mc = -parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -pc[c]; }, -kGreat);
        const scalar mb = -parallel_max<scalar>(
            nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? -pb[b] : -kGreat; }, -kGreat);
        const scalar pMin = parallel::min(minS(mc, mb));
        if (pMin < pMin_) {
            log_ << (io::foundationCompressibleForms() ? "limitPressure: min " : "pressureControl: p min ") << num(pMin)
                 << "\n";
            if (clipped) *clipped = true;
            const scalar lim = pMin_;
            parallel_for(nc, VELA_LAMBDA(label c) { pc[c] = maxS(pc[c], lim); });
            parallel_for(nb, VELA_LAMBDA(label b) { pb[b] = maxS(pb[b], lim); });
        }
    }
    pt_->updateGhosts();
    return true;
}

void CompressibleSolver::correctPressureRho(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& oIn) {
    PressureCorrectorOptions o = oIn;
    if (flowMassSources_ && !o.Smass) o.Smass = flowMassSource();
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const bool simpleRho = o.simpleRho || foundationSimpleRho();
    const bool transonic = transonic_;

    // rhoSimpleFoam pcEqn.H and rhoPimpleFoam (unless SIMPLErho) start
    // from the thermodynamic density.
    // OpenFOAM 13 isothermalFluid::correctPressure starts from the relaxed
    // thermodynamic density whatever simpleRho says.
    const auto relaxRho = [&]() {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), relaxFinal(o));
        if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
            relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
    };
    // (On moving meshes too: OpenFOAM 13 has one corrector, with
    // makeRelative and correctRhoUf.)
    const bool foundationCorrector = transient_ && foundationPressureWork_ && !legacyPressure_;
    // OpenFOAM 13 runs a steady case through the same corrector, so it
    // starts from the relaxed thermodynamic density there too.
    const bool foundationSteady =
        (!transient_ && o.foundationSteady) ||
        (!transient_ && foundationPressureWork_ && !legacyPressure_ && !o.simpleParcel && !o.sprayP);
    if (foundationCorrector || foundationSteady) {
        rhoFromThermo();
        relaxRho();
    } else if ((!transient_ && o.consistent) || (transient_ && !simpleRho)) {
        rhoFromThermo();
    }
    // sprayFoam: rho = max(min(thermo.rho(), rhoMax), rhoMin), rho.relax().
    const auto sprayRho = [&]() {
        scalar* rc = rho_->internal().data();
        scalar* rb = rho_->boundary().data();
        const scalar lo = rhoMin_, hi = rhoMax_;
        parallel_for(nc, VELA_LAMBDA(label c) { rc[c] = minS(maxS(rc[c], lo), hi); });
        parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = minS(maxS(rb[b], lo), hi); });
        rho_->updateGhosts();
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), relaxFinal(o));
        if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
            relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
    };
    if (o.sprayP) sprayRho();
    const fv::volScalarField& psi = thermo_->psi();

    // psip0 = psi*p before the pressure solution (transient).
    fv::volScalarField psip0 = scalarTemp(ctx, "psip0");
    if (transient_ || o.simpleParcel) product(psip0, psi, p);
    if (thermo_->ubMixture()) {
        ubP0c_ = p.internal().clone();
        ubP0b_ = p.boundary().clone();
    }

    // rAU = 1/A, extrapolated to the boundary.
    fv::volScalarField rAU(ctx, "(1|A(U))", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // SIMPLEC: rAtU = 1/(1/rAU - H1).
    std::unique_ptr<fv::volScalarField> rAtU;
    if (o.consistent) {
        rAtU = std::make_unique<fv::volScalarField>(ctx, "rAtU", scalar(0), "zeroGradient");
        const Array<scalar> H1 = UEqn.H1();
        const scalar* h1 = H1.data();
        const scalar* r = rAU.internal().data();
        scalar* rt = rAtU->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { rt[c] = scalar(1) / (scalar(1) / r[c] - h1[c]); });
        rAtU->correctBoundaryConditions();
    }

    // HbyA = constrainHbyA(rAU*H, U, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
        HbyA.correctBoundaryConditions();
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }

    // rhorAUf = interpolate(rho*rAU).
    fv::volScalarField rhorAU = scalarTemp(ctx, "(rho*(1|A(U)))");
    product(rhorAU, *rho_, rAU);
    fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhorAU);
    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);

    // phiHbyA = interpolate(rho)*flux(HbyA) (+ rhorAUf*ddtCorr(rho, U, phi));
    // reactingFoam's form: flux(rho*HbyA).
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    if (legacyPressure_) {
        fv::volVectorField rhoHbyA(ctx, "(rho*HbyA)", Vec3{}, "calculated");
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const Vec3* hc = HbyA.internal().data();
        const Vec3* hb = HbyA.boundary().data();
        Vec3* oc = rhoHbyA.internal().data();
        Vec3* ob = rhoHbyA.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * hc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * hb[b]; });
        rhoHbyA.updateGhosts();
        const fv::surfaceScalarField fl = fv::fvc::flux(rhoHbyA);
        const scalar* a = fl.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? a[f] : scalar(0); });
    } else {
        const fv::surfaceScalarField fluxH = fv::fvc::flux(HbyA);
        const scalar* fh = fluxH.values().data();
        const scalar* rf = rhof.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? rf[f] * fh[f] : scalar(0); });
    }
    if (transient_) addRhoDdtCorr(rhorAUf, phiHbyA);
    // SIMPLEC face coefficient rho*rAtU.
    std::unique_ptr<fv::volScalarField> rhorAtU;
    if (o.consistent) {
        rhorAtU = std::make_unique<fv::volScalarField>(scalarTemp(ctx, "rhorAtU"));
        product(*rhorAtU, *rho_, *rAtU);
    }
    const scalar* gammaB = o.consistent ? rhorAtU->boundary().data() : rhorAUf.values().data() + mv.nInternalFaces;
    // OpenFOAM 13 sets the fixedFluxPressure gradients from the ABSOLUTE
    // phiHbyA (MRF-relative only), before fvc::makeRelative; v1912 and
    // v2412 make the flux relative to the mesh first. (They differ on
    // moving fixedFluxPressure walls.)
    const bool constrainAbsolute = foundationCorrector && meshMoving();
    // reactingFoam pEqn.H/pcEqn.H: transonic never calls constrainPressure;
    // consistent calls it after the correction of phiHbyA.
    const bool legacyTransonic = transonic && legacyPressure_;
    const bool constrainNow = !(legacyPressure_ && (transonic || o.consistent));
    if (constrainAbsolute) {
        if (!mrf_->empty()) mrf_->makeRelative(rhof, phiHbyA);
        constrainPressureRho(p, phiHbyA, gammaB);
    }
    // fvc::makeRelative(phiHbyA, rho, U).
    if (meshMoving()) makeFluxRelative(phiHbyA);
    if (!constrainAbsolute) {
        // MRF.makeRelative(interpolate(rho), phiHbyA).
        if (!mrf_->empty()) mrf_->makeRelative(rhof, phiHbyA);
        // constrainPressure: fixedFluxPressure gradient from the mass flux.
        if (constrainNow) constrainPressureRho(p, phiHbyA, gammaB);
    }

    // SIMPLEC flux and HbyA corrections:
    //   interpolate(rho*(rAtU - rAU))*snGrad(p)*magSf, HbyA -= (rAU - rAtU)*grad(p).
    const auto consistentCorrection = [&](fv::surfaceScalarField& out) {
        fv::volScalarField dr = scalarTemp(ctx, "(rho*(rAtU-(1|A(U))))");
        {
            const scalar* rc = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            const scalar* tc = rAtU->internal().data();
            const scalar* tb = rAtU->boundary().data();
            const scalar* ac = rAU.internal().data();
            const scalar* ab = rAU.boundary().data();
            scalar* oc = dr.internal().data();
            scalar* ob = dr.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * (tc[c] - ac[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * (tb[b] - ab[b]); });
        }
        const fv::surfaceScalarField drf = fv::fvc::interpolate(dr);
        const auto sg = fv::fvc::snGrad(p, schemes_.snGrad("snGrad(" + pName + ")"), gradP);
        const scalar* a = drf.values().data();
        const scalar* s = sg.values().data();
        scalar* w = out.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { w[f] = v.active(f) > 0 ? a[f] * s[f] * mv.magSf[f] : scalar(0); });
        // HbyA -= (rAU - rAtU)*grad(p)
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const scalar* ri = rAU.internal().data();
        const scalar* ti = rAtU->internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] -= (ri[c] - ti[c]) * g[c]; });
    };

    bool closedVolume = false;
    std::unique_ptr<fv::surfaceScalarField> phid;
    if (legacyTransonic) {
        // reactingFoam / sprayFoam / coalChemistryFoam (v1912):
        // phid = interpolate(psi)*(flux(HbyA) + rhorAUf*ddtCorr(rho, U, phi)
        // /interpolate(rho)); the pressure equation has no fvc::div(phiHbyA)
        // and phi == pEqn.flux().
        const fv::surfaceScalarField psif = fv::fvc::interpolate(psi);
        const fv::surfaceScalarField fluxH = fv::fvc::flux(HbyA);
        fv::surfaceScalarField corr(ctx, "ddtCorr", scalar(0));
        if (transient_) addRhoDdtCorr(rhorAUf, corr);
        phid = std::make_unique<fv::surfaceScalarField>(ctx, "phid", scalar(0));
        const scalar* sf = psif.values().data();
        const scalar* rf = rhof.values().data();
        const scalar* fh = fluxH.values().data();
        const scalar* cr = corr.values().data();
        scalar* pd = phid->values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                ph[f] = 0;
                if (v.active(f) <= 0) return;
                pd[f] = sf[f] * (fh[f] + cr[f] / rf[f]);
            });
        // MRF.makeRelative(interpolate(psi), phid).
        if (!mrf_->empty()) mrf_->makeRelative(psif, *phid);
        // pcEqn.H: + fvc::div(phic), phi == phic + pEqn.flux().
        if (o.consistent) consistentCorrection(phiHbyA);
    } else if (transonic) {
        // phid = (interpolate(psi)/interpolate(rho))*phiHbyA
        const fv::surfaceScalarField psif = fv::fvc::interpolate(psi);
        phid = std::make_unique<fv::surfaceScalarField>(ctx, "phid", scalar(0));
        fv::volScalarField psiP = scalarTemp(ctx, "(psi*p)");
        product(psiP, psi, p);
        const fv::surfaceScalarField psipf = fv::fvc::interpolate(psiP);
        std::unique_ptr<fv::surfaceScalarField> cc;
        if (o.consistent) {
            cc = std::make_unique<fv::surfaceScalarField>(ctx, "consistentFlux", scalar(0));
            consistentCorrection(*cc);
        }
        const scalar* sf = psif.values().data();
        const scalar* rf = rhof.values().data();
        const scalar* ppf = psipf.values().data();
        const scalar* ccf = cc ? cc->values().data() : nullptr;
        scalar* ph = phiHbyA.values().data();
        scalar* pd = phid->values().data();
        if (io::foundationDialect() && !ccf) {
            // OpenFOAM 13: phidByPsi = constrainPhid(phiHbyA/interpolate(rho), p)
            // (zero on fixedFluxPressure patches), phid = interpolate(psi)
            // phidByPsi, phiHbyA -= interpolate(psi p) phidByPsi.
            Array<scalar> fixedFlux(nf);
            fillArray(fixedFlux, nf, scalar(0));
            {
                std::vector<scalar> h(static_cast<std::size_t>(nf), scalar(0));
                for (label i = 0; i < p.nPatches(); ++i) {
                    if (p.patchField(i).type() != "fixedFluxPressure") continue;
                    const Patch& pt = ctx.patches()[i];
                    for (label k = 0; k < pt.size; ++k) h[pt.start + k] = 1;
                }
                fixedFlux.assign(h);
            }
            const scalar* ff = fixedFlux.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) <= 0) return;
                    const scalar byPsi = ff[f] > 0 ? scalar(0) : ph[f] / rf[f];
                    pd[f] = sf[f] * byPsi;
                    ph[f] = ph[f] - ppf[f] * byPsi;
                });
        } else {
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) <= 0) return;
                    pd[f] = (sf[f] / rf[f]) * ph[f];
                    const scalar b = ppf[f] * ph[f] / rf[f];
                    ph[f] = ccf ? ph[f] + (ccf[f] - b) : ph[f] - b;
                });
        }
    } else {
        if (!transient_ && !o.simpleParcel) closedVolume = adjustMassFlux(phiHbyA);
        if (o.consistent) {
            fv::surfaceScalarField cc(ctx, "consistentFlux", scalar(0));
            consistentCorrection(cc);
            const scalar* a = cc.values().data();
            scalar* ph = phiHbyA.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { ph[f] += a[f]; });
            if (legacyPressure_) constrainPressureRho(p, phiHbyA, gammaB);
        }
    }

    if (transonic && io::foundation14Case()) {
        // OpenFOAM 14 constrainPhid: no pressure-gradient flux through a patch
        // with fixed velocity and fixed pressure (a supersonic inlet).
        for (label i = 0; i < p.nPatches(); ++i) {
            const fv::PatchField<scalar>& pp = p.patchField(i);
            if (pp.type() == "fixedFluxPressure" || U.patchField(i).assignable() || pp.assignable()) continue;
            const Patch& pt = ctx.patches()[i];
            const label start = pt.start, b0 = pt.start - mv.nInternalFaces;
            scalar* g = rhorAUf.values().data();
            scalar* gt = rhorAtU ? rhorAtU->boundary().data() : nullptr;
            parallel_for(
                pt.size, VELA_LAMBDA(label k) {
                    g[start + k] = 0;
                    if (gt) gt[b0 + k] = 0;
                });
        }
    }

    // Pressure equation.
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    // OpenFOAM 13/14 (isothermalFluid correctPressure) take the consistent
    // coefficient as the face field rhoRAtUf = interpolate(rho*rAtU), so the
    // scheme's harmonic interpolation does not apply; v1912/v2412 pcEqn use the
    // cell field rhorAtU.
    const std::string lapName =
        o.consistent ? (io::foundationDialect() ? "laplacian(rhoRAtUf," : "laplacian(rhorAtU,") + pName + ")"
                     : "laplacian(rhorAUf," + pName + ")";
    fv::LaplacianScheme lapS = schemes_.laplacian(lapName);
    if (o.consistent && io::foundationDialect()) lapS.harmonic = false;
    fv::DivScheme phidS;
    fv::GradScheme phidG;
    if (transonic) {
        phidS = schemes_.div("div(phid," + pName + ")");
        phidG = schemes_.grad(phidS.interp.gradName.empty() ? "grad(" + pName + ")" : phidS.interp.gradName);
    }
    // Transient part: fvc::ddt(rho) + psi*correction(fvm::ddt(p));
    // reactingFoam's form: fvm::ddt(psi, p).
    Array<scalar> ddtRho, corrDiag, corrSource;
    if (transient_ && legacyPressure_) {
        legacyPressureDdt(ddtRho, corrDiag, corrSource);
    } else if (transient_) {
        pressureDdtTerms(ddtRho, corrDiag, corrSource);
    }

    // OpenFOAM 13/14 (isothermalFluid correctPressure) and v1912 to v2606
    // rhoPimpleFoam (also rhoReactingFoam's) build fvm::div(phid, p) once, in
    // pDDtEqn before the non-orthogonal loop, so a limited scheme's weights
    // come from the p at the start of the corrector. rhoSimpleFoam,
    // reactingFoam and the other psi-thermo solvers build it in each pass.
    std::unique_ptr<fv::fvScalarMatrix> divPhidOnce;
    if (transonic && o.nNonOrthCorr > 0 && (io::foundationDialect() || (transient_ && !legacyPressure_)))
        divPhidOnce = std::make_unique<fv::fvScalarMatrix>(fv::fvm::div(*phid, p, phidS, phidG));
    const bool pConstrained = fvOptions_->hasPressureConstraints();
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        // OpenFOAM 13 zeroDimensionalFixedPressure: each pressure equation
        // takes the source as the last one left it.
        if (pConstrained && nonOrth > 0 && o.Smass == flowMass_.data()) o.Smass = flowMassSource();
        // OpenFOAM's order: [transient part] + fvc::div(phiHbyA)
        // [+ fvm::div(phid, p)] - fvm::laplacian(rho*rAU, p).
        std::unique_ptr<fv::fvScalarMatrix> pEqn;
        if (divPhidOnce) {
            pEqn = std::make_unique<fv::fvScalarMatrix>(p);
            *pEqn += *divPhidOnce;
        } else if (transonic) {
            pEqn = std::make_unique<fv::fvScalarMatrix>(fv::fvm::div(*phid, p, phidS, phidG));
        } else {
            pEqn = std::make_unique<fv::fvScalarMatrix>(p);
        }
        if (transient_) {
            // The transient part comes first in OpenFOAM's sum; adding it to
            // the empty (or convection) matrix gives the same values.
            scalar* D = pEqn->ldu().diag().data();
            scalar* S = pEqn->source().data();
            const scalar* cd = corrDiag.data();
            const scalar* cs = corrSource.data();
            const scalar* dr = ddtRho.data();
            const scalar* dv = divPhiHbyA.internal().data();
            const bool conv = transonic;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = mv.V[c];
                    // ((ddt(rho) + psi*corr) + div(phiHbyA)) [+ div(phid,p)]
                    scalar s = cs[c] - V * dr[c];
                    s = s - V * dv[c];
                    if (conv) {
                        D[c] = cd[c] + D[c];
                        S[c] = s + S[c];
                    } else {
                        D[c] = cd[c];
                        S[c] = s;
                    }
                });
        } else {
            pEqn->addSource(divPhiHbyA.internal(), -1);
        }
        if (o.consistent) {
            *pEqn -= fv::fvm::laplacian(*rhorAtU, p, lapS, gradP);
        } else {
            *pEqn -= fv::fvm::laplacian(rhorAUf, p, lapS, gradP);
        }
        if (o.Srho && o.SrhoSemi13) {
            // OpenFOAM 13 clouds, rho semiImplicit: Sp(neg(S) S/p, p) +
            // pos0(S) S (plus massSource rates).
            scalar* S = pEqn->source().data();
            scalar* D = pEqn->ldu().diag().data();
            const scalar* sr = o.Srho;
            const scalar* sm = o.Smass;
            const scalar* pc = p.internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = mv.V[c];
                    const scalar sc = sr[c];
                    if (sc < 0) {
                        D[c] -= V * (sc / pc[c]);
                    } else {
                        S[c] += V * sc;
                    }
                    if (sm) S[c] += sm[c];
                });
        } else if (o.Srho && o.Smass) {
            // Foundation: fvModels.source(psi, p, rho) of clouds and massSource.
            scalar* S = pEqn->source().data();
            const scalar* sr = o.Srho;
            const scalar* sm = o.Smass;
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += mv.V[c] * sr[c] + sm[c]; });
        } else if (o.Srho) {
            // == parcels.Srho() (spray, coal and simple parcel solvers; Foundation:
            // fvModels sourceProxy)
            scalar* S = pEqn->source().data();
            const scalar* sr = o.Srho;
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += mv.V[c] * sr[c]; });
        } else if (o.Smass) {
            scalar* S = pEqn->source().data();
            const scalar* sm = o.Smass;
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] += sm[c]; });
        }
        if (transonic && !legacyTransonic) {
            // Relax the pressure equation to keep it diagonally dominant.
            const double a = fv::relaxFactor(case_.fvSolution(), "equations", pName, relaxFinal(o, finalNonOrth));
            if (a > 0) pEqn->relax(static_cast<scalar>(a));
        }
        // OpenFOAM 13 sets the level only for an incompressible thermo.
        const bool foundationNoRef = foundationPressureWork_ && domainIntegrate(ctx, psi.internal().data()) > kSmall;
        // OpenFOAM 13/14 set it in transient runs too (v1912/v2412 steady only).
        if ((!transient_ || foundationPressureWork_) && !o.simpleParcel && p.needReference() && pRefCell_ >= 0 &&
            !foundationNoRef)
            pEqn->setReference(pRefCell_, pRefValue_);
        if (pConstrained) fvOptions_->constrainPressure(*pEqn);  // == fvConstraints().constrain(pEqn)
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        const bool finalInner =
            transient_ && o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn->solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (finalNonOrth) {
            const auto fl = pEqn->flux();
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] + b[f] : scalar(0); });
        }
    }

    // Continuity errors.
    const auto continuityErrors = [&](bool compressibleForm) {
        if (compressibleForm) {
            compressibleContinuityErrors();
        } else {
            // incompressible/continuityErrs.H on the mass flux.
            const auto contErr = fv::fvc::div(*phi_);
            const scalar* ce = contErr.internal().data();
            const SumsMaxes<3> q = parallel_sum<SumsMaxes<3>>(
                nc, VELA_LAMBDA(label c) {
                    SumsMaxes<3> e;
                    e.v[0] = mv.V[c];
                    e.v[1] = mv.V[c] * absS(ce[c]);
                    e.v[2] = mv.V[c] * ce[c];
                    return e;
                });
            scalar sums[3] = {q.v[0], q.v[1], q.v[2]};
            parallel::sum(sums, 3);
            const scalar dt = static_cast<scalar>(time_->deltaT());
            const scalar sl = dt * sums[1] / sums[0], gl = dt * sums[2] / sums[0];
            cumulativeContErr_ += gl;
            log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
                 << ", cumulative = " << num(cumulativeContErr_) << "\n";
        }
    };
    const auto relaxP = [&]() {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", pName, relaxFinal(o));
        if (a >= 0 && pPrevIter_.size() == p.internal().size() && pPrevB_.size() == p.boundary().size())
            relaxField(p, pPrevIter_, pPrevB_, static_cast<scalar>(a));
    };
    const auto correctVelocity = [&]() {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const fv::volScalarField& rA = o.consistent ? *rAtU : rAU;
        const scalar* rt = rA.internal().data();
        Vec3* u = U.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = hb[c] - rt[c] * g[c]; });
        // U = HbyA - rAU*grad(p) also assigns the boundary values of the
        // patches that accept assignment (OpenFOAM's GeometricField
        // operator=), which a mapped patch sampling another boundary sees.
        {
            const Vec3* gb = gp.boundary().data();
            const Vec3* hbb = HbyA.boundary().data();
            const scalar* rtb = rA.boundary().data();
            Array<Vec3> rhs(U.boundary().size());
            Vec3* r = rhs.data();
            parallel_for(rhs.size(), VELA_LAMBDA(label b) { r[b] = hbb[b] - rtb[b] * gb[b]; });
            Vec3* ub = U.boundary().data();
            for (label i = 0; i < U.nPatches(); ++i) {
                const fv::PatchField<Vec3>& pf = U.patchField(i);
                if (!pf.assignable() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
                pf.assign(r, ub);
            }
        }
        refreshMovingWallsCN(true);  // movingWallVelocity: fvc::meshPhi(U) unless still updated
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    };

    // min(f), max(f) over the cells and the boundary faces ("p min/max").
    const auto minMax = [&](const fv::volScalarField& f, scalar& mn, scalar& mx) {
        const scalar* fc = f.internal().data();
        const scalar* fb = f.boundary().data();
        mx = parallel::max(
            std::max(parallel_max<scalar>(
                         nc, VELA_LAMBDA(label c) { return fc[c]; }, -kGreat),
                     parallel_max<scalar>(
                         nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? fb[b] : -kGreat; }, -kGreat)));
        mn = parallel::min(
            std::min(-parallel_max<scalar>(
                         nc, VELA_LAMBDA(label c) { return -fc[c]; }, -kGreat),
                     -parallel_max<scalar>(
                         nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? -fb[b] : -kGreat; }, -kGreat)));
    };
    if (!transient_ && o.simpleParcel) {
        relaxP();
        correctThermoRho(psip0, false, o.simpleCoal);
        continuityErrors(true);
        correctVelocity();
        rhoFromThermo();
        sprayRho();
        scalar mn, mx;
        minMax(p, mn, mx);
        log_ << "p min/max = " << num(mn) << ", " << num(mx) << "\n";
    } else if (!transient_) {
        continuityErrors(false);
        relaxP();
        correctVelocity();
        if (foundationPressureWork_) updateK();
        const bool pLimited = limitPressure();
        // OpenFOAM 13 corrects only a compressible thermo's level.
        if (closedVolume && foundationPressureWork_ && !(domainIntegrate(ctx, psi.internal().data()) > kSmall))
            closedVolume = false;
        if (closedVolume) {
            // p += (initialMass - domainIntegrate(psi*p))/domainIntegrate(psi)
            // (OpenFOAM 13: the thermo's density, set at its last correct).
            fv::volScalarField psiP = scalarTemp(ctx, "(psi*p)");
            if (foundationPressureWork_)
                thermo_->rho(psiP);
            else
                product(psiP, psi, p);
            const scalar num1 = domainIntegrate(ctx, psiP.internal().data());
            const scalar den = domainIntegrate(ctx, psi.internal().data());
            const scalar shift = (initialMass_ - num1) / den;
            scalar* pc = p.internal().data();
            scalar* pb = p.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { pc[c] += shift; });
            parallel_for(nb, VELA_LAMBDA(label b) { pb[b] += shift; });
        }
        if (pLimited || closedVolume) p.correctBoundaryConditions();
        rhoFromThermo();
        if (!transonic) {
            const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), relaxFinal(o));
            if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
                relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
        }
    } else if (legacyPressure_ && o.coalP) {
        // coalChemistryFoam pEqn.H: sprayFoam's without the density clipping
        // and relaxation, p.relax and the rho log: rhoEqn, continuity
        // errors, U, K, dpdt.
        solveContinuity();
        continuityErrors(true);
        correctVelocity();
        updateK();
        updateDpdt();
    } else if (legacyPressure_ && o.sprayP) {
        // sprayFoam pEqn.H: rhoEqn, continuity errors, p.relax, rho, U, K,
        // dpdt.
        solveContinuity();
        continuityErrors(true);
        relaxP();
        rhoFromThermo();
        sprayRho();
        {
            const scalar* rc = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            const scalar mx = parallel::max(
                std::max(parallel_max<scalar>(
                             nc, VELA_LAMBDA(label c) { return rc[c]; }, -kGreat),
                         parallel_max<scalar>(
                             nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? rb[b] : -kGreat; }, -kGreat)));
            const scalar mn = parallel::min(std::min(
                -parallel_max<scalar>(
                    nc, VELA_LAMBDA(label c) { return -rc[c]; }, -kGreat),
                -parallel_max<scalar>(
                    nb, VELA_LAMBDA(label b) { return v.boundaryActive[b] > 0 ? -rb[b] : -kGreat; }, -kGreat)));
            log_ << "rho min/max : " << num(mn) << " " << num(mx) << "\n";
        }
        correctVelocity();
        updateK();
        // sprayDyMFoam: rhoUf from the clipped rho.
        if (meshDynamic()) correctRhoUf();
        updateDpdt();
    } else if (legacyPressure_) {
        // reactingFoam pEqn.H: rhoEqn, continuity errors, p.relax, U, K,
        // pressure limits, rho = thermo.rho(), dpdt.
        solveContinuity();
        continuityErrors(true);
        if (!xiPressure_) relaxP();
        correctVelocity();
        updateK();
        if (!xiPressure_) {
            const bool limited = limitPressure();
            if (limited) p.correctBoundaryConditions();
            // pcEqn.H otherwise keeps the density of the continuity equation.
            if (limited || !o.consistent) rhoFromThermo();
        }
        // XiDyMFoam: rhoUf from the rho of the continuity equation.
        if (meshDynamic()) correctRhoUf();
        updateDpdt();
    } else if (foundationCorrector) {
        // OpenFOAM 13 isothermalFluid: thermo.correctRho, then rho from
        // the continuity equation (correctDensity), kept (not reset to
        // thermo.rho, unless simpleRho) until the next corrector; then
        // p.relax, U, K, dpdt. fvConstraints().constrain(p) is true only
        // when limitPressure clipped p.
        bool clipped = false;
        if (limitPressure(&clipped)) p.correctBoundaryConditions();
        correctThermoRho(psip0);
        if (clipped) rhoFromThermo();
        solveContinuity();
        continuityErrors(true);
        relaxP();
        correctVelocity();
        updateK();
        if (simpleRho) {
            rhoFromThermo();
            relaxRho();
        }
        if (meshDynamic()) correctRhoUf();
        updateDpdt();
    } else if (o.consistent) {
        solveContinuity();
        continuityErrors(true);
        relaxP();
        correctVelocity();
        updateK();
        if (limitPressure()) p.correctBoundaryConditions();
        correctThermoRho(psip0);
        rhoFromThermo();
        if (meshDynamic()) correctRhoUf();
        updateDpdt();
    } else {
        relaxP();
        correctVelocity();
        updateK();
        if (limitPressure()) p.correctBoundaryConditions();
        correctThermoRho(psip0);
        solveContinuity();
        continuityErrors(true);
        rhoFromThermo();
        if (meshDynamic()) correctRhoUf();
        updateDpdt();
    }
}

std::string CompressibleSolver::psiName() const {
    // thermo.psi() is "thermo:psi" in the ESI versions and "psi" in
    // OpenFOAM 13/14: the name that ddtSchemes entries match and that
    // Crank-Nicolson's ddt0 fields carry.
    return io::foundationDialect() ? "psi" : "thermo:psi";
}

void CompressibleSolver::legacyPressureDdt(Array<scalar>& ddtRho, Array<scalar>& diag, Array<scalar>& source) {
    // fvm::ddt(psi, p) (reactingFoam, fireFoam, PDRFoam), with psi's old
    // level created at its first use (OpenFOAM oldTime()):
    //   Euler/localEuler: diag rDt*psi*V, source rDt*psi0*p0*V0;
    //   backward: diag c*rDt*psi*V, source rDt*(c0*psi0*p0*V0 - c00*psi00*p00*V00);
    //   Crank-Nicolson: diag rDtCoef*psi*V, source (rDtCoef*psi0*p0 + oc*ddt0)*V0,
    //   ddt0(<psi>,p) advanced from psi0*p0 - psi00*p00 when evaluated.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    const FvMeshView m = ctx.mesh().view();
    const fv::volScalarField& psi = thermo_->psi();
    psi0_.ensure0(psi.internal(), psi.boundary());
    p0_.ensure0(p_->internal(), p_->boundary());
    const std::string term = "ddt(" + psiName() + "," + p_->name() + ")";
    const DdtCoeffs k = ddtCoeffs(term);
    const bool cn = crankNicolson(term);
    // Backward and Crank-Nicolson are checked against OpenFOAM for
    // reactingFoam and fireFoam. PDRFoam's and the cloud solvers' other terms
    // are Euler forms, so those still stop.
    if ((k.backward || cn) && typeid(*this) != typeid(ReactingSolver) && typeid(*this) != typeid(FireSolver))
        io::refuse("ddtSchemes", "only the Euler and localEuler schemes are supported for " + term +
                                     " in this solver yet (reactingFoam and fireFoam also take backward and "
                                     "CrankNicolson)");
    if (k.backward || cn) {
        psi0_.ensure00();
        p0_.ensure00();
    }
    const bool bw = k.backward;
    const bool mv = meshMoving();
    ddtRho = Array<scalar>(nc);
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    scalar* dr = ddtRho.data();
    scalar* D = diag.data();
    scalar* S = source.data();
    const scalar* ps = psi.internal().data();
    const scalar* ps0 = psi0_.c0.data();
    const scalar* p0 = p0_.c0.data();
    const scalar* ps00 = (bw || cn) ? psi0_.c00.data() : ps0;
    const scalar* p00 = (bw || cn) ? p0_.c00.data() : p0;
    CnStep st;
    const scalar* d0 = nullptr;
    if (cn) {
        // OpenFOAM names the state after the fields: ddt0(thermo:psi,p).
        CnDdt0<scalar>& z = cnScalar("ddt0(" + psi.name() + "," + p_->name() + ")", 0);
        st = cnStep(term, z);
        if (st.evaluate) cnAdvance(z.c, nc, st.rDtCoef0, st.oc, ps0, p0, ps00, p00, st.V0, st.V00);
        d0 = z.c.data();
    }
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            dr[c] = 0;
            if (d0) {
                D[c] = st.rDtCoef * ps[c] * m.V[c];
                S[c] = (st.rDtCoef * ps0[c] * p0[c] + st.oc * d0[c]) * (st.V0 ? st.V0[c] : m.V[c]);
            } else if (bw) {
                const scalar rDt = k.cell(c);
                D[c] = k.c * rDt * ps[c] * m.V[c];
                S[c] = mv ? rDt * (k.c0 * ps0[c] * p0[c] * m.V0[c] - k.c00 * ps00[c] * p00[c] * m.V00[c])
                          : rDt * m.V[c] * (k.c0 * ps0[c] * p0[c] - k.c00 * ps00[c] * p00[c]);
            } else {
                const scalar rDt = k.cell(c);  // localEuler: the cell's
                D[c] = rDt * ps[c] * m.V[c];
                S[c] = rDt * ps0[c] * p0[c] * m.V0[c];
            }
        });
}

void CompressibleSolver::addRhoDdtCorr(const fv::surfaceScalarField& rhorAUf, fv::surfaceScalarField& phiHbyA,
                                       const scalar* faceMask, bool phiOld) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    if (!hasPhi0_) {
        phi0_ = phi_->values().clone();
        hasPhi0_ = true;
    }
    const DdtCoeffs k = ddtCoeffs("ddt(rho,U)", U_.get(), {rho_.get(), U_.get()});
    const bool cn = crankNicolson("ddt(rho,U)");
    const bool bw = k.backward || cn;
    if (k.backward) {
        U0_.ensure00();
        rho0_.ensure00();
        if (!hasPhi00_) {
            phi00_ = phi0_.clone();
            hasPhi00_ = true;
        }
    }
    // Crank-Nicolson (fvcDdtPhiCorr): ddtCorrDdt0(rho,U) and
    // ddtCorrDdt0(phi) advanced at the first use of the step (the old-old
    // levels are created then if needed); the correction is
    //   coeff*((rDtCoef*phi0 + oc*dphidt0) - Sf.interpolate(rDtCoef*rhoU0 + oc*ddt0)).
    CnStep st;
    const Vec3* cnU = nullptr;
    const scalar* cnPhi = nullptr;
    Array<scalar> cnPhiUf;
    if (cn) {
        CnDdt0<Vec3>& z = cnVector("ddtCorrDdt0(rho,U)", 0);
        CnDdt0<scalar>& zp = cnScalar("ddtCorrDdt0(phi)", 0);
        st = cnStep("ddt(rho,U)", z);
        const CnStep sp = cnStep("ddt(rho,U)", zp);
        if (st.evaluate) {
            U0_.ensure00();
            rho0_.ensure00();
            cnAdvance(z.c, nc, st.rDtCoef0, st.oc, rho0_.c0.data(), U0_.c0.data(), rho0_.c00.data(), U0_.c00.data());
        }
        if (sp.evaluate) {
            if (!hasPhi00_) {
                phi00_ = phi0_.clone();
                hasPhi00_ = true;
            }
            cnAdvance<scalar>(zp.c, nf, sp.rDtCoef0, sp.oc, nullptr, phi0_.data(), nullptr, phi00_.data());
        }
        cnU = z.c.data();
        cnPhi = zp.c.data();
        if (meshDynamic() && !phiOld) {
            // fvcDdtUfCorr: ddtCorrDdt0(rhoUf) = rDtCoef0 (rhoUf0 - rhoUf00)
            // - oc ddtCorrDdt0(rhoUf), created with ddtCorrDdt0(rho,U);
            // rhoUf's old-old level is first asked for (a copy of its old
            // level) in the step after, so it changes only from then on.
            if (cnRhoUf_.size() != nf) {
                cnRhoUf_ = Array<Vec3>(nf);
                Vec3* d = cnRhoUf_.data();
                parallel_for(nf, VELA_LAMBDA(label f) { d[f] = Vec3{}; });
            }
            if (st.evaluate) {
                const bool real = time_->timeIndex() >= z.start + 2 && UfOldOld_.size() == nf;
                if (real) rhoUfOldOldAsked_ = true;
                const scalar a = real ? st.rDtCoef0 : scalar(0), oc = st.oc;
                const Vec3* o = UfOld_.data();
                const Vec3* oo = real ? UfOldOld_.data() : o;
                Vec3* d = cnRhoUf_.data();
                parallel_for(nf, VELA_LAMBDA(label f) { d[f] = a * (o[f] - oo[f]) - oc * d[f]; });
            }
            cnPhiUf = Array<scalar>(nf);
            const Vec3* d = cnRhoUf_.data();
            scalar* o = cnPhiUf.data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? dot(mv.Sf[f], d[f]) : scalar(0); });
            cnPhi = cnPhiUf.data();
        }
    }
    // Coefficients of the old levels in the correction: backward
    // (c0, c00), Crank-Nicolson (rDtCoef with the face factor 1).
    const scalar a0 = cn ? st.rDtCoef : k.c0, a00 = cn ? scalar(0) : k.c00, ocf = st.oc;
    // rhoU0 = rho0*U0 (its boundary is "calculated", which fixes the
    // value: no coupling correction on boundary faces).
    fv::volVectorField rhoU0(ctx, "rhoU0", Vec3{}, "calculated");
    fv::volVectorField rhoUc(ctx, "rhoUc", Vec3{}, "calculated");
    {
        const scalar* r0 = rho0_.c0.data();
        const scalar* r0b = rho0_.b0.data();
        const Vec3* u0 = U0_.c0.data();
        const Vec3* u0b = U0_.b0.data();
        const scalar* r00 = k.backward ? rho0_.c00.data() : r0;
        const scalar* r00b = k.backward ? rho0_.b00.data() : r0b;
        const Vec3* u00 = k.backward ? U0_.c00.data() : u0;
        const Vec3* u00b = k.backward ? U0_.b00.data() : u0b;
        Vec3* oc = rhoU0.internal().data();
        Vec3* ob = rhoU0.boundary().data();
        Vec3* xc = rhoUc.internal().data();
        Vec3* xb = rhoUc.boundary().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const Vec3 a = r0[c] * u0[c];
                oc[c] = a;
                if (cnU)
                    xc[c] = a0 * a + ocf * cnU[c];
                else if (bw)
                    xc[c] = a0 * a - a00 * (r00[c] * u00[c]);
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const Vec3 a = r0b[b] * u0b[b];
                ob[b] = a;
                if (bw) xb[b] = a0 * a - a00 * (r00b[b] * u00b[b]);
            });
    }
    // OpenFOAM's processor patches keep the U of before the constraint.
    const label ng = ctx.nCellsWithGhosts() - nc;
    if (U0Held_ || (bw && (U00Held_ || cnUGhostSet_))) {
        Array<scalar> r0g = rho0_.c0.clone(), r00g;
        ctx.fillGhosts(r0g.data());
        const bool old2 = rho0_.has00 && U0_.has00;
        if (bw && old2) {
            r00g = rho0_.c00.clone();
            ctx.fillGhosts(r00g.data());
        }
        const scalar* r0 = r0g.data();
        const scalar* r00 = bw && old2 ? r00g.data() : r0;
        const Vec3* u0 = U0_.c0.data();
        const Vec3* u00 = bw && old2 ? U0_.c00.data() : u0;
        Vec3* o = rhoU0.internal().data();
        parallel_for(ng, VELA_LAMBDA(label g) { o[nc + g] = r0[nc + g] * u0[nc + g]; });
        rhoU0.holdProcessorGhostsAsComputed();
        if (bw) {
            Vec3* xc = rhoUc.internal().data();
            const Vec3* dg = nullptr;
            if (cn) {
                if (!cnUGhostSet_) {
                    cnUGhostSet_ = true;
                    // Until now the ghosts were the neighbours' values.
                    Array<Vec3> all(ctx.nCellsWithGhosts());
                    Vec3* a = all.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { a[c] = cnU[c]; });
                    ctx.fillGhosts(all.data());
                    cnUGhost_ = Array<Vec3>(ng);
                    Vec3* d = cnUGhost_.data();
                    parallel_for(ng, VELA_LAMBDA(label g) { d[g] = a[nc + g]; });
                    cnUGhostStep_ = time_->timeIndex();
                    if (st.evaluate) {
                        // This step's advance took the neighbours' U0.
                        Array<Vec3> f = U0_.c0.clone(), f2 = U0_.c00.clone();
                        ctx.fillGhosts(f.data());
                        ctx.fillGhosts(f2.data());
                        const Vec3* n0 = f.data();
                        const Vec3* n00 = f2.data();
                        const scalar a1 = st.rDtCoef0;
                        parallel_for(
                            ng, VELA_LAMBDA(label g) {
                                const label c = nc + g;
                                d[g] += a1 * (r0[c] * (u0[c] - n0[c]) - r00[c] * (u00[c] - n00[c]));
                            });
                    }
                } else if (st.evaluate && cnUGhostStep_ != time_->timeIndex()) {
                    Vec3* d = cnUGhost_.data();
                    const scalar a1 = st.rDtCoef0, oc = st.oc;
                    parallel_for(
                        ng, VELA_LAMBDA(label g) {
                            const label c = nc + g;
                            d[g] = a1 * (r0[c] * u0[c] - r00[c] * u00[c]) - oc * d[g];
                        });
                    cnUGhostStep_ = time_->timeIndex();
                }
                dg = cnUGhost_.data();
            }
            parallel_for(
                ng, VELA_LAMBDA(label g) {
                    const label c = nc + g;
                    const Vec3 a = a0 * (r0[c] * u0[c]);
                    xc[c] = dg ? a + ocf * dg[g] : a - a00 * (r00[c] * u00[c]);
                });
            rhoUc.holdProcessorGhostsAsComputed();
        }
    }
    const fv::surfaceVectorField rhoU0f = fv::fvc::interpolate(rhoU0);
    std::unique_ptr<fv::surfaceVectorField> Xf;
    if (bw) Xf = std::make_unique<fv::surfaceVectorField>(fv::fvc::interpolate(rhoUc));
    const Vec3* r0f = rhoU0f.values().data();
    const Vec3* xf = bw ? Xf->values().data() : r0f;
    const scalar* p0 = phi0_.data();
    // Moving mesh (fvcDdtUfCorr): the old flux is Sf & rhoUf.oldTime(),
    // with the moved face areas.
    Array<scalar> phiUf0;
    if (meshDynamic() && !phiOld) {
        phiUf0 = Array<scalar>(nf);
        const Vec3* uf0 = UfOld_.data();
        scalar* o = phiUf0.data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? dot(mv.Sf[f], uf0[f]) : scalar(0); });
        p0 = phiUf0.data();
    }
    // backward on a moving mesh: Sf & rhoUf.oldTime().oldTime() once rhoUf
    // has two old levels (before, a copy of its old level).
    Array<scalar> phiUf00;
    if (meshDynamic() && !phiOld && k.backward && nOldUf_ >= 2 && UfOldOld_.size() == nf) {
        phiUf00 = Array<scalar>(nf);
        const Vec3* uf00 = UfOldOld_.data();
        scalar* o = phiUf00.data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? dot(mv.Sf[f], uf00[f]) : scalar(0); });
    }
    const scalar* p00 = !k.backward                    ? p0
                        : meshDynamic() && !phiOld ? (phiUf00.size() == nf ? phiUf00.data() : p0)
                                                   : phi00_.data();
    // OpenFOAM 13 with MRF zones: ddtCorr(rho, U, phi, rhoUf), rhoUf's flux
    // being the absolute mass flux phi + interpolate(rho)*(Omega x r).Sf
    // (fvc::correctRhoUf), on every face (no MRF.zeroFilter). On a run's
    // first step rhoUf is the file's rhoUf (a restart) or interpolate(rho*U),
    // and its old-old level the file's rhoUf_0 or a copy of the old one.
    const bool foundationMrf = io::foundationDialect() && !mrf_->empty() && !meshDynamic();
    if (foundationMrf) {
        if (cnPhi) io::refuse("MRF", "OpenFOAM 13 MRF: Crank-Nicolson ddt(rho,U) is not supported yet");
        if (time_->timeIndex() != mrfPIndex_) {
            Array<scalar> np0(nf);
            scalar* o = np0.data();
            if (mrfPIndex_ < 0) {
                if (case_.hasField("rhoUf", startTimeName_)) {
                    Array<Vec3> ruf(nf);
                    ruf.assign(readSurfaceVectorValues(*ctx_, case_.readField("rhoUf", startTimeName_)));
                    const Vec3* r = ruf.data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? dot(mv.Sf[f], r[f]) : scalar(0); });
                } else {
                    parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? dot(mv.Sf[f], r0f[f]) : scalar(0); });
                }
                // A written rhoUf_0 is the old-old level (reading it gives it
                // an old level of its own, a copy).
                mrfP00_ = np0.clone();
                if (k.backward && case_.hasField("rhoUf", startTimeName_) &&
                    case_.hasField("rhoUf_0", startTimeName_)) {
                    Array<Vec3> ruf(nf);
                    ruf.assign(readSurfaceVectorValues(*ctx_, case_.readField("rhoUf_0", startTimeName_)));
                    const Vec3* r = ruf.data();
                    scalar* o2 = mrfP00_.data();
                    parallel_for(nf, VELA_LAMBDA(label f) { o2[f] = v.active(f) > 0 ? dot(mv.Sf[f], r[f]) : scalar(0); });
                }
            } else {
                // The frame flux (Omega x r).Sf on the zone faces, times the
                // old density interpolated to the faces.
                Array<scalar> frame(nf);
                {
                    scalar* fr = frame.data();
                    parallel_for(nf, VELA_LAMBDA(label f) { fr[f] = 0; });
                }
                mrf_->makeAbsolute(frame);
                fv::volScalarField rho0v(ctx, "rho0", scalar(0), "calculated");
                {
                    const scalar* r0 = rho0_.c0.data();
                    const scalar* r0b = rho0_.b0.data();
                    scalar* rc = rho0v.internal().data();
                    scalar* rb = rho0v.boundary().data();
                    parallel_for(nc, VELA_LAMBDA(label c) { rc[c] = r0[c]; });
                    parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = r0b[b]; });
                }
                const fv::surfaceScalarField rho0f = fv::fvc::interpolate(rho0v);
                const scalar* fr = frame.data();
                const scalar* rf = rho0f.values().data();
                const scalar* src = phi0_.data();
                parallel_for(nf, VELA_LAMBDA(label f) { o[f] = src[f] + rf[f] * fr[f]; });
                mrfP00_ = std::move(mrfP0_);
            }
            mrfP0_ = std::move(np0);
            mrfPIndex_ = time_->timeIndex();
        }
        p0 = mrfP0_.data();
        if (k.backward) p00 = mrfP00_.data();
    }
    const scalar* rr = rhorAUf.values().data();
    // With MRF zones the correction is zeroed on the zone faces
    // (MRF.zeroFilter) before it is added.
    std::unique_ptr<fv::surfaceScalarField> ddtCorr;
    // (OpenFOAM 13/14 on a moving mesh: rhoUf holds the absolute mass flux,
    // no zeroFilter either.)
    if (!mrf_->empty() && !foundationMrf && !(io::foundationDialect() && meshDynamic()))
        ddtCorr = std::make_unique<fv::surfaceScalarField>(ctx, "ddtCorr", scalar(0));
    scalar* ph = ddtCorr ? ddtCorr->values().data() : phiHbyA.values().data();
    const label nInt = mv.nInternalFaces;
    const scalar fixedCoeff = schemes_.ddt("ddt(rho,U)").ddtPhiCoeff;  // backward <coeff>
    const scalar small = scalar(io::openfoamSmall());
    // No correction on cyclicAMI faces either (ddtCouplingCoeff).
    const scalar* gmask = ddtCorrGhostMask();
    const label nPolyIn = mesh_->nPolyInternalFaces();
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            if (v.active(f) <= 0) return;
            const Vec3 Sf = mv.Sf[f];
            const scalar phiCorr = p0[f] - dot(Sf, r0f[f]);
            scalar coeff = f >= nInt         ? scalar(0)
                           : fixedCoeff >= 0 ? fixedCoeff
                                             : scalar(1) - minS(absS(phiCorr) / (absS(p0[f]) + small), scalar(1));
            if (gmask && f < nInt && f >= nPolyIn) coeff *= gmask[f - nPolyIn];
            scalar corr;
            if (cnPhi)
                corr = coeff * ((a0 * p0[f] + ocf * cnPhi[f]) - dot(Sf, xf[f]));
            else if (bw)
                corr = (coeff * k.face(f)) * ((a0 * p0[f] - a00 * p00[f]) - dot(Sf, xf[f]));
            else
                corr = (coeff * k.face(f)) * phiCorr;
            ph[f] += faceMask ? faceMask[f] * (rr[f] * corr) : rr[f] * corr;
        });
    if (ddtCorr) {
        mrf_->zeroFilter(*ddtCorr);
        const scalar* dc = ddtCorr->values().data();
        scalar* pw = phiHbyA.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { pw[f] += dc[f]; });
    }
}

void CompressibleSolver::constrainPressureRho(fv::volScalarField& p, const fv::surfaceScalarField& phiHbyA,
                                              const scalar* gammaB) {
    // (with MRF, the boundary flux of U relative to the rotating frames).
    const FvMeshView mv = ctx_->mesh().view();
    const label nb = ctx_->nBoundaryFaces();
    const fv::volVectorField& U = *U_;
    Array<scalar> UbFlux;
    if (!mrf_->empty()) {
        UbFlux.resize(nb);
        scalar* uf = UbFlux.data();
        const Vec3* ub = U.boundary().data();
        parallel_for(nb, VELA_LAMBDA(label b) { uf[b] = dot(mv.Sf[mv.nInternalFaces + b], ub[b]); });
        mrf_->makeRelativeBoundary(UbFlux);
    }
    bool any = false;
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || !fv::isFixedFluxPressure(*mp)) continue;
        any = true;  // the same on every processor (the patch list is)
        if (mp->size() == 0) continue;
        const label s0 = mp->start(), b0 = mp->boundaryStart();
        const scalar* ph = phiHbyA.values().data();
        const Vec3* ub = U.boundary().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* gam = gammaB;
        const scalar* uf = UbFlux.empty() ? nullptr : UbFlux.data();
        scalar* g = mp->refGrad().data();
        parallel_for(
            mp->size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                const scalar fluxU = uf ? uf[b0 + k] : dot(mv.Sf[f], ub[b0 + k]);
                g[k] = (ph[f] - rb[b0 + k] * fluxU) / (mv.magSf[f] * gam[b0 + k]);
            });
    }
    // Once, on every processor: it exchanges the processor halo, so it must
    // not depend on which processors hold faces of the patches.
    if (any && io::foundationDialect()) {
        // OpenFOAM 13's constrainPressure only sets the fixedFluxPressure
        // gradients: every other non-coupled patch keeps its values until
        // the solve evaluates them (p_rgh = p - rho*gh assigned them).
        const Array<scalar> saved = p.boundary().clone();
        p.correctBoundaryConditions();
        for (label i = 0; i < p.nPatches(); ++i) {
            const fv::PatchField<scalar>& pf = p.patchField(i);
            if (pf.coupled() || pf.size() == 0) continue;
            const label b0 = pf.boundaryStart();
            const scalar* sv = saved.data();
            scalar* pb = p.boundary().data();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { pb[b0 + k] = sv[b0 + k]; });
        }
    } else if (any) {
        correctBoundaryKeepingFixedFluxValues(p);
    }
}

void CompressibleSolver::pressureDdtTerms(Array<scalar>& ddtRho, Array<scalar>& corrDiag, Array<scalar>& corrSource) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const FvMeshView mv = ctx_->mesh().view();
    const fv::volScalarField& psi = thermo_->psi();
    // fvc::ddt(rho) ("ddt(rho)") and fvm::ddt(p) ("ddt(p)"; ddt(p_rgh) in
    // the buoyant solvers).
    const std::string pTerm = "ddt(" + p_->name() + ")";
    const DdtCoeffs kr = ddtCoeffs("ddt(rho)", rho_.get(), {rho_.get()});
    const DdtCoeffs k = ddtCoeffs(pTerm, p_.get(), {p_.get()}, p_->backwardDdtSeen() || hasAdvectivePatch(*p_));
    const bool bwr = kr.backward, bw = k.backward;
    const bool cnr = crankNicolson("ddt(rho)"), cnp = crankNicolson(pTerm);
    p0_.ensure0(p_->internal(), p_->boundary());
    if (bw || cnp) p0_.ensure00();
    if (bwr) rho0_.ensure00();
    ddtRho = Array<scalar>(nc);
    corrDiag = Array<scalar>(nc);
    corrSource = Array<scalar>(nc);
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.c0.data();
    const scalar* r00 = bwr ? rho0_.c00.data() : r0;
    const scalar* pp = p_->internal().data();
    const scalar* pp0 = p0_.c0.data();
    const scalar* pp00 = bw ? p0_.c00.data() : pp0;
    const scalar* ps = psi.internal().data();
    scalar* dr = ddtRho.data();
    scalar* cd = corrDiag.data();
    scalar* cs = corrSource.data();
    const bool moving = meshMoving();
    // Crank-Nicolson: ddt0(rho) (shared with the continuity equation)
    // and ddt0(p) (shared with dpdt), advanced at their first use in the step.
    CnStep sr, sp;
    const scalar* d0r = nullptr;
    const scalar* d0p = nullptr;
    if (cnr) {
        CnDdt0<scalar>& z = cnScalar("ddt0(rho)", 0);
        sr = cnStep("ddt(rho)", z);
        if (sr.evaluate) {
            rho0_.ensure00();
            cnAdvance<scalar>(z.c, nc, sr.rDtCoef0, sr.oc, nullptr, r0, nullptr, rho0_.c00.data(), sr.V0, sr.V00);
        }
        d0r = z.c.data();
    }
    if (cnp) {
        CnDdt0<scalar>& z = cnScalar("ddt0(" + p_->name() + ")", nb);
        sp = cnStep(pTerm, z);
        if (sp.evaluate) {
            cnAdvance<scalar>(z.c, nc, sp.rDtCoef0, sp.oc, nullptr, pp0, nullptr, p0_.c00.data(), sp.V0, sp.V00);
            cnAdvance<scalar>(z.b, nb, sp.rDtCoef0, sp.oc, nullptr, p0_.b0.data(), nullptr, p0_.b00.data());
        }
        d0p = z.c.data();
    }
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = mv.V[c];
            if (d0r && sr.V0)  // moving: (rDtCoef (V rho - V0 rho0) - V0 oc ddt0)/V
                dr[c] = (sr.rDtCoef * (V * r[c] - sr.V0[c] * r0[c]) - sr.V0[c] * (sr.oc * d0r[c])) / V;
            else if (d0r)
                dr[c] = sr.rDtCoef * (r[c] - r0[c]) - sr.oc * d0r[c];
            else if (moving && bwr)
                dr[c] = kr.cell(c) * (kr.c * r[c] - (kr.c0 * r0[c] * mv.V0[c] - kr.c00 * r00[c] * mv.V00[c]) / V);
            else if (moving)
                dr[c] = kr.cell(c) * (r[c] - r0[c] * mv.V0[c] / V);
            else
                dr[c] =
                    bwr ? kr.cell(c) * (kr.c * r[c] - kr.c0 * r0[c] + kr.c00 * r00[c]) : kr.cell(c) * (r[c] - r0[c]);
            scalar D, S;
            if (d0p) {
                D = sp.rDtCoef * V;
                S = (sp.rDtCoef * pp0[c] + sp.oc * d0p[c]) * (sp.V0 ? sp.V0[c] : V);
            } else if (bw && moving) {
                D = (k.c * k.cell(c)) * V;
                S = k.cell(c) * (k.c0 * pp0[c] * mv.V0[c] - k.c00 * pp00[c] * mv.V00[c]);
            } else if (bw) {
                D = (k.c * k.cell(c)) * V;
                S = k.cell(c) * V * (k.c0 * pp0[c] - k.c00 * pp00[c]);
            } else {
                D = k.cell(c) * V;
                S = k.cell(c) * pp0[c] * mv.V0[c];
            }
            // correction(M) = M - (M & p): (M & p) = (-(D p) + S)/(-V).
            const scalar Mp = (-(D * pp[c]) + S) / (-V);
            S = S + V * Mp;
            cd[c] = D * ps[c];
            cs[c] = S * ps[c];
        });
}

void CompressibleSolver::compressibleContinuityErrors() {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView mv = ctx.mesh().view();
    const label nc = ctx.nCells();
    // compressibleContinuityErrs.H: rho (continuity) against thermo.rho().
    fv::volScalarField trho = scalarTemp(ctx, "thermo:rho");
    thermo_->rho(trho);
    const scalar* r = rho_->internal().data();
    const scalar* t = trho.internal().data();
    const SumsMaxes<3> q = parallel_sum<SumsMaxes<3>>(
        nc, VELA_LAMBDA(label c) {
            SumsMaxes<3> e;
            e.v[0] = r[c] * mv.V[c];
            e.v[1] = absS(r[c] - t[c]) * mv.V[c];
            e.v[2] = (r[c] - t[c]) * mv.V[c];
            return e;
        });
    scalar sums[3] = {q.v[0], q.v[1], q.v[2]};
    parallel::sum(sums, 3);
    const scalar sl = sums[1] / sums[0], gl = sums[2] / sums[0];
    cumulativeContErr_ += gl;
    log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
         << ", cumulative = " << num(cumulativeContErr_) << "\n";
}

void CompressibleSolver::updateDpdt() {
    if (!thermo_->dpdt()) return;
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const FvMeshView mv = ctx_->mesh().view();
    // The thermodynamic pressure's old levels (created by createDpdt.H).
    TimeLevels<scalar>& pt0 = ptLevels();
    pt0.ensure0(pt_->internal(), pt_->boundary());  // created by the first fvc::ddt(p)
    const DdtCoeffs k = ddtCoeffs("ddt(p)", pt_, {pt_});
    const bool bw = k.backward;
    if (bw) pt0.ensure00();
    const scalar* pp = pt_->internal().data();
    const scalar* pp0 = pt0.c0.data();
    const scalar* pp00 = bw ? pt0.c00.data() : pp0;
    const scalar* pb = pt_->boundary().data();
    const scalar* pb0 = pt0.b0.data();
    const scalar* pb00 = bw ? pt0.b00.data() : pb0;
    scalar* oc = dpdt_->internal().data();
    scalar* ob = dpdt_->boundary().data();
    if (crankNicolson("ddt(p)")) {
        // fvc::ddt(p) = rDtCoef*(p - p0) - oc*ddt0(p), cells and boundary.
        CnDdt0<scalar>& z = cnScalar("ddt0(p)", nb);
        const CnStep st = cnStep("ddt(p)", z);
        if (st.evaluate) {
            pt0.ensure00();
            cnAdvance<scalar>(z.c, nc, st.rDtCoef0, st.oc, nullptr, pp0, nullptr, pt0.c00.data(), st.V0, st.V00);
            cnAdvance<scalar>(z.b, nb, st.rDtCoef0, st.oc, nullptr, pb0, nullptr, pt0.b00.data());
        }
        const scalar* dc = z.c.data();
        const scalar* db = z.b.data();
        if (st.V0)  // moving: (rDtCoef (V p - V0 p0) - V0 oc ddt0)/V
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    oc[c] = (st.rDtCoef * (mv.V[c] * pp[c] - st.V0[c] * pp0[c]) - st.V0[c] * (st.oc * dc[c])) / mv.V[c];
                });
        else
            parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = st.rDtCoef * (pp[c] - pp0[c]) - st.oc * dc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = st.rDtCoef * (pb[b] - pb0[b]) - st.oc * db[b]; });
        if (!meshMoving()) return;
    }
    const bool moving = meshMoving();
    if (!crankNicolson("ddt(p)"))
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                if (moving && bw)
                    oc[c] = k.cell(c) *
                            (k.c * pp[c] - (k.c0 * pp0[c] * mv.V0[c] - k.c00 * pp00[c] * mv.V00[c]) / mv.V[c]);
                else if (moving)
                    oc[c] = k.cell(c) * (pp[c] - pp0[c] * mv.V0[c] / mv.V[c]);
                else
                    oc[c] =
                        bw ? k.cell(c) * (k.c * pp[c] - k.c0 * pp0[c] + k.c00 * pp00[c]) : k.cell(c) * (pp[c] - pp0[c]);
            });
    if (!crankNicolson("ddt(p)"))
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                const scalar rdt = k.rDtCells ? k.rDtCells[mv.owner[mv.nInternalFaces + b]] : k.rDt;
                // (the moving form subtracts the old levels as one)
                ob[b] = bw && moving ? rdt * (k.c * pb[b] - (k.c0 * pb0[b] - k.c00 * pb00[b]))
                        : bw         ? rdt * (k.c * pb[b] - k.c0 * pb0[b] + k.c00 * pb00[b])
                                     : rdt * (pb[b] - pb0[b]);
            });
    // OpenFOAM 13's fluid module: dpdt = fvc::ddt(p), no mesh-flux term.
    if (moving && !io::foundationCompressibleForms()) {
        // dpdt -= fvc::div(fvc::meshPhi(rho, U), p) (the div field's
        // boundary values are its cell values).
        fv::surfaceScalarField mp(*ctx_, "meshPhi", scalar(0));
        mp.values() = ddtMeshPhi().clone();
        const fv::DivScheme s = schemes_.div("div(meshPhi," + pt_->name() + ")");
        const fv::GradScheme g =
            schemes_.grad(s.interp.gradName.empty() ? "grad(" + pt_->name() + ")" : s.interp.gradName);
        const fv::volScalarField dv = fv::fvc::div(mp, *pt_, s, g);
        const scalar* dc = dv.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] -= dc[c]; });
        const label nInt = mv.nInternalFaces;
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] -= dc[mv.owner[nInt + b]]; });
    }
}

void CompressibleSolver::correctThermoRho(const fv::volScalarField& psip0, bool clip, bool twoPart) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const fv::volScalarField& psi = thermo_->psi();
    // thermo.correctRho(psi*p - psip0, rhoMin, rhoMax)
    Array<scalar> dc(nc), db(nb);
    const scalar* sc = psi.internal().data();
    const scalar* sb = psi.boundary().data();
    const scalar* pc = pt_->internal().data();
    const scalar* pb = pt_->boundary().data();
    const scalar* qc = psip0.internal().data();
    const scalar* qb = psip0.boundary().data();
    scalar* o1 = dc.data();
    scalar* o2 = db.data();
    const scalar big = std::numeric_limits<scalar>::max();
    if (thermo_->ubMixture()) {
        // OpenFOAM 14 ubRhoThermo: correctRho(p - p0).
        if (twoPart || ubP0c_.size() < nc) throw std::logic_error("ubRhoThermo: correctRho without p0");
        const scalar* p0c = ubP0c_.data();
        const scalar* p0b = ubP0b_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o1[c] = pc[c] - p0c[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { o2[b] = pb[b] - p0b[b]; });
        thermo_->correctRho(dc, db, clip ? rhoMin_ : -big, clip ? rhoMax_ : big);
        return;
    }
    if (twoPart) {
        // simpleCoalParcelFoam: thermo.rho() -= psi*p before the pressure
        // solution, thermo.rho() += psi*p after it.
        parallel_for(nc, VELA_LAMBDA(label c) { o1[c] = -qc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { o2[b] = -qb[b]; });
        thermo_->correctRho(dc, db, -big, big);
        parallel_for(nc, VELA_LAMBDA(label c) { o1[c] = sc[c] * pc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { o2[b] = sb[b] * pb[b]; });
        thermo_->correctRho(dc, db, -big, big);
        return;
    }
    const fv::Overset* ov = ctx_->overset();
    if (ov && !ov->solving() && io::v2412Dialect()) {
        // v2412 overset: psi*p and the difference are field results, each
        // interpolated at the acceptors.
        parallel_for(nc, VELA_LAMBDA(label c) { o1[c] = sc[c] * pc[c]; });
        ov->interpolateResult(o1);
        parallel_for(nc, VELA_LAMBDA(label c) { o1[c] = o1[c] - qc[c]; });
        ov->interpolateResult(o1);
    } else {
        parallel_for(nc, VELA_LAMBDA(label c) { o1[c] = sc[c] * pc[c] - qc[c]; });
    }
    parallel_for(nb, VELA_LAMBDA(label b) { o2[b] = sb[b] * pb[b] - qb[b]; });
    if (clip)
        thermo_->correctRho(dc, db, rhoMin_, rhoMax_);
    else
        thermo_->correctRho(dc, db, -big, big);
    // v2412 overset: max(rho, rhoMin) and min(rho, rhoMax) are field results,
    // each interpolated at the acceptors (rho += deltaRho is not).
    if (clip && ov && !ov->solving() && io::v2412Dialect() && thermo_->rhoField()) {
        fv::volScalarField& tr = *thermo_->rhoField();
        ov->interpolateResult(tr.internal().data());
        ov->interpolateResult(tr.internal().data());
    }
}

void CompressibleSolver::courantNumberRho(scalar& meanCo, scalar& maxCo) const {
    // compressibleCourantNo.H: sumPhi = surfaceSum(|phi|)/rho.
    const fv::FvView v = ctx_->view();
    const scalar* phi = phi_->values().data();
    const scalar* r = rho_->internal().data();
    // One reduction for the two sums and the maximum (same values).
    const SumsMaxes<2> q = parallel_sum<SumsMaxes<2>>(
        v.m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                const label f = v.m.cellFaces[k];
                s += v.active(f) * absS(phi[f]);
            }
            const scalar sr = s / r[c];
            SumsMaxes<2> e;
            e.v[0] = sr;
            e.v[1] = v.m.V[c];
            e.v[2] = sr / v.m.V[c];
            return e;
        });
    const scalar mx = parallel::max(q.v[2] > 0 ? q.v[2] : scalar(0));
    scalar sums[2] = {q.v[0], q.v[1]};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    maxCo = scalar(0.5) * mx * dt;
    meanCo = scalar(0.5) * (sums[0] / sums[1]) * dt;
    if (meanCo - meanCo != 0 && linalg::trapsFloatingPoint())
        throw std::runtime_error(
            "floating point exception: the Courant number is not finite: the density is zero in some cell, or the flux "
            "is "
            "NaN or infinite (check the initial p and T). FOAM_SIGFPE=false goes on regardless, as in OpenFOAM");
}

void CompressibleSolver::correctTurbulence(bool finalIter) {
    // OpenFOAM 13/14: the models' nu is the thermo's mu/rho.
    if (foundationStress_) {
        fv::volScalarField rhoThermo = scalarTemp(*ctx_, "thermo:rho");
        thermo_->rho(rhoThermo);
        turbulence_->correctViscosity(&rhoThermo);
    } else {
        turbulence_->correctViscosity();
    }
    if (!turbulence_->frozen()) turbulence_->correct(finalIter);
    if (alphat_ && !alphatAtPredict_) updateAlphat();
}

void CompressibleSolver::updateAlphat() {
    // RAS `turbulence off` (v1912, v2412): OpenFOAM's model correct()
    // returns before correctNut, so alphat keeps the value validate() gave
    // it (rho nut/Prt of the start).
    if (alphatEvaluated_ && turbulence_->frozen() && !io::foundationDialect()) return;
    alphatEvaluated_ = true;
    const fv::volScalarField& nut = *turbulence_->findField("nut");
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar Prt = Prt_;
    const scalar* rc = rho_->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* tc = nut.internal().data();
    const scalar* tb = nut.boundary().data();
    const scalar* wp = alphatWallPrt_.data();
    // Jayatilleke wall functions lag the heat flux on the previous wall
    // alphat (OpenFOAM's fixedValue patch keeps it through the assignment).
    Array<scalar> alphaEffPrevB;
    if (!jayatilleke_.empty()) alphaEffPrevB = thermo_->alphaEff(*alphat_).boundary().clone();
    scalar* ac = alphat_->internal().data();
    scalar* ab = alphat_->boundary().data();
    // alphat = rho*nut/Prt; alphatWallFunction faces rho_w*nut_w/Prt_w.
    parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = rc[c] * tc[c] / Prt; });
    parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = rb[b] * tb[b] / (wp[b] > 0 ? wp[b] : Prt); });
    for (const JayatillekePatch& jp : jayatilleke_) alphatJayatillekeWallFunction(jp, alphaEffPrevB);
    for (const AlphatFilmPatch& fp : alphatFilm_) alphatFilmWallFunction(fp);
    // Calculated and wall-function patches keep these values; the others
    // are evaluated (alphat_.correctBoundaryConditions()).
    for (label i = 0; i < alphat_->nPatches(); ++i) models::EddyViscosity::fixAlphatPatchValues(*alphat_, i);
    alphat_->correctBoundaryConditions();
}

void CompressibleSolver::setWallMassTransfer(const Array<scalar>& m) {
    wallMass_ = m.clone();
    if (turbulence_) turbulence_->setWallMassTransfer(wallMass_.data());
}

void CompressibleSolver::alphatFilmWallFunction(const AlphatFilmPatch& fp) {
    const FvMeshView m = ctx_->mesh().view();
    const Patch& p = ctx_->patches()[fp.patchi];
    if (p.size == 0) return;
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const fv::volScalarField* kf = turbulence_->findField("k");
    if (!kf) throw std::runtime_error("alphatFilmWallFunction needs a turbulence model with k");
    const scalar* ki = kf->internal().data();
    const scalar* rb = rho_->boundary().data();
    const scalar* mub = thermo_->mu().boundary().data();
    const scalar* alb = thermo_->alpha().boundary().data();
    const scalar* y = wallY_.data();
    Array<scalar> zero;
    const scalar* mw = wallMass_.data();
    if (wallMass_.size() == 0) {
        zero = Array<scalar>(ctx_->nBoundaryFaces());
        fillArray(zero, zero.size(), scalar(0));
        mw = zero.data();
    }
    const scalar Cmu25 = std::pow(fp.Cmu, scalar(0.25));
    const scalar crit = fp.yPlusCrit, Prt = fp.Prt, kappa = fp.kappa;
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    scalar* ab = alphat_->boundary().data();
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar uTau = Cmu25 * std::sqrt(ki[c]);
            const scalar yPlus = y[b] * uTau / (mub[b] / rb[b]);
            const scalar Pr = mub[b] / alb[b];
            const scalar mStar = mw[b] / (y[b] * uTau);
            scalar factor;
            if (yPlus > crit) {
                const scalar e = std::exp(std::min(scalar(50), crit * mStar * Pr));
                const scalar ratio = yPlus / crit;
                const scalar pw = mStar * Prt / kappa;
                factor = mStar / (e * std::pow(ratio, pw) - scalar(1) + rootVSmall);
            } else {
                const scalar e = std::exp(std::min(scalar(50), yPlus * mStar * Pr));
                factor = mStar / (e - scalar(1) + rootVSmall);
            }
            const scalar alphaEff = m.deltaCoeffs[f] * rb[b] * uTau * factor;
            ab[b] = std::max(alphaEff - alb[b], scalar(0));
        });
}

void CompressibleSolver::alphatJayatillekeWallFunction(const JayatillekePatch& jp, const Array<scalar>& alphaEffB) {
    const FvMeshView m = ctx_->mesh().view();
    const Patch& p = ctx_->patches()[jp.patchi];
    // OpenFOAM 13/14 evaluate this ahead of the momentum predictor, with the
    // thermo's viscosity of that moment (the hydrostatic initialisation or a
    // previous outer iteration has changed the density since nut's update).
    // Every processor does, also one without faces on this patch.
    const fv::volScalarField* nuLam = nullptr;
    if (foundationStress_) {
        fv::volScalarField rhoThermo = scalarTemp(*ctx_, "thermo:rho");
        thermo_->rho(rhoThermo);
        turbulence_->correctViscosity(&rhoThermo);
        nuLam = laminarViscosityField();
    }
    if (p.size == 0) return;
    const label start = p.start, bstart = p.start - m.nInternalFaces;
    const fv::volScalarField& nut = *turbulence_->findField("nut");
    const scalar* rb = rho_->boundary().data();
    const scalar* mub = thermo_->mu().boundary().data();
    const scalar* alb = thermo_->alpha().boundary().data();
    const scalar* hei = thermo_->he().internal().data();
    const scalar* heb = thermo_->he().boundary().data();
    const scalar* nutb = nut.boundary().data();
    const Vec3* Ui = U_->internal().data();
    const Vec3* Ub = U_->boundary().data();
    const scalar* y = wallY_.data();
    const scalar* aEff = alphaEffB.data();
    scalar* yp = yPlusB_.data();
    // y+ of the nut wall function on this patch, else from the wall shear.
    const auto* ev = dynamic_cast<const models::EddyViscosity*>(turbulence_.get());
    if (!ev || !ev->wallFunctionYPlus(jp.patchi, yp)) {
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label f = start + i, b = bstart + i;
                const scalar nu = mub[b] / rb[b];
                const scalar magGradU = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[m.owner[f]]));
                yp[b] = y[b] * std::sqrt((nutb[b] + nu) * magGradU) / nu;
            });
    }
    constexpr scalar vSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
    const scalar Prt = jp.Prt, kappa = jp.kappa, E = jp.E;
    scalar* ab = alphat_->boundary().data();
    if (foundationStress_) {
        // OpenFOAM 13: no heat flux; Pr = rho_w nu_w/alpha_w (nu_w the
        // laminar mu/rhoThermo), alphat_w = alpha_w max(Pr yPlus/T+ - 1, 0)
        // above the thermal sublayer (T+ = Prt (log(E yPlus)/kappa + P)),
        // zero below it.
        const scalar* nub = nuLam->boundary().data();
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                const label b = bstart + i;
                const scalar alphaw = alb[b];
                const scalar Pr = rb[b] * nub[b] / alphaw;
                const scalar Prat = Pr / Prt;
                const scalar yPlus = yp[b];
                const scalar P = jayatillekeP(Prat);
                const scalar yPlusTherm = jayatillekeYPlusTherm(P, Prat, kappa, E);
                scalar at = 0;
                if (yPlus > yPlusTherm) {
                    const scalar Tplus = Prt * (std::log(E * yPlus) / kappa + P);
                    const scalar alphaByAlphaEff = Tplus / Pr / yPlus;
                    const scalar r = scalar(1) / alphaByAlphaEff - scalar(1);
                    at = alphaw * (r > 0 ? r : scalar(0));
                }
                ab[b] = at;
            });
        (void)vSmall;
        return;
    }
    parallel_for(
        p.size, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i, c = m.owner[f];
            const scalar yPlus = yp[b];
            const scalar rhow = rb[b], muw = mub[b], alphaw = alb[b];
            const scalar uTau = yPlus / y[b] * (muw / rhow);
            const scalar magUp = mag(Ui[c] - Ub[b]);
            // Heat flux with the previous wall alphat.
            const scalar qDot = aEff[b] * (heb[b] - hei[c]) * m.deltaCoeffs[f];
            const scalar Pr = muw / alphaw;  // molecular Prandtl number
            const scalar Prat = Pr / Prt;
            const scalar P = jayatillekeP(Prat);
            const scalar yPlusTherm = jayatillekeYPlusTherm(P, Prat, kappa, E);
            scalar alphaEff;
            if (yPlus < yPlusTherm) {
                const scalar A = qDot * rhow * uTau * y[b];
                const scalar B = qDot * Pr * yPlus;
                const scalar C = Pr * scalar(0.5) * rhow * uTau * magUp * magUp;
                alphaEff = A / (B + C + vSmall);
            } else {
                const scalar A = qDot * rhow * uTau * y[b];
                const scalar B = qDot * Prt * (scalar(1) / kappa * std::log(E * yPlus) + P);
                const scalar magUc = uTau / kappa * std::log(E * yPlusTherm) - mag(Ub[b]);
                const scalar C = scalar(0.5) * rhow * uTau * (Prt * magUp * magUp + (Pr - Prt) * magUc * magUc);
                alphaEff = A / (B + C + vSmall);
            }
            const scalar at = alphaEff - alphaw;
            ab[b] = at > 0 ? at : scalar(0);
        });
}

void CompressibleSolver::setRDeltaT() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    const io::Dictionary& d = algorithmDict();
    const scalar maxCo = static_cast<scalar>(d.getOrDefault<double>("maxCo", 0.8));
    const scalar smoothingCoeff = static_cast<scalar>(d.getOrDefault<double>("rDeltaTSmoothingCoeff", 0.02));
    const scalar dampingCoeff = static_cast<scalar>(d.getOrDefault<double>("rDeltaTDampingCoeff", 1.0));
    const double maxDeltaT = d.getOrDefault<double>("maxDeltaT", 1e15);
    const Array<scalar> rDeltaT0 = rDeltaT_.clone();
    const Array<scalar> rDeltaTB0 = rDeltaTField_->boundary().clone();
    // max(1/maxDeltaT, surfaceSum(|phi|)/((2 maxCo) V rho)); transonic also
    // surfaceSum(|phid|)/((2 maxCo) V psi) with phid = interpolate(psi) flux(U).
    std::unique_ptr<fv::surfaceScalarField> phid;
    if (transonic_) {
        const fv::surfaceScalarField psif = fv::fvc::interpolate(thermo_->psi());
        phid = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*U_));
        scalar* pd = phid->values().data();
        const scalar* pf = psif.values().data();
        parallel_for(phid->values().size(), VELA_LAMBDA(label f) { pd[f] = pf[f] * pd[f]; });
    }
    {
        scalar* rd = rDeltaT_.data();
        const scalar* ph = phi_->values().data();
        const scalar* pd = phid ? phid->values().data() : nullptr;
        const scalar* r = rho_->internal().data();
        const scalar* ps = thermo_->psi().internal().data();
        const scalar rMaxDeltaT = static_cast<scalar>(1.0 / maxDeltaT);
        // (OpenFOAM 13 and 14 only)
        const scalar rMinDeltaT = io::foundationDialect() && d.found("minDeltaT")
                                      ? static_cast<scalar>(1.0 / d.get<double>("minDeltaT"))
                                      : std::numeric_limits<scalar>::max();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar sPhi = 0, sPhid = 0;
                for (label j = v.m.cellFaceOffsets[c]; j < v.m.cellFaceOffsets[c + 1]; ++j) {
                    const label f = v.m.cellFaces[j];
                    if (v.active(f) == 0) continue;
                    sPhi += absS(ph[f]);
                    if (pd) sPhid += absS(pd[f]);
                }
                const scalar V = v.m.V[c];
                scalar x = maxS(rMaxDeltaT, sPhi / ((2 * maxCo) * V * r[c]));
                if (pd) x = maxS(x, sPhid / ((2 * maxCo) * V * ps[c]));
                rd[c] = x < rMinDeltaT ? x : rMinDeltaT;
            });
    }
    const auto logScale = [&](const char* what) {
        const scalar* rd = rDeltaT_.data();
        const scalar big = std::numeric_limits<scalar>::max();
        const scalar mx = parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return 1 / rd[c]; }, -big));
        const scalar mn = -parallel::max(parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -(1 / rd[c]); }, -big));
        log_ << what << " = " << num(mn) << ", " << num(mx) << "\n";
    };
    logScale("Flow time scale min/max");
    if (smoothingCoeff < 1) {
        std::vector<scalar> h = rDeltaT_.toHost();
        if (parallel::nRanks() > 1 || ctx.nGhosts() > 0)
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff, ltsProcs_, &ctx.mesh().couplings());
        else
            fv::fvc::smooth(*polyMesh_, h, smoothingCoeff);
        rDeltaT_.assign(h);
    }
    logScale("Smoothed flow time scale min/max");
    // The registered field: boundary = owner value (extrapolatedCalculated),
    // coupled faces interpolated (correctBoundaryConditions).
    const auto toField = [&](bool boundary) {
        rDeltaTField_->setInternal(rDeltaT_);
        rDeltaTField_->updateGhosts();
        if (!boundary) return;
        scalar* ob = rDeltaTField_->boundary().data();
        const scalar* r = rDeltaT_.data();
        const label nInt = v.m.nInternalFaces;
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = r[v.m.owner[nInt + b]]; });
        rDeltaTField_->evaluateCoupled();
    };
    toField(true);
    // Limit the rate of change: the time scale grows by at most a fraction
    // of the old one (from the third step on); the boundary values take the
    // same arithmetic.
    if (dampingCoeff < 1 && time_->timeIndex() > startTimeIndex_ + 1) {
        scalar* rd = rDeltaT_.data();
        const scalar* r0 = rDeltaT0.data();
        const scalar k = 1 - dampingCoeff;
        parallel_for(nc, VELA_LAMBDA(label c) { rd[c] = r0[c] * maxS(rd[c] / r0[c], k); });
        scalar* rb = rDeltaTField_->boundary().data();
        const scalar* b0 = rDeltaTB0.data();
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { rb[b] = b0[b] * maxS(rb[b] / b0[b], k); });
        toField(false);
        logScale("Damped flow time scale min/max");
    }
    // Its face interpolate for ddtCorr.
    rDeltaTf_ = fv::fvc::interpolate(*rDeltaTField_).values().clone();
}

void CompressibleSolver::publishRDeltaT() {
    // The registered field (boundary = owner value, extrapolatedCalculated)
    // and its face interpolate for ddtCorr.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    scalar* o = rDeltaTField_->internal().data();
    scalar* ob = rDeltaTField_->boundary().data();
    const scalar* r = rDeltaT_.data();
    const label nInt = v.m.nInternalFaces;
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = r[c]; });
    parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = r[v.m.owner[nInt + b]]; });
    rDeltaTf_ = fv::fvc::interpolate(*rDeltaTField_).values().clone();
}

namespace {
// S += (a f0 + oc d0) V: the Crank-Nicolson source of ddt(rho, psi), for
// scalar psi only (overloads rather than if constexpr, which CUDA device
// lambdas cannot first-capture in).
VELA_HD inline void crankNicolsonRhoSource(scalar& S, scalar a, scalar f0, scalar oc, scalar d0, scalar V) {
    S += (a * f0 + oc * d0) * V;
}
template <class Type>
VELA_HD inline void crankNicolsonRhoSource(Type&, scalar, const Type&, scalar, scalar, scalar) {}
}  // namespace

void CompressibleSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) { addRhoDdtT(eqn, psi); }

void CompressibleSolver::addRhoDdt(fv::FvMatrix<SymmTensor>& eqn, const fv::VolField<SymmTensor>& psi) {
    addRhoDdtT(eqn, psi);
}

template <class Type>
void CompressibleSolver::addRhoDdtT(fv::FvMatrix<Type>& eqn, const fv::VolField<Type>& psi) {
    const FvMeshView m = ctx_->mesh().view();
    rho0_.ensure0(rho_->internal(), rho_->boundary());
    const std::string term = "ddt(rho," + psi.name() + ")";
    // (a species or turbulence field restarted without its <field>_0, see
    // ddtCoeffs)
    if (psi.nOldTimes() < 2 && time_->timeIndex() >= 2 && time_->timeIndex() == time_->startTimeIndex() + 1 &&
        std::find(restartLazy13_.begin(), restartLazy13_.end(), &psi) == restartLazy13_.end())
        restartLazy13_.push_back(&psi);
    const DdtCoeffs k = ddtCoeffs(term, &psi, {rho_.get(), &psi});
    const bool cn = crankNicolson(term);
    if (k.backward || cn) rho0_.ensure00();
    const bool bw = k.backward;
    const bool mvF = meshMoving();
    const scalar* r = rho_->internal().data();
    const scalar* r0 = rho0_.c0.data();
    const scalar* r00 = bw ? rho0_.c00.data() : r0;
    // psi's old levels (the models store them at the start of each step).
    const Type* f0 = psi.nOldTimes() > 0 ? psi.oldTime().data() : psi.internal().data();
    const Type* f00 = psi.nOldTimes() > 1 ? psi.oldOldTime().data() : f0;
    scalar* D = eqn.ldu().diag().data();
    Type* S = eqn.source().data();
    CnStep st;
    const scalar* d0 = nullptr;
    if constexpr (!std::is_same_v<Type, scalar>) {
        if (cn)
            io::refuse("ddtSchemes", "CrankNicolson for " + term +
                                         " is not implemented (Euler, backward and "
                                         "localEuler are)");
    } else if (cn) {
        CnDdt0<scalar>& z = cnScalar("ddt0(rho," + psi.name() + ")", 0);
        st = cnStep(term, z);
        if (st.evaluate)
            cnAdvance(z.c, ctx_->nCells(), st.rDtCoef0, st.oc, r0, f0, rho0_.c00.data(), f00, st.V0, st.V00);
        d0 = z.c.data();
    }
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            const scalar V = m.V[c];
            if (d0) {  // Crank-Nicolson (scalar fields only)
                D[c] += st.rDtCoef * r[c] * V;
                crankNicolsonRhoSource(S[c], st.rDtCoef * r0[c], f0[c], st.oc, d0[c], st.V0 ? st.V0[c] : V);
                return;
            }
            if (bw && mvF) {
                D[c] += (k.c * k.cell(c)) * r[c] * V;
                S[c] += k.cell(c) * (k.c0 * r0[c] * f0[c] * m.V0[c] - k.c00 * r00[c] * f00[c] * m.V00[c]);
            } else if (bw) {
                D[c] += (k.c * k.cell(c)) * r[c] * V;
                S[c] += k.cell(c) * V * (k.c0 * r0[c] * f0[c] - k.c00 * r00[c] * f00[c]);
            } else {
                D[c] += k.cell(c) * r[c] * V;
                S[c] += k.cell(c) * r0[c] * f0[c] * m.V0[c];
            }
        });
}

void CompressibleSolver::writeFieldsRho() {
    mem::synchronize();
    case_.setTimePrecision(time_->control().timePrecision);
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<io::FieldData> data;
    data.push_back(toFieldData(*U_, Udata_));
    data.push_back(toFieldData(*p_, pdata_));
    if (uThermo14_) {
        // OpenFOAM 14 XiFluid writes T.u, T.b and b (no mixture T).
        data.push_back(uThermo14_->TwriteData());
        data.push_back(bThermo14_->TwriteData());
        data.push_back(toFieldData(*b14_, b14Data_));
        for (const thermo::FluidThermo* t : {uThermo14_.get(), bThermo14_.get()})
            for (label i = 0; i < t->nSpecies(); ++i) data.push_back(toFieldData(t->Y(i), t->Ydata(i)));
    } else {
        data.push_back(thermo_->TwriteData());
    }
    // The buoyant solvers write p (not rho).
    if (buoyant_) {
        data.push_back(toFieldData(*pt_, ptData_));
        // OpenFOAM 13's fluid module writes its density field as well.
        if (io::foundationCompressibleForms() && rhoIO_)
            data.push_back(rhoFromFile_ ? toFieldData(*rho_, rhoData_) : toFieldData(*rho_, dimensions(1, -3, 0)));
        // chtMultiRegionFoam and chtMultiRegionSimpleFoam (v1912, v2412,
        // v2606) write each fluid region's rho (AUTO_WRITE, never read);
        // buoyantSimpleFoam and buoyantPimpleFoam do not.
        else if (!io::foundationCompressibleForms() && !setup_.region.empty() && rhoIO_)
            data.push_back(toFieldData(*rho_, dimensions(1, -3, 0)));
    } else if (writeRho_ && (rhoIO_ || io::foundationCompressibleForms())) {
        // (OpenFOAM 13's fluid modules write their density field.)
        data.push_back(rhoFromFile_ ? toFieldData(*rho_, rhoData_) : toFieldData(*rho_, dimensions(1, -3, 0)));
    }
    if (writePhi_) data.push_back(toFieldData(*phi_, dimensions(1, 0, -1)));
    for (auto& f : turbulence_->writeData()) data.push_back(std::move(f));
    if (alphat_) data.push_back(toFieldData(*alphat_, alphatData_));
    if (lts_) data.push_back(toFieldData(*rDeltaTField_, dimensions(0, 0, -1)));
    if (dpdt_ && thermo_->dpdt() && meshDynamic() && (!io::foundationCompressibleForms() || foundationReadDpdt()))
        data.push_back(toFieldData(*dpdt_, dimensions(1, -1, -3)));
    // Mass fractions of a multi-component mixture.
    for (label i = 0; i < thermo_->nSpecies(); ++i)
        if (!chemistry_ || chemistry_->reducedActive(i)) data.push_back(toFieldData(thermo_->Y(i), thermo_->Ydata(i)));
    if (chemistry_ && chemistry_->tdac()) {
        // TDAC's TabulationResults (calculated, boundary values 0).
        fv::volScalarField tr(*ctx_, "TabulationResults", scalar(0), "calculated");
        tr.internal().assign(chemistry_->tabulationResults());
        data.push_back(toFieldData(tr, dimensions(0, 0, 0)));
    }
    addWriteData(data);
    if (extraWrite_) extraWrite_(data);
    // Option fields (rotorDisk force per unit volume: [kg/m^2/s^2] here).
    for (const fv::volVectorField* f : fvOptions_->outputFields())
        data.push_back(toFieldData(*f, dimensions(1, -2, -2)));
    for (auto& f : fvOptions_->writeData()) data.push_back(std::move(f));
    appendMeshMotionData(data);
    if (io::foundationDialect() && transient_ && !mrf_->empty() && !meshDynamic()) {
        // fvc::correctRhoUf after the step: the normal part is the absolute
        // mass flux phi + interpolate(rho)*(Omega x r).Sf.
        const label nf = ctx_->nFaces();
        Array<scalar> abs(nf);
        {
            scalar* a0 = abs.data();
            parallel_for(nf, VELA_LAMBDA(label f) { a0[f] = 0; });
        }
        mrf_->makeAbsolute(abs);
        const fv::surfaceScalarField rf = fv::fvc::interpolate(*rho_);
        {
            const scalar* r = rf.values().data();
            const scalar* ph = phi_->values().data();
            scalar* a0 = abs.data();
            parallel_for(nf, VELA_LAMBDA(label f) { a0[f] = ph[f] + r[f] * a0[f]; });
        }
        const Array<Vec3> ruf = mrfRhoUf(rho_->internal().data(), rho_->boundary().data(), U_->internal().data(),
                                         U_->boundary().data(), abs.data());
        data.push_back(toFieldData(*ctx_, "rhoUf", ruf, dimensions(1, -2, -1)));
        if (schemes_.ddt("ddt(rho," + U_->name() + ")").kind == fv::DdtScheme::Kind::backward && U0_.has0 &&
            mrfP0_.size() == nf) {
            const Array<Vec3> ruf0 =
                mrfRhoUf(rho0_.c0.data(), rho0_.b0.data(), U0_.c0.data(), U0_.b0.data(), mrfP0_.data());
            data.push_back(toFieldData(*ctx_, "rhoUf_0", ruf0, dimensions(1, -2, -1)));
        }
    }
    appendOldTimeData(data);
    if (functionObjects_) {
        for (auto& f : functionObjects_->writeData()) data.push_back(std::move(f));
    }
    if (radiation_) {
        for (auto& f : radiation_->writeData()) data.push_back(std::move(f));
    } else {
        for (auto& f : Radiation::inactiveWriteData(*ctx_)) data.push_back(std::move(f));
    }
    ctx_->registry().appendObjectFieldData(data);
    std::vector<const io::FieldData*> ptrs;
    for (const auto& f : data) ptrs.push_back(&f);
    case_.writeTime(time_->value(), ptrs, time_->timeIndex(), time_->deltaT(), time_->writtenDeltaT0());
    writeMovedPoints();
    writeRefinedMesh();
    writeLayerMesh();
    writeMeshToMeshMesh();
    if (radiation_) radiation_->writeFiles(case_.dir() + "/" + time_->timeName(), case_.control().writePrecision);
    if (baffleRegion_) baffleRegion_->write(time_->value(), time_->timeIndex(), time_->deltaT());
    fvOptions_->write(case_.dataDir() + "/" + time_->timeName());
    // Objects the boundary conditions keep (a thermalShell's shell, v2412
    // velocityFilmShell films).
    ctx_->registry().writeObjects(case_.dataDir() + "/" + time_->timeName(), time_->timeName(),
                                  case_.control().writePrecision);
    case_.purgeOldTimes();
    const auto t1 = std::chrono::steady_clock::now();
    writeSeconds_ += std::chrono::duration<double>(t1 - t0).count();
    if (profile_) resetProfileMark();
}

// ============================================================== moving mesh

void CompressibleSolver::setupMeshMotionRho() {
    if (!transient_) {
        // overRhoSimpleFoam: the mesh moves once, before the fields exist;
        // there is no face momentum.
        setupMeshMotion();
        return;
    }
    if (lts_) io::refuse("dynamicMesh", "local time stepping on a moving mesh is not supported yet");
    if (!jayatilleke_.empty())
        io::refuse("dynamicMesh", "compressible::alphatJayatillekeWallFunction on a moving mesh is not supported yet");
    // Crank-Nicolson as well in rhoPimpleFoam. Its mesh flux
    // (fvc::meshPhi) follows ddt(rho,U) in the solver and ddt(U) in the
    // movingWallVelocity patches, sharing one meshPhiCN_0: the two must
    // agree.
    const bool cnOk = crankNicolsonOnMovingMesh() && !refinement_;
    for (const std::string& term : {std::string("ddt(rho)"), std::string("ddt(rho,U)"), std::string("ddt(p)"),
                                    std::string("ddt(rho,K)"), "ddt(rho," + thermo_->he().name() + ")"}) {
        const fv::DdtScheme::Kind kind = schemes_.ddt(term).kind;
        const bool bwOk = kind == fv::DdtScheme::Kind::backward && !refinement_ && !ctx_->overset();
        if (kind != fv::DdtScheme::Kind::Euler && !bwOk && !(cnOk && kind == fv::DdtScheme::Kind::CrankNicolson))
            io::refuse("dynamicMesh", "ddtSchemes " + term +
                                          ": only Euler, backward (without refinement or overset) and "
                                          "CrankNicolson (rhoPimpleFoam without refinement) are supported "
                                          "on a moving mesh so far");
    }
    if (cnOk) {
        const fv::DdtScheme a = schemes_.ddt("ddt(rho," + U_->name() + ")");
        const fv::DdtScheme b = schemes_.ddt("ddt(" + U_->name() + ")");
        const bool ca = a.kind == fv::DdtScheme::Kind::CrankNicolson;
        const bool cb = b.kind == fv::DdtScheme::Kind::CrankNicolson;
        if ((ca || cb) && (ca != cb || a.psi != b.psi))
            io::refuse("dynamicMesh",
                       "ddtSchemes ddt(rho,U) and ddt(U) must be the same Crank-Nicolson scheme on a "
                       "moving mesh (they share the mesh flux's time derivative)");
    }
    momentumUf_ = true;
    setupMeshMotion();
    // createRhoUfIfPresent.H: rhoUf from the file, else interpolate(rho*U).
    // OpenFOAM logs the line whether it reads rhoUf or not (not when a
    // refinement rebuilds the solver).
    if (!io::caseOverlay()) log_ << "Constructing face momentum rhoUf\n";
    const bool mappedRhoU = io::caseOverlay() && meshToMesh_ && case_.hasField("rhoU", startTimeName_);
    if (case_.hasField("rhoUf", startTimeName_) && !mappedRhoU) {
        Uf_.assign(readSurfaceVectorValues(*ctx_, case_.readField("rhoUf", startTimeName_)));
    } else {
        const fv::FvView v = ctx_->view();
        fv::volVectorField rhoU(*ctx_, "(rho*U)", Vec3{}, "calculated");
        if (mappedRhoU) {
            const auto m = makeVolField<Vec3>(*ctx_, case_.readField("rhoU", startTimeName_));
            copyCellAndBoundaryValues(*ctx_, rhoU, m);
            mappedRhoU_ = std::make_unique<fv::volVectorField>(*ctx_, "rhoU", Vec3{}, "calculated");
            copyCellAndBoundaryValues(*ctx_, *mappedRhoU_, m);
        } else {
            const scalar* rc = rho_->internal().data();
            const scalar* rb = rho_->boundary().data();
            const Vec3* uc = U_->internal().data();
            const Vec3* ub = U_->boundary().data();
            Vec3* oc = rhoU.internal().data();
            Vec3* ob = rhoU.boundary().data();
            parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
            parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
            rhoU.updateGhosts();
        }
        const auto ri = fv::fvc::interpolate(rhoU);
        const Vec3* rf = ri.values().data();
        Vec3* uf = Uf_.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { uf[f] = v.active(f) != 0 ? rf[f] : Vec3{}; });
    }
    UfOld_ = Uf_.clone();
    // backward: a restart's rhoUf_0 is rhoUf's old level.
    nOldUf_ = 0;
    if (schemes_.ddt("ddt(rho," + U_->name() + ")").kind == fv::DdtScheme::Kind::backward &&
        case_.hasField("rhoUf_0", startTimeName_) && !mappedRhoU) {
        UfOld_.assign(readSurfaceVectorValues(*ctx_, case_.readField("rhoUf_0", startTimeName_)));
        nOldUf_ = 1;
    }
}

Array<Vec3> CompressibleSolver::mrfRhoUf(const scalar* rc, const scalar* rb, const Vec3* uc, const Vec3* ub,
                                         const scalar* flux) const {
    fv::volVectorField rhoU(*ctx_, "(rho*U)", Vec3{}, "calculated");
    Vec3* oc = rhoU.internal().data();
    Vec3* ob = rhoU.boundary().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
    parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
    rhoU.updateGhosts();
    const auto ri = fv::fvc::interpolate(rhoU);
    const fv::FvView v = ctx_->view();
    const FvMeshView mv = ctx_->mesh().view();
    const Vec3* r = ri.values().data();
    Array<Vec3> out(ctx_->nFaces());
    Vec3* o = out.data();
    parallel_for(
        ctx_->nFaces(), VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                o[f] = Vec3{};
                return;
            }
            const Vec3 n = mv.Sf[f] / mv.magSf[f];
            o[f] = r[f] + n * (flux[f] / mv.magSf[f] - dot(n, r[f]));
        });
    return out;
}

bool CompressibleSolver::foundationRestartNotMovingYet() const {
    // OpenFOAM 13/14: fvMesh marks itself moving only when its points first
    // move (reading meshPhi at a restart does not), so fvc::absolute is the
    // identity before the first move of a run and the restart's first
    // divrhoU is that of the relative flux. v1912/v2412 mark the mesh moving
    // when they read meshPhi. A solver rebuilt mid-run (after a topology
    // change) sits on a mesh that has moved. Control:
    // VELA_RESTART_DIVRHOU_ABSOLUTE=1 adds the mesh flux anyway.
    if (!io::foundationDialect() || motionTimeIndex_ >= 0 || io::caseOverlay()) return false;
    const char* e = std::getenv("VELA_RESTART_DIVRHOU_ABSOLUTE");
    return !(e && std::string(e) == "1");
}

void CompressibleSolver::storeDivRhoU() {
    // fvc::div(fvc::absolute(phi, rho, U))
    fv::surfaceScalarField phiAbs(*ctx_, "phiAbs", scalar(0));
    phiAbs.values() = phi_->values().clone();
    if (foundationRestartNotMovingYet()) {
        // fvc::absolute is the identity until the mesh first moves.
    } else if (crankNicolsonMeshPhi()) {
        // Crank-Nicolson: fvc::meshPhi(rho, U) as in the previous time step
        // (rhoPimpleFoam asks before incrementing the time), none before
        // the mesh first moved.
        if (ddtMeshPhiStarted()) {
            const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
            const scalar* rf = rhof.values().data();
            const scalar* m = ddtMeshPhi(time_->timeIndex() - 1).data();
            scalar* ph = phiAbs.values().data();
            parallel_for(phiAbs.values().size(), VELA_LAMBDA(label f) { ph[f] += rf[f] * m[f]; });
        }
    } else if (!(io::foundationDialect() && movesThisRun_ == 0)) {
        // (OpenFOAM 13/14 read a restart's meshPhi but count the mesh as
        // moving only once it has moved: fvc::absolute is phi itself on the
        // first step of a run.)
        makeFluxRelative(phiAbs, -1);
    }
    divRhoU_ = fv::fvc::div(phiAbs).internal().clone();
    // v2412 overset: the fvc::div result is interpolated at the acceptors.
    if (v2412OversetCtx(*ctx_)) ctx_->overset()->interpolate(divRhoU_.data());
}

fv::volScalarField CompressibleSolver::meshPressureWork13() {
    // OpenFOAM 13 isothermalFluid::pressureWork on a moving mesh (e and h):
    // fvc::div(interpolate(rho)*meshPhi(rho, U), p/rho, "div(phi,(p|rho))").
    const fv::FvContext& ctx = *ctx_;
    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
    fv::surfaceScalarField mf(ctx, "meshPhi", scalar(0));
    {
        const scalar* rf = rhof.values().data();
        const scalar* m = ddtMeshPhi().data();  // fvc::meshPhi(rho, U)
        scalar* o = mf.values().data();
        parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = rf[f] * m[f]; });
    }
    fv::volScalarField pByRho = scalarTemp(ctx, "(p|rho)");
    {
        const scalar* pc = pt_->internal().data();
        const scalar* pb = pt_->boundary().data();
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        scalar* oc = pByRho.internal().data();
        scalar* ob = pByRho.boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { oc[c] = pc[c] / rc[c]; });
        parallel_for(
            static_cast<label>(pByRho.boundary().size()),
            VELA_LAMBDA(label b) { ob[b] = rb[b] != 0 ? pb[b] / rb[b] : scalar(0); });
        pByRho.updateGhosts();
    }
    const fv::DivScheme s = schemes_.div("div(phi,(p|rho))");
    const fv::GradScheme g = schemes_.grad(s.interp.gradName.empty() ? "grad((p|rho))" : s.interp.gradName);
    return fv::fvc::div(mf, pByRho, s, g);
}

void CompressibleSolver::makeFluxRelative(fv::surfaceScalarField& phi, scalar sign) {
    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
    const scalar* rf = rhof.values().data();
    const scalar* m = ddtMeshPhi().data();  // fvc::meshPhi(rho, U)
    scalar* ph = phi.values().data();
    if (sign > 0)
        parallel_for(phi.values().size(), VELA_LAMBDA(label f) { ph[f] -= rf[f] * m[f]; });
    else
        parallel_for(phi.values().size(), VELA_LAMBDA(label f) { ph[f] += rf[f] * m[f]; });
}

void CompressibleSolver::correctPhiAfterMotion() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    // OpenFOAM 13/14 with MRF zones (motionCorrector): the MRFnoSlip walls
    // hold the zone's Omega x r, and the corrected flux is made relative to
    // the zones afterwards.
    const bool foundationMrf = io::foundationDialect() && !mrf_->empty();
    if (foundationMrf) mrf_->correctBoundaryVelocity(U);
    // correctUphiBCs(rho, U, phi): on patches where U is fixed, the mass
    // flux of U's (moved) boundary values.
    {
        const Vec3* ub = U.boundary().data();
        const scalar* rb = rho_->boundary().data();
        scalar* ph = phi_->values().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.fixesValue() || pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
            const label s0 = pf.start(), b0 = pf.boundaryStart();
            parallel_for(
                pf.size(), VELA_LAMBDA(label k) { ph[s0 + k] = rb[b0 + k] * dot(ub[b0 + k], v.m.Sf[s0 + k]); });
        }
    }
    // pcorr: zero, fixed where p fixes its value (calculated included),
    // zero gradient elsewhere. v2412 (overBuoyantPimpleDyMFoam) takes the
    // thermodynamic pressure for p_rgh solvers too; OpenFOAM 13
    // (isothermalFluid's moveMesh) takes p_rgh when there is buoyancy.
    // overBuoyantPimpleDyMFoam does so from ESI v2212 (its rewrite).
    const bool thermoP = io::v2412Dialect() || (ctx_->overset() && io::esiSince(2212));
    const fv::volScalarField& pt = pt_ && thermoP ? *pt_ : p;
    std::vector<fv::PatchFieldSpec<scalar>> specs(static_cast<std::size_t>(p.nPatches()));
    for (label i = 0; i < p.nPatches(); ++i) {
        specs[i].fieldName = "pcorr";
        if (pt.patchField(i).fixesValue()) {
            specs[i].type = "fixedValue";
            specs[i].value.assign(1, scalar(0));
        } else if (ctx.patches()[i].type == "overset") {
            // pcorr keeps p's overset patches (a constraint type).
            specs[i].type = "overset";
        } else {
            specs[i].type = "zeroGradient";
        }
    }
    fv::volScalarField pcorr(ctx, "pcorr", std::vector<scalar>(static_cast<std::size_t>(ctx.nCells()), scalar(0)),
                             specs);
    const fv::surfaceScalarField rAUf(ctx, "rAUf", scalar(1));
    const fv::LaplacianScheme lapS =
        schemes_.laplacian(io::foundationDialect() ? "laplacian(rAU,pcorr)" : "laplacian(rAUf,pcorr)");
    const fv::GradScheme gradS = schemes_.grad("grad(pcorr)");
    const std::string ddtKey = "ddt(" + psiName() + ",pcorr)";
    (void)schemes_.ddt(ddtKey);
    const label nNonOrth = algorithmDict().getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    if (crankNicolson(ddtKey)) {
        // ddt0(psi,pcorr) stays zero (pcorr and its old levels are zero);
        // only the coefficient, 1 + ocCoeff after the step that created it,
        // remains.
        const CnDdt0<scalar>& z = cnScalar("ddt0(" + psiName() + ",pcorr)", 0);
        rDt = cnStep(ddtKey, z, false).rDtCoef;
    }
    // backward (v1912/v2412: deltaT0_(vf) goes by the time index, so from the
    // second step the fresh pcorr gets coefft; its old levels are zero, so
    // there is no source). OpenFOAM 13 counts pcorr's own old levels: none.
    if (!io::foundationDialect() && schemes_.ddt(ddtKey).kind == fv::DdtScheme::Kind::backward)
        rDt *= ddtCoeffs(ddtKey).c;
    const scalar* ps = thermo_->psi().internal().data();
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        // fvm::ddt(psi, pcorr) + fvc::div(phi) - fvm::laplacian(rAUf, pcorr) == divrhoU
        // (pcorr's old value is zero).
        fv::fvScalarMatrix E = -fv::fvm::laplacian(rAUf, pcorr, lapS, gradS);
        {
            scalar* D = E.ldu().diag().data();
            parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { D[c] += rDt * ps[c] * v.m.V[c]; });
        }
        // fvc::div(phi) is surfaceIntegrate(phi), never interpolated.
        const fv::volScalarField divPhi = fv::fvc::div(*phi_);
        E.addSource(divPhi.internal(), -1);
        E.setPlainSolve(!pcorrOversetRows_);
        E.addSource(divRhoU_, 1);
        // pcorrFinal on the last non-orthogonal pass (CorrectPhi's
        // pcorr.select(finalNonOrthogonalIter()) in v1912/v2412/v2606;
        // OpenFOAM 13 and 14 keep pcorr), as IncompressibleSolver.
        const bool finalName = nonOrth == nNonOrth &&
                               (!io::foundationDialect() || !case_.fvSolution().subDict("solvers").findEntry("pcorr"));
        logSolve(E.solve(linearSolver(finalName ? "pcorrFinal" : "pcorr")), false);
        if (nonOrth == nNonOrth) {
            const auto fl = E.flux();
            const scalar* b = fl.values().data();
            scalar* ph = phi_->values().data();
            parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { ph[f] += b[f]; });
        }
    }
    // (OpenFOAM 13/14's motionCorrector calls the volumetric
    // MRF.makeRelative(phi_) on this mass flux: the frame flux is taken
    // off without the density.)
    if (foundationMrf) mrf_->makeRelative(*phi_);
}

void CompressibleSolver::correctRhoUf(const std::function<void(Vec3*)>& rhoUPass) {
    const fv::FvView v = ctx_->view();
    fv::volVectorField rhoU(*ctx_, "(rho*U)", Vec3{}, "calculated");
    {
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const Vec3* uc = U_->internal().data();
        const Vec3* ub = U_->boundary().data();
        Vec3* oc = rhoU.internal().data();
        Vec3* ob = rhoU.boundary().data();
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { oc[c] = rc[c] * uc[c]; });
        parallel_for(ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) { ob[b] = rb[b] * ub[b]; });
        if (rhoUPass) rhoUPass(oc);
        rhoU.updateGhosts();
    }
    const auto ri = fv::fvc::interpolate(rhoU);
    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
    const Vec3* u = ri.values().data();
    const scalar* rf = rhof.values().data();
    const scalar* m = ddtMeshPhi().data();  // fvc::absolute(phi, rho, U)
    const scalar* ph = phi_->values().data();
    // OpenFOAM 13/14 with MRF zones (fvc::correctRhoUf(rhoUf, rho, U, phi,
    // MRF)): the flux made absolute to the zones as well.
    Array<scalar> frame;
    if (io::foundationDialect() && !mrf_->empty()) {
        frame = Array<scalar>(v.m.nFaces);
        scalar* fr = frame.data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { fr[f] = 0; });
        mrf_->makeAbsolute(frame);
    }
    const scalar* fr = frame.size() ? frame.data() : nullptr;
    Vec3* uf = Uf_.data();
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                uf[f] = Vec3{};
                return;
            }
            const Vec3 n = v.m.Sf[f] / v.m.magSf[f];
            const scalar phiAbs = ph[f] + rf[f] * m[f] + (fr ? rf[f] * fr[f] : scalar(0));
            uf[f] = u[f] + n * (phiAbs / v.m.magSf[f] - dot(n, u[f]));
        });
}

// ============================================================== rhoSimpleFoam

// OpenFOAM 13 runs steady fluid cases through its PIMPLE loop: the
// thermophysical transport's predict() sets alphat at the start of each
// iteration (from the nut of the previous turbulence correction).
RhoSimpleSolver::RhoSimpleSolver(const std::string& caseDir, std::ostream& log)
    : CompressibleSolver(caseDir, log, "SIMPLE") {
    // (Also OpenFOAM 13's legacy rhoPorousSimpleFoam: predict() first.)
    alphatAtPredict_ = foundationStress_ || io::foundationLegacy();
    fv::setFoundationSteadyRelaxation(io::foundationCompressibleForms());
}

RhoSimpleSolver::RhoSimpleSolver(const std::string& caseDir, std::ostream& log, bool overset)
    : CompressibleSolver(caseDir, log, "SIMPLE", false, "", true, overset, false, overset) {
    alphatAtPredict_ = foundationStress_ || io::foundationLegacy();
    fv::setFoundationSteadyRelaxation(io::foundationCompressibleForms());
}

void RhoSimpleSolver::iterate() {
    clearSolverRecords();
    // The density's old level (used only by the models' time derivatives
    // under a non-steadyState ddt scheme): the density as the previous
    // iteration left it, once something has asked for it.
    rho0_.advance(rho_->internal(), rho_->boundary());
    if (alphatAtPredict_ && alphat_) updateAlphat();
    const io::Dictionary& d = algorithmDict();
    auto UEqn = assembleMomentumRho(false);
    // rhoSimpleFoam always solves the momentum predictor.
    solveMomentum(*UEqn, false);
    // OpenFOAM 13 fluid: K = 0.5|U|^2 after the predictor (its energy
    // equation reads the stored K).
    if (foundationPressureWork_) updateK();
    solveEnergy(false);
    PressureCorrectorOptions o;
    o.consistent = d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    correctPressureRho(*UEqn, o);
    profileMark("pressure correction");
    correctTurbulence(false);
    profileMark("turbulence");
}

bool RhoSimpleSolver::converged() const { return simpleConverged(); }

bool CompressibleSolver::simpleConverged() const {
    const io::Dictionary* rc = algorithmDict().findDict("residualControl");
    if (!rc || residuals_.empty()) return false;
    bool checked = false, achieved = true;
    for (const auto& [field, res] : residuals_) {
        const io::Entry* e = rc->findEntry(field);
        if (!e || !e->isStream()) continue;
        checked = true;
        achieved = achieved && res < rc->get<scalar>(field);
    }
    return checked && achieved;
}

int RhoSimpleSolver::run() {
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    SteadyResidualHistory residualHistory;
    bool met = false, stopped = false;
    while (time_->running()) {
        storePrevIterRho();
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        iterate();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        const bool done = converged();
        residualHistory.record(algorithmDict().findDict("residualControl"), residuals_);
        met = done;
        if (done) {
            log_ << "\nSIMPLE solution converged in " << time_->timeName() << " iterations\n\n";
            time_->forceWrite();
            writeFieldsRho();
        }
        executeFunctionObjects();
        if (stopAfterFunctionObjects(done, [this] { writeFieldsRho(); })) {
            stopped = !done;
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
        if (done) break;
    }
    endFunctionObjects();
    reportNotices(true);
    if (!met && !stopped) residualHistory.report(log_, "system/fvSolution SIMPLE");
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// ============================================================== rhoPimpleFoam

RhoPimpleSolver::RhoPimpleSolver(const std::string& caseDir, std::ostream& log)
    : CompressibleSolver(caseDir, log, "PIMPLE", false, "", true, true, false, false, false, true) {
    refuseTransonicMotion();
    // OpenFOAM 13 fluid: the thermophysical transport's predict() sets
    // alphat at the start of each PIMPLE iteration (from the nut of the
    // previous turbulence correction), so the written alphat lags nut.
    alphatAtPredict_ = foundationStress_;
}

RhoPimpleSolver::RhoPimpleSolver(const std::string& caseDir, std::ostream& log, bool overset)
    : CompressibleSolver(caseDir, log, "PIMPLE", false, "", true, true, false, overset) {
    refuseTransonicMotion();
    // OpenFOAM 13 fluid: the thermophysical transport's predict() sets
    // alphat at the start of each PIMPLE iteration (from the nut of the
    // previous turbulence correction), so the written alphat lags nut.
    alphatAtPredict_ = foundationStress_;
}

void RhoPimpleSolver::refuseTransonicMotion() const {
    if (meshDynamic() && transonic_)
        io::refuse("dynamicMesh", "the transonic pressure equation on a moving mesh is not supported yet");
}

void RhoPimpleSolver::setDeltaT(bool initial, scalar co) { adjustDeltaT(initial, co); }

double CompressibleSolver::chemistryMaxDeltaT() const {
    // OpenFOAM 13's adjustTimeStepToChemistry function object: the
    // smallest deltaTChem of the cells.
    if (!chemistry_ || !chemistry_->on()) return 1e300;
    const io::Dictionary* f = case_.control().dict.findDict("functions");
    if (!f) return 1e300;
    bool listed = false;
    for (const io::Entry* e : f->entries())
        if (e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "adjustTimeStepToChemistry" &&
            e->dict().getOrDefault<bool>("enabled", true))
            listed = true;
    if (!listed) return 1e300;
    return parallel::min(static_cast<double>(chemistry_->minDeltaTChem()));
}

void CompressibleSolver::adjustDeltaT(bool initial, scalar co) {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    if (!adjust) return;
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    // In seconds (a crank-angle engine time converts it, as
    // readEngineTimeControls.H).
    const double maxDeltaT = c.dict.found("maxDeltaT") ? time_->control().maxDeltaT : 1e300;
    const double dt = time_->deltaT();
    if (io::foundationDialect()) {
        // OpenFOAM 13 (foamRun setDeltaT/adjustDeltaT, fluidSolver::maxDeltaT):
        // min(maxDeltaT, maxCo/Co dt, the function objects' maxDeltaT), at
        // most deltaTFactor (1.2) times the last step; before the first
        // step only lowered.
        double lim = maxDeltaT;
        const double maxCo13 = c.dict.found("maxCo") ? maxCo : 1e300;  // OpenFOAM 13: no default
        if (maxCo13 < 1e300 && co > io::openfoamSmall()) lim = std::min(lim, maxCo13 / co * dt);
        lim = std::min(lim, chemistryMaxDeltaT());
        if (functionObjects_) lim = std::min(lim, functionObjects_->maxDeltaT(time_->value(), co, dt));
        if (initial) {
            if (time_->timeIndex() == 0 && lim < 1e150) time_->setDeltaT(std::min(dt, lim));
            return;
        }
        if (lim < 1e150) {
            time_->setDeltaT(std::min(c.dict.getOrDefault<double>("deltaTFactor", 1.2) * dt, lim));
            log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        }
        return;
    }
    if (initial) {
        if (time_->timeIndex() == 0 && co > 1e-15) time_->setDeltaT(std::min(maxCo * dt / co, std::min(dt, maxDeltaT)));
        return;
    }
    const double maxFact = maxCo / (co + 1e-15);
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * dt, maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

void RhoPimpleSolver::step() {
    clearSolverRecords();
    const io::Dictionary& d = algorithmDict();
    // divrhoU on the mesh before the move (rhoPimpleFoam stores it before
    // the time step is set; it does not depend on it).
    // After a refinement the rebuilt solver has the divrhoU of the old mesh,
    // mapped (OpenFOAM computes it before mesh.update()).
    // OpenFOAM 13/14 (isothermalFluid::preSolve) stores divrhoU when correctPhi
    // is on or the mesh has a topology changer (correctPhi || topoChanging()).
    if (meshDynamic() && (d.getOrDefault<bool>("correctPhi", true) || foundationTopoChanging()) &&
        !(topoChanged_ && divRhoUMapped_))
        storeDivRhoU();
    storeOldTimesRho();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    const bool simpleRho = d.getOrDefault<bool>("SIMPLErho", false);
    const bool predictFirst = !alphatAtPredict_ || d.getOrDefault<bool>("transportPredictionFirst", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.simpleRho = simpleRho;
    o.consistent = d.getOrDefault<bool>("consistent", false);
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // readDyMControls.H: correctPhi defaults to on for a moving mesh.
    // OpenFOAM 13/14's motionCorrector: correctPhi || mesh.topoChanged().
    const bool correctPhi =
        meshDynamic() && (d.getOrDefault<bool>("correctPhi", true) || (io::foundationDialect() && topoChanged_));
    const bool moveMeshOuter = meshMoving() && d.getOrDefault<bool>("moveMeshOuterCorrectors", false);
    // OpenFOAM 13 repeats the flux correction after a refinement in every outer corrector.
    const bool topoOuter =
        io::foundationDialect() && topoChanged_ && d.getOrDefault<bool>("moveMeshOuterCorrectors", false);
    if (meshDynamic()) d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    // pimpleControl::loop (v1912), with the PIMPLE residualControl; OpenFOAM
    // Foundation cases: the outerCorrectorResidualControl.
    PimpleResidualControl rc(d, nOuter);
    const io::Dictionary* outerControl =
        io::foundationDialect() ? d.findDict("outerCorrectorResidualControl") : nullptr;
    std::map<std::string, std::size_t> solveIndex;
    bool converged = false;
    for (label outer = 1;; ++outer) {
        if (outer == nOuter + 1) {
            if (rc.active() && nOuter != 1) log_ << "PIMPLE: not converged within " << nOuter << " iterations\n";
            break;
        }
        if (converged) {
            log_ << "PIMPLE: converged in " << outer - 1 << " iterations\n";
            break;
        }
        converged = rc.satisfied(outer, solverPerformance());
        if (outer > 1 && outerCorrectorConverged(outerControl, solveIndex)) converged = true;
        // With refinement the first line comes before the mesh update (run).
        if (outer > 1 || !refinement_) log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = converged || outer == nOuter;
        bool correctedPhi = false;
        if (meshMoving() && (outer == 1 || moveMeshOuter)) {
            moveMesh(correctPhi, final);
            correctedPhi = correctPhi;
            profileMark("mesh motion");
        } else if (topoChanged_ && correctPhi && (outer == 1 || topoOuter)) {
            correctedPhi = true;
            // OpenFOAM 13 (motionCorrector) repeats this in every outer
            // corrector that moves the mesh (moveMeshOuterCorrectors), from
            // the Uf of the previous corrector; v1912/v2412 only once.
            // The mesh was refined: phi from the mapped rhoUf, CorrectPhi.
            correctPhiTopoChange();
            profileMark("mesh motion");
        }
        storePrevIterRho();
        if (outer == 1 && !simpleRho) solveContinuity();
        // OpenFOAM 13 pimple.predictTransport(): only on the first outer
        // iteration unless transportPredictionFirst is off.
        if (alphatAtPredict_ && alphat_ && (outer == 1 || !predictFirst)) updateAlphat();
        // (OpenFOAM 13/14: the predictors after a flux correction take their
        // non-Final settings, foundationPredictorsFinal.)
        const bool finalPredict = final && foundationPredictorsFinal(correctedPhi);
        auto UEqn = assembleMomentumRho(finalPredict);
        if (momentumPredictor) {
            solveMomentum(*UEqn, finalPredict);
            updateK();
        }
        solveEnergy(finalPredict);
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
    topoChanged_ = false;
}

int RhoPimpleSolver::run() {
    scalar mean = 0, co = 0;
    if (!resuming_) {
        if (!lts_) {
            courantNumberRho(mean, co);
            log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
            setDeltaT(true, co);
        }
        log_ << "\nStarting time loop\n\n" << std::flush;
        startFunctionObjects();
    }
    while (resuming_ || time_->running()) {
        if (resuming_) {
            // A solver rebuilt on a refined mesh continues this time step.
            resuming_ = false;
        } else {
            if (lts_) {
                setRDeltaT();
            } else {
                courantNumberRho(mean, co);
                log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
                setDeltaT(false, co);
            }
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            if (refinement_) {
                log_ << "PIMPLE: iteration 1\n";
                if (refineMesh()) return 0;  // rebuilt on the new mesh
            }
            // OpenFOAM 13 swaps meshes before the step (isothermalFluid preSolve).
            if (changeMeshToMesh()) return 0;  // rebuilt on the new mesh
        }
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        step();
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

// ======================================================== rhoPorousSimpleFoam

RhoPorousSimpleSolver::RhoPorousSimpleSolver(const std::string& caseDir, std::ostream& log)
    : RhoSimpleSolver(caseDir, log) {
    // OpenFOAM 13/14 run this as a legacy application with its own energy
    // equation, fvc::div(phi, Ekp) for e as in v1912, not the fluid module's
    // pressure work (OpenFOAM 14 cases come here in the Foundation dialect).
    foundationPressureWork_ = false;
    // IOporosityModelList: constant/porosityProperties (optional).
    const std::string path = optionsHost_->dir("constant") + "/porosityProperties";
    porosityHost_ = std::make_unique<fv::OptionsHost>(*optionsHost_);
    porosityHost_->rho = rho_.get();
    porosityHost_->mu = &thermo_->mu();
    porosityHost_->thermo = thermo_.get();
    if (std::filesystem::exists(path)) {
        io::ParseOptions po;
        po.caseDir = caseDir;
        porosityDict_ = io::readDictionary(path, po);
        io::notices().watch(porosityDict_, "constant/porosityProperties");
        log_ << "Creating porosity model list from porosityProperties\n\n";
        for (const io::Entry* e : porosityDict_.entries()) {
            if (!e->isDict()) continue;
            e->markUsed();
            const io::Dictionary& d = e->dict();
            bool active = true;
            d.readIfPresent("active", active);
            log_ << "Porosity region " << e->keyword() << ":\n    selecting model: " << d.get<std::string>("type")
                 << "\n";
            if (!active) {
                log_ << "    inactive\n";
                continue;
            }
            zones_.push_back(fv::makePorosityZone(e->keyword(), d, *porosityHost_));
        }
    }
    for (const auto& o : fvOptions_->options()) {
        if (o->applyToField(p_->name()) >= 0)
            io::refuse("fvOptions",
                       "fvOptions on the pressure equation of rhoPorousSimpleFoam cases are not supported yet");
    }
    if (!zones_.empty()) {
        algorithmDict().readIfPresent("nUCorrectors", nUCorr_);
        implicit_ = nUCorr_ > 0;
        log_ << (implicit_ ? "Using pressure implicit porosity\n" : "Using pressure explicit porosity\n");
    }
}

RhoPorousSimpleSolver::~RhoPorousSimpleSolver() = default;

void RhoPorousSimpleSolver::addMomentumResistance(fv::fvVectorMatrix& UEqn) {
    if (!implicit_) {
        for (auto& z : zones_) z->addSup(*rho_, UEqn, 0);
        return;
    }
    // TU = tensor(I)*UEqn.A() plus the zones' resistance; the matrix itself
    // is left as it is (before fvOptions.constrain, as OpenFOAM).
    const label nc = ctx_->nCells();
    const Array<scalar> A = UEqn.A();
    TU_ = Array<Tensor>(nc);
    {
        const scalar* pa = A.data();
        Tensor* t = TU_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { t[c] = Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1} * pa[c]; });
    }
    for (auto& z : zones_) z->addResistance(*rho_, *U_, TU_);
    // trTU = inv(TU). Its boundary values are inv(I*A) of the face cells:
    // OpenFOAM's tensor(I)*A has calculated patches holding I*A of the
    // extrapolated A, to which the resistance is not added. (OpenFOAM's
    // field inv also handles tensors with an empty direction; the
    // diagonal here is at least A > 0, so that never applies.)
    if (!trTU_) trTU_ = std::make_unique<fv::volTensorField>(*ctx_, "rAU", Tensor{}, "calculated");
    {
        const FvMeshView mv = ctx_->mesh().view();
        const label nInt = mv.nInternalFaces;
        const scalar* pa = A.data();
        const Tensor* t = TU_.data();
        Tensor* ri = trTU_->internal().data();
        Tensor* rb = trTU_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ri[c] = inv(t[c]); });
        parallel_for(
            ctx_->nBoundaryFaces(),
            VELA_LAMBDA(label b) { rb[b] = inv(Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1} * pa[mv.owner[nInt + b]]); });
    }
}

void RhoPorousSimpleSolver::correctVelocityImplicit(fv::fvVectorMatrix& UEqn) {
    fv::volVectorField& U = *U_;
    const label nc = ctx_->nCells();
    const auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + p_->name() + ")"));
    const Vec3* g = gradp.internal().data();
    const Tensor* r = trTU_->internal().data();
    for (label k = 0; k < nUCorr_; ++k) {
        const Array<Vec3> H = UEqn.H();
        const Vec3* h = H.data();
        Vec3* u = U.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = dot(r[c], h[c] - g[c]); });
    }
    U.correctBoundaryConditions();
    fvOptions_->correct(U);
    profileMark("momentum solve");
}

void RhoPorousSimpleSolver::iterate() {
    clearSolverRecords();
    // OpenFOAM 13 (legacy rhoPorousSimpleFoam): thermophysicalTransport->predict().
    if (alphatAtPredict_ && alphat_) updateAlphat();
    const io::Dictionary& d = algorithmDict();
    auto UEqn = assembleMomentumRho(false);
    if (implicit_) {
        correctVelocityImplicit(*UEqn);
    } else {
        solveMomentum(*UEqn, false);
    }
    solveEnergy(false);
    correctPressurePorous(*UEqn, d.getOrDefault<label>("nNonOrthogonalCorrectors", 0));
    profileMark("pressure correction");
    correctTurbulence(false);
    profileMark("turbulence");
}

void RhoPorousSimpleSolver::correctPressurePorous(fv::fvVectorMatrix& UEqn, label nNonOrthCorr) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField& psi = thermo_->psi();

    // rAU = 1/A.
    fv::volScalarField rAU(ctx, "rAU", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // HbyA = constrainHbyA(rAU*H, U, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* hb = HbyA.internal().data();
        if (implicit_) {
            // trTU & H; on the boundary trTU's own values with the
            // extrapolated H.
            const Tensor* ti = trTU_->internal().data();
            const Tensor* tb = trTU_->boundary().data();
            Vec3* hbb = HbyA.boundary().data();
            const label nInt = mv.nInternalFaces;
            parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = dot(ti[c], ph[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { hbb[b] = dot(tb[b], ph[mv.owner[nInt + b]]); });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
            HbyA.correctBoundaryConditions();
        }
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }
    // phiHbyA = flux(rho*HbyA) (v1912); OpenFOAM 13's and 14's legacy
    // rhoPorousSimpleFoam: interpolate(rho)*flux(HbyA). (An OpenFOAM 14 case
    // is read in the Foundation dialect, from its first file, rather than as
    // a legacy one; either way this is the legacy application.)
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    if (io::foundationLegacy() || io::foundationDialect()) {
        const fv::surfaceScalarField fl = fv::fvc::flux(HbyA);
        const fv::surfaceScalarField rf = fv::fvc::interpolate(*rho_);
        const scalar* a = fl.values().data();
        const scalar* r = rf.values().data();
        scalar* o = phiHbyA.values().data();
        parallel_for(static_cast<label>(phiHbyA.values().size()), VELA_LAMBDA(label f) { o[f] = r[f] * a[f]; });
    } else {
        fv::volVectorField rhoHbyA(ctx, "(rho*HbyA)", Vec3{}, "calculated");
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const Vec3* hc = HbyA.internal().data();
        const Vec3* hb = HbyA.boundary().data();
        Vec3* oc = rhoHbyA.internal().data();
        Vec3* ob = rhoHbyA.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * hc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * hb[b]; });
        rhoHbyA.updateGhosts();
        const fv::surfaceScalarField fl = fv::fvc::flux(rhoHbyA);
        linalg::copy(phiHbyA.values().span(), fl.values().cspan());
    }
    if (!mrf_->empty()) mrf_->makeRelative(fv::fvc::interpolate(*rho_), phiHbyA);
    const bool closedVolume = adjustMassFlux(phiHbyA);

    // rho*rAU
    fv::volScalarField rhorAU = scalarTemp(ctx, "(rho*rAU)");
    product(rhorAU, *rho_, rAU);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian((rho*rAU)," + pName + ")");
    // rho*trTU (pressure-implicit porosity)
    std::unique_ptr<fv::volTensorField> rhoTrTU;
    const fv::GradScheme gradPCmpt = schemes_.grad("grad(" + pName + ".component(0))");
    if (implicit_) {
        rhoTrTU = std::make_unique<fv::volTensorField>(ctx, "(rho*rAU)", Tensor{}, "calculated");
        const scalar* rc = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const Tensor* ti = trTU_->internal().data();
        const Tensor* tb = trTU_->boundary().data();
        Tensor* oc = rhoTrTU->internal().data();
        Tensor* ob = rhoTrTU->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = rc[c] * ti[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = rb[b] * tb[b]; });
    }
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= nNonOrthCorr; ++nonOrth) {
        // laplacian(rho*rAU, p) == div(phiHbyA)
        fv::fvScalarMatrix pEqn = implicit_ ? fv::fvm::laplacian(*rhoTrTU, p, lapS, gradP, gradPCmpt)
                                            : fv::fvm::laplacian(rhorAU, p, lapS, gradP);
        pEqn.addSource(divPhiHbyA.internal(), 1);
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(pName)));
        profileMark("pressure solve");
        if (nonOrth == nNonOrthCorr) {
            const auto fl = pEqn.flux();
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] - b[f] : scalar(0); });
        }
    }

    // incompressible/continuityErrs.H on the mass flux.
    {
        const auto contErr = fv::fvc::div(*phi_);
        const scalar* ce = contErr.internal().data();
        const SumsMaxes<3> q = parallel_sum<SumsMaxes<3>>(
            nc, VELA_LAMBDA(label c) {
                SumsMaxes<3> e;
                e.v[0] = mv.V[c];
                e.v[1] = mv.V[c] * absS(ce[c]);
                e.v[2] = mv.V[c] * ce[c];
                return e;
            });
        scalar sums[3] = {q.v[0], q.v[1], q.v[2]};
        parallel::sum(sums, 3);
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const scalar sl = dt * sums[1] / sums[0], gl = dt * sums[2] / sums[0];
        cumulativeContErr_ += gl;
        log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
             << ", cumulative = " << num(cumulativeContErr_) << "\n";
    }
    // p.relax()
    {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", pName, false);
        if (a >= 0 && pPrevIter_.size() == p.internal().size() && pPrevB_.size() == p.boundary().size())
            relaxField(p, pPrevIter_, pPrevB_, static_cast<scalar>(a));
    }
    // U = HbyA - rAU*grad(p)
    {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const scalar* r = rAU.internal().data();
        Vec3* u = U.internal().data();
        if (implicit_) {
            const Tensor* ti = trTU_->internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { u[c] = hb[c] - dot(ti[c], g[c]); });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { u[c] = hb[c] - r[c] * g[c]; });
        }
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }
    const bool pLimited = limitPressure();
    if (closedVolume) {
        // p += (initialMass - domainIntegrate(psi*p))/domainIntegrate(psi)
        fv::volScalarField psiP = scalarTemp(ctx, "(psi*p)");
        product(psiP, psi, p);
        const scalar num1 = domainIntegrate(ctx, psiP.internal().data());
        const scalar den = domainIntegrate(ctx, psi.internal().data());
        const scalar shift = (initialMass_ - num1) / den;
        scalar* pc = p.internal().data();
        scalar* pb = p.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { pc[c] += shift; });
        parallel_for(nb, VELA_LAMBDA(label b) { pb[b] += shift; });
    }
    if (pLimited || closedVolume) p.correctBoundaryConditions();
    rhoFromThermo();
    const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), false);
    if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
        relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
}

// ============================================================== sonicFoam

SonicSolver::SonicSolver(const std::string& caseDir, std::ostream& log, bool movingMesh)
    : CompressibleSolver(caseDir, log, "PIMPLE", false, "", true, movingMesh), dynamicMesh_(movingMesh) {
    // sonicDyMFoam: divrhoU is a temporary; no dp/dt (internal energy).
    writeDivRhoU_ = false;
    dpdt_.reset();
    const thermo::ThermoProperties& tp = thermo_->properties();
    if (!thermo_->psiThermo())
        io::refuse("thermophysicalProperties", "sonicFoam needs type hePsiThermo (the density is psi*p)");
    if (tp.energy != thermo::ThermoProperties::sensibleInternalEnergy)
        io::refuse("thermophysicalProperties",
                   "sonicFoam solves for the internal energy: give energy sensibleInternalEnergy");
    for (const std::string& term :
         std::vector<std::string>{"ddt(rho)", "ddt(rho,U)", "ddt(rho,e)", "ddt(rho,K)", "ddt(" + psiName() + ",p)"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes", "sonicFoam cases support the Euler time derivative only (" + term + ")");
    }
    if (!mrf_->empty()) io::refuse("MRF", "MRF zones in sonicFoam cases are not supported yet");
    for (const auto& o : fvOptions_->options()) {
        if (o->applyToField(p_->name()) >= 0)
            io::refuse("fvOptions", "fvOptions on the pressure equation of sonicFoam cases are not supported yet");
    }
    // sonicFoam never reads rho (it starts from thermo.rho()) and does not
    // write it.
    writeRho_ = false;
    if (rhoFromFile_) {
        rhoFromFile_ = false;
        rhoFromThermo();
        if (!case_.hasField("phi", startTimeName_)) massFluxFromRhoU(*ctx_, *rho_, *U_, *phi_);
        log_ << "Note: sonicFoam does not read " << startTimeName_ << "/rho; rho = thermo.rho()\n";
        io::notices().add(io::Notice{io::NoticeKind::unread, startTimeName_ + "/rho", "",
                                     "sonicFoam starts from thermo.rho() and never reads rho", true});
    }
    const io::ControlDict& c = case_.control();
    if (dynamicMesh_) {
        // readDyMControls.H (moveMeshOuterCorrectors is read, never used).
        const io::Dictionary& d = algorithmDict();
        d.getOrDefault<bool>("correctPhi", true);
        d.getOrDefault<bool>("moveMeshOuterCorrectors", false);
        d.findEntry("checkMeshCourantNo");  // only prints the mesh Courant number
    } else if (c.dict.getOrDefault<bool>("adjustTimeStep", false)) {
        io::notices().ignored(case_.control().dict, "adjustTimeStep",
                              "sonicFoam runs with the fixed deltaT (as OpenFOAM's sonicFoam)");
    }
}

void SonicSolver::correctPressureSonic(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");

    // rho = thermo.rho()
    rhoFromThermo();
    const fv::volScalarField& psi = thermo_->psi();

    // rAU = 1/A.
    fv::volScalarField rAU(ctx, "(1|A(U))", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAU.correctBoundaryConditions();
    }
    // rhorAUf = interpolate(rho*rAU).
    fv::volScalarField rhorAU = scalarTemp(ctx, "(rho*(1|A(U)))");
    product(rhorAU, *rho_, rAU);
    const fv::surfaceScalarField rhorAUf = fv::fvc::interpolate(rhorAU);
    // HbyA = constrainHbyA(rAU*H, U, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
        HbyA.correctBoundaryConditions();
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }
    // phid = interpolate(psi)*(flux(HbyA) + rhorAUf*ddtCorr(rho, U, phi)/interpolate(rho)).
    fv::surfaceScalarField phid(ctx, "phid", scalar(0));
    {
        fv::surfaceScalarField corr(ctx, "ddtCorr", scalar(0));
        addRhoDdtCorr(rhorAUf, corr);
        const fv::surfaceScalarField psif = fv::fvc::interpolate(psi);
        const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
        const fv::surfaceScalarField fluxH = fv::fvc::flux(HbyA);
        const scalar* sf = psif.values().data();
        const scalar* rf = rhof.values().data();
        const scalar* fh = fluxH.values().data();
        const scalar* cr = corr.values().data();
        scalar* pd = phid.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) { pd[f] = v.active(f) > 0 ? sf[f] * (fh[f] + cr[f] / rf[f]) : scalar(0); });
        // sonicDyMFoam: fvc::makeRelative(phid, psi, U).
        if (meshMoving()) {
            const scalar* m = ddtMeshPhi().data();
            parallel_for(nf, VELA_LAMBDA(label f) { pd[f] -= sf[f] * m[f]; });
        }
    }

    // fvm::ddt(psi, p) (Euler): psi's old level is created by this first use.
    psi0_.ensure0(psi.internal(), psi.boundary());
    p0_.ensure0(p.internal(), p.boundary());
    const DdtCoeffs k = ddtCoeffs("ddt(" + psiName() + ",p)");
    const fv::DivScheme phidS = schemes_.div("div(phid," + pName + ")");
    const fv::GradScheme phidG =
        schemes_.grad(phidS.interp.gradName.empty() ? "grad(" + pName + ")" : phidS.interp.gradName);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf," + pName + ")");

    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        // fvm::ddt(psi, p) + fvm::div(phid, p) - fvm::laplacian(rhorAUf, p)
        fv::fvScalarMatrix pEqn = fv::fvm::div(phid, p, phidS, phidG);
        {
            scalar* D = pEqn.ldu().diag().data();
            scalar* S = pEqn.source().data();
            const scalar* ps = psi.internal().data();
            const scalar* ps0 = psi0_.c0.data();
            const scalar* pp0 = p0_.c0.data();
            const scalar rDt = k.rDt;
            // On a moving mesh the old level takes the old volumes.
            const scalar* V0 = meshMoving() ? mv.V0 : mv.V;
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = mv.V[c];
                    D[c] = rDt * ps[c] * V + D[c];
                    S[c] = rDt * ps0[c] * pp0[c] * V0[c] + S[c];
                });
        }
        pEqn -= fv::fvm::laplacian(rhorAUf, p, lapS, gradP);
        const bool finalInner =
            o.finalOuter && o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? b[f] : scalar(0); });
        }
    }

    solveContinuity();
    compressibleContinuityErrors();

    // U = HbyA - rAU*grad(p)
    {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const scalar* r = rAU.internal().data();
        Vec3* u = U.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = hb[c] - r[c] * g[c]; });
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }
    updateK();
    if (meshDynamic()) correctRhoUf();
}

void SonicSolver::step() {
    clearSolverRecords();
    storeOldTimesRho();
    psi0_.advance(thermo_->psi().internal(), thermo_->psi().boundary());
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    // sonicDyMFoam: the mesh moves once per time step, before the
    // continuity equation (the motion solver's non-final settings).
    if (meshMoving()) {
        const bool correctPhi = d.getOrDefault<bool>("correctPhi", true);
        // correctPhi's fvm::ddt(psi, pcorr) creates psi's old level (in the
        // first step: before the energy equation changes psi).
        if (correctPhi) psi0_.ensure0(thermo_->psi().internal(), thermo_->psi().boundary());
        moveMesh(correctPhi, false);
        profileMark("mesh motion");
    }
    solveContinuity();
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const bool final = loop.final;
        storePrevIterRho();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) {
            solveMomentum(*UEqn, final);
            updateK();
        }
        solveEnergy(final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureSonic(*UEqn, o);
            profileMark("pressure correction");
        }
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
    // sonicDyMFoam keeps the rho of the last continuity solve.
    if (!dynamicMesh_) rhoFromThermo();
}

int SonicSolver::run() {
    scalar mean = 0, co = 0;
    if (dynamicMesh_) {
        // compressibleCourantNo.H + setInitialDeltaT.H
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(true, co);
    }
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        if (dynamicMesh_) {
            // sonicDyMFoam: divrhoU on the mesh before the move, the
            // Courant number and the time step, then the time increment.
            if (meshDynamic() && algorithmDict().getOrDefault<bool>("correctPhi", true)) storeDivRhoU();
            courantNumberRho(mean, co);
            log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
            adjustDeltaT(false, co);
        }
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        if (!dynamicMesh_) {
            courantNumberRho(mean, co);
            log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        }
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFieldsRho();
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {  // runTimeControl: write this time and end
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFieldsRho();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// ===================================================== rhoPimpleAdiabaticFoam

RhoPimpleAdiabaticSolver::RhoPimpleAdiabaticSolver(const std::string& caseDir, std::ostream& log)
    : CompressibleSolver(caseDir, log, "PIMPLE", false, "", true, false, false, false, false, false, false,
                         /*validateTurbulence*/ false) {
    const fv::FvContext& ctx = *ctx_;
    if (thermo_->solidThermo())
        io::refuse("thermophysicalProperties", "rhoPimpleAdiabaticFoam needs a fluid thermo (h or e)");
    if (algorithmDict().getOrDefault<bool>("transonic", false))
        io::refuse("PIMPLE", "transonic: not available for rhoPimpleAdiabaticFoam (as OpenFOAM)");
    if (lts_) io::refuse("ddtSchemes", "rhoPimpleAdiabaticFoam has no local time stepping (localEuler)");
    for (const std::string& term :
         std::vector<std::string>{"ddt(rho)", "ddt(rho,U)", "ddt(" + psiName() + ",p)", "ddt(" + U_->name() + ")"}) {
        const auto k = schemes_.ddt(term).kind;
        if (k != fv::DdtScheme::Kind::Euler && k != fv::DdtScheme::Kind::backward)
            io::refuse("ddtSchemes", "rhoPimpleAdiabaticFoam cases support Euler and backward only (" + term + ")");
    }
    for (label i = 0; i < U_->nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = U_->patchField(i);
        const std::string t = pf.type();
        if ((pf.coupled() && t != "processor") || t == "partialSlip" || t == "fixedNormalSlip" || t == "wedge" ||
            t == "directionMixed")
            io::refuse("boundaryField", "U patch " + polyMesh_->patches[static_cast<std::size_t>(i)].name + ": type " +
                                            t + " is not supported in rhoPimpleAdiabaticFoam cases yet");
    }
    for (const auto& o : fvOptions_->options()) {
        if (o->applyToField(p_->name()) >= 0)
            io::refuse("fvOptions",
                       "fvOptions on the pressure equation of rhoPimpleAdiabaticFoam cases are not supported yet");
    }
    // The isentropic reference state, from the equation of state dictionary.
    {
        const io::Dictionary& eos = thermo_->settings().dict.subDict("mixture").subDict("equationOfState");
        bool local = false;
        eos.readIfPresent("local", local);
        if (local)
            io::refuse("thermophysicalProperties",
                       "equationOfState local yes (T0 and p0 from the old time level) is not supported yet");
        T0_ = static_cast<scalar>(eos.get<double>("T0"));
        p0Eos_ = static_cast<scalar>(eos.get<double>("p0"));
    }
    initAdiabaticFluxes();
    // psi = 1/((Cp - Cv) T); its old and old-old levels start equal to it.
    psiA_ = std::make_unique<fv::volScalarField>(scalarTemp(ctx, "psi"));
    {
        Array<scalar> CpC, CpB, CvC, CvB;
        heatCapacities(CpC, CpB, CvC, CvB);
        updatePsi(CpC, CpB, CvC, CvB);
    }
    psiA0_ = psiA_->internal().clone();
    psiA00_ = psiA_->internal().clone();
    // OpenFOAM sets psi's old and old-old levels from T.oldTime() (and its
    // old time), which a restart reads from T_0.
    if (case_.hasField("T_0", startTimeName_)) {
        const fv::volScalarField T0 = makeOldTimeField<scalar>(ctx, case_.readField("T_0", startTimeName_));
        Array<scalar> CpC, CpB, CvC, CvB;
        heatCapacities(CpC, CpB, CvC, CvB);
        psiFromT(T0.internal(), CpC, CvC, psiA0_);
        psiA00_ = psiA0_.clone();
        TOldC_ = T0.internal().clone();
        TOldB_ = T0.boundary().clone();
        hasTOld_ = true;
    }
}

// psi = 1/((Cp - Cv) T) cell by cell (outside the constructor: nvcc needs
// an addressable parent function for a device lambda).
void RhoPimpleAdiabaticSolver::psiFromT(const Array<scalar>& T, const Array<scalar>& Cp, const Array<scalar>& Cv,
                                        Array<scalar>& psi) {
    const label nc = ctx_->nCells();
    const scalar* t0 = T.data();
    const scalar* cp = Cp.data();
    const scalar* cv = Cv.data();
    scalar* o = psi.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = scalar(1) / ((cp[c] - cv[c]) * t0[c]); });
}

void RhoPimpleAdiabaticSolver::initAdiabaticFluxes() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    // phi = (interpolate(rho)*interpolate(U)) & Sf unless read.
    if (!case_.hasField("phi", startTimeName_)) {
        const fv::surfaceScalarField rf = fv::fvc::interpolate(*rho_);
        const fv::surfaceVectorField uf = fv::fvc::interpolate(*U_);
        const scalar* r = rf.values().data();
        const Vec3* u = uf.values().data();
        scalar* ph = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) > 0 ? dot(r[f] * u[f], v.m.Sf[f]) : scalar(0); });
    }
    // phiByRho = phi/interpolate(rho) unless read.
    if (case_.hasField("phiByRho", startTimeName_)) {
        phiByRho_ = std::make_unique<fv::surfaceScalarField>(
            makeSurfaceField(ctx, case_.readField("phiByRho", startTimeName_)));
    } else {
        phiByRho_ = std::make_unique<fv::surfaceScalarField>(ctx, "phiByRho", scalar(0));
        const fv::surfaceScalarField rf = fv::fvc::interpolate(*rho_);
        const scalar* r = rf.values().data();
        const scalar* ph = phi_->values().data();
        scalar* o = phiByRho_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) > 0 ? ph[f] / r[f] : scalar(0); });
    }
    // A restart reads phiByRho's old level as OpenFOAM does (the field's
    // oldTime() comes from phiByRho_0 when the file is there), so the first
    // restarted ddtCorr(U, phiByRho) uses it.
    if (case_.hasField("phiByRho_0", startTimeName_)) {
        pbr0_ = makeSurfaceField(ctx, case_.readField("phiByRho_0", startTimeName_)).values().clone();
        pbr00_ = pbr0_.clone();
        hasPbr0_ = hasPbr00_ = true;
    }
}

void RhoPimpleAdiabaticSolver::heatCapacities(Array<scalar>& CpC, Array<scalar>& CpB, Array<scalar>& CvC,
                                              Array<scalar>& CvB) const {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const thermo::ThermoProperties tp = thermo_->properties();
    CpC.resize(nc);
    CpB.resize(nb);
    const scalar* pc = p_->internal().data();
    const scalar* pb = p_->boundary().data();
    const scalar* Tc = thermo_->T().internal().data();
    const scalar* Tb = thermo_->T().boundary().data();
    scalar* oc = CpC.data();
    scalar* ob = CpB.data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = tp.Cp(pc[c], Tc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = tp.Cp(pb[b], Tb[b]); });
    thermo_->Cv(CvC, CvB);
}

void RhoPimpleAdiabaticSolver::updatePsi(const Array<scalar>& CpC, const Array<scalar>& CpB, const Array<scalar>& CvC,
                                         const Array<scalar>& CvB) {
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* Tc = thermo_->T().internal().data();
    const scalar* Tb = thermo_->T().boundary().data();
    const scalar* cpc = CpC.data();
    const scalar* cpb = CpB.data();
    const scalar* cvc = CvC.data();
    const scalar* cvb = CvB.data();
    scalar* oc = psiA_->internal().data();
    scalar* ob = psiA_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = scalar(1) / ((cpc[c] - cvc[c]) * Tc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = scalar(1) / ((cpb[b] - cvb[b]) * Tb[b]); });
}

void RhoPimpleAdiabaticSolver::addWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*phiByRho_, dimensions(0, 3, -1)));
    // phiByRho_0, which OpenFOAM writes once the old level exists (backward
    // ddt reads it back on a restart).
    if (hasTOld_ && ddtBackward(p_->name())) {
        fv::volScalarField old = scalarTemp(*ctx_, "T_0");
        old.internal() = TOldC_.clone();
        old.boundary() = TOldB_.clone();
        io::DimensionSet dT;
        dT.exponents = {0, 0, 0, 1, 0, 0, 0};
        data.push_back(toFieldData(old, dT));
    }
    if (hasPbr0_ && ddtBackward(U_->name())) {
        fv::surfaceScalarField old(*ctx_, "phiByRho_0");
        old.values() = pbr0_.clone();
        data.push_back(toFieldData(old, dimensions(0, 3, -1)));
    }
}

void RhoPimpleAdiabaticSolver::addDdtCorrPhiByRho(const fv::surfaceScalarField& rhorAUf,
                                                  const fv::surfaceScalarField& rhof, fv::surfaceScalarField& phiHbyA) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    const fv::volVectorField& U = *U_;
    // phiByRho's old level is created by this first use.
    if (!hasPbr0_) {
        pbr0_ = phiByRho_->values().clone();
        hasPbr0_ = true;
    }
    U0_.ensure0(U.internal(), U.boundary());
    const std::string term = "ddt(" + U.name() + ")";
    const scalar fixedCoeff = schemes_.ddt(term).ddtPhiCoeff;
    const DdtCoeffs k = ddtCoeffs(term);
    const bool bw = k.backward;
    if (bw) {
        U0_.ensure00();
        if (!hasPbr00_) {
            pbr00_ = pbr0_.clone();
            hasPbr00_ = true;
        }
    }
    const scalar rDt = k.rDt, c0 = k.c0, c00 = k.c00;
    // X = c0 U0 - c00 U00 (backward) or U0 (Euler), cells and boundary.
    // Both are held in cell fields so that the ghosts of coupled and
    // processor faces carry the neighbours' old values.
    fv::volVectorField U0v(ctx, "U0", Vec3{}, "calculated");
    fv::volVectorField Xv(ctx, "ddtCorrX", Vec3{}, "calculated");
    {
        const Vec3* u0 = U0_.c0.data();
        const Vec3* u0b = U0_.b0.data();
        const Vec3* u00 = bw ? U0_.c00.data() : u0;
        const Vec3* u00b = bw ? U0_.b00.data() : u0b;
        Vec3* uc = U0v.internal().data();
        Vec3* ub = U0v.boundary().data();
        Vec3* xc = Xv.internal().data();
        Vec3* xb = Xv.boundary().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                uc[c] = u0[c];
                xc[c] = bw ? c0 * u0[c] - c00 * u00[c] : u0[c];
            });
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                ub[b] = u0b[b];
                xb[b] = bw ? c0 * u0b[b] - c00 * u00b[b] : u0b[b];
            });
    }
    U0v.updateGhosts();
    Xv.updateGhosts();
    // No coupling on the patches where U fixes the value (OpenFOAM 13: on
    // every non-coupled patch).
    const bool foundation = io::foundationDialect();
    const scalar small = scalar(io::openfoamSmall());
    Array<scalar> fixMask(nb);
    {
        scalar* fm = fixMask.data();
        parallel_for(nb, VELA_LAMBDA(label b) { fm[b] = 1; });
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (foundation ? pf.coupled() : !pf.fixesValue()) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label q) { fm[b0 + q] = 0; });
        }
    }
    const scalar* fm = fixMask.data();
    const Vec3* u0 = U0v.internal().data();
    const Vec3* u0b = U0v.boundary().data();
    const Vec3* xc = Xv.internal().data();
    const Vec3* xb = Xv.boundary().data();
    const scalar* p0 = pbr0_.data();
    const scalar* p00 = bw ? pbr00_.data() : p0;
    const scalar* rr = rhorAUf.values().data();
    const scalar* rf = rhof.values().data();
    scalar* ph = phiHbyA.values().data();
    const label nInt = mv.nInternalFaces;
    parallel_for(
        nf, VELA_LAMBDA(label f) {
            if (v.active(f) <= 0) return;
            const Vec3 Sf = mv.Sf[f];
            Vec3 u0f, xf;
            if (f < nInt) {
                const label o = mv.owner[f], n = mv.neighbour[f];
                const scalar w = mv.weights[f];
                u0f = w * (u0[o] - u0[n]) + u0[n];
                xf = w * (xc[o] - xc[n]) + xc[n];
            } else {
                u0f = u0b[f - nInt];
                xf = xb[f - nInt];
            }
            scalar coeff = fixedCoeff;
            if (coeff < 0) {
                const scalar phiCorr = p0[f] - dot(Sf, u0f);
                coeff = scalar(1) - minS(absS(phiCorr) / (absS(p0[f]) + small), scalar(1));
            }
            if (f >= nInt) coeff = fm[f - nInt] > 0 ? coeff : scalar(0);
            const scalar d = bw ? (c0 * p0[f] - c00 * p00[f]) - dot(Sf, xf) : p0[f] - dot(Sf, xf);
            ph[f] = ph[f] + (rr[f] * rf[f]) * ((coeff * rDt) * d);
        });
}

void RhoPimpleAdiabaticSolver::correctPressureAdiabatic(fv::fvVectorMatrix& UEqn, const PressureCorrectorOptions& o) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const FvMeshView& mv = v.m;
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const label nInt = mv.nInternalFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");

    // rAU = 1/A, and A, both extrapolated to the boundary.
    fv::volScalarField rAU(ctx, "(1|A(U))", scalar(0), "zeroGradient");
    fv::volScalarField AU(ctx, "A(U)", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = UEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAU.internal().data();
        scalar* a = AU.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                r[c] = scalar(1) / pa[c];
                a[c] = pa[c];
            });
        rAU.correctBoundaryConditions();
        AU.correctBoundaryConditions();
    }
    // HbyA: a copy of U assigned rAU*H. Fixed-value patches keep U's values,
    // slip and symmetry patches evaluate on the new cell values, the others
    // take rAU*H of their face cell.
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "calculated");
    {
        const Array<Vec3> H = UEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAU.internal().data();
        Vec3* hc = HbyA.internal().data();
        Vec3* hb = HbyA.boundary().data();
        const Vec3* ub = U.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hc[c] = r[c] * ph[c]; });
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.isEmpty() || pf.size() == 0) continue;
            const std::string t = pf.type();
            if (t == "pressureInletOutletVelocity") {
                // directionMixed operator=: valueFraction & refValue +
                // (I - valueFraction) & (rAU*H of the face cell).
                pf.evaluate(hc, hb);
                continue;
            }
            int mode = 0;  // 0: rAU*H, 1: U, 2: symmetry
            if (t == "slip" || t == "symmetry" || t == "symmetryPlane") {
                mode = 2;
            } else if (const auto* mp = dynamic_cast<const fv::MixedPatchField<Vec3>*>(&pf)) {
                mode = mp->kind() == fv::MixedPatchField<Vec3>::Kind::fixedValue ? 1 : 0;
            } else {
                mode = pf.fixesValue() ? 1 : 0;
            }
            const label b0 = pf.boundaryStart(), s0 = pf.start();
            parallel_for(
                pf.size(), VELA_LAMBDA(label q) {
                    const label b = b0 + q, f = s0 + q;
                    const Vec3 iF = hc[mv.owner[f]];
                    if (mode == 1) {
                        hb[b] = ub[b];
                    } else if (mode == 2) {
                        // (iF + transform(I - 2 n n, iF))/2
                        const Vec3 n = mv.Sf[f] / mv.magSf[f];
                        const Tensor T = Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1} - scalar(2) * outer(n, n);
                        hb[b] = (iF + dot(T, iF)) / scalar(2);
                    } else {
                        hb[b] = iF;
                    }
                });
        }
    }
    // Rhie-Chow face fields: rhorAUf = interpolate(rho)/interpolate(A),
    // rhoHbyAf = interpolate(rho)*interpolate(U) + rhorAUf*interpolate(grad(p));
    // on the (non-coupled) boundary rho*rAU and rho*HbyA.
    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
    fv::surfaceScalarField rhorAUf(ctx, "rhorAUf", scalar(0));
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    {
        const fv::surfaceScalarField Af = fv::fvc::interpolate(AU);
        const fv::surfaceVectorField Uf = fv::fvc::interpolate(U);
        const auto gp = fv::fvc::grad(p, gradP);
        const fv::surfaceVectorField gpf = fv::fvc::interpolate(gp);
        const scalar* rf = rhof.values().data();
        const scalar* af = Af.values().data();
        const Vec3* uf = Uf.values().data();
        const Vec3* gf = gpf.values().data();
        const scalar* rb = rho_->boundary().data();
        const scalar* rab = rAU.boundary().data();
        const Vec3* hbb = HbyA.boundary().data();
        scalar* ra = rhorAUf.values().data();
        scalar* ph = phiHbyA.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) <= 0) {
                    ra[f] = 0;
                    ph[f] = 0;
                    return;
                }
                if (f < nInt) {
                    const scalar r = rf[f] / af[f];
                    ra[f] = r;
                    ph[f] = dot(rf[f] * uf[f] + r * gf[f], mv.Sf[f]);
                } else {
                    const label b = f - nInt;
                    ra[f] = rb[b] * rab[b];
                    ph[f] = dot(rb[b] * hbb[b], mv.Sf[f]);
                }
            });
    }
    // + rhorAUf*interpolate(rho)*ddtCorr(U, phiByRho)
    addDdtCorrPhiByRho(rhorAUf, rhof, phiHbyA);
    // + interpolate(rho)*alphaCorr(U, phiByRho): (1 - alpha)(phiByRho_prev -
    // interpolate(U_prev) & Sf), alpha the momentum relaxation factor.
    {
        const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", U.name(), false);
        if (alpha >= 0 && alpha != 1 && UPrevC_.size() == U.internal().size()) {
            const scalar am = static_cast<scalar>(1 - alpha);
            const Vec3* uc = UPrevC_.data();
            const Vec3* ubp = UPrevB_.data();
            const scalar* pp = pbrPrev_.data();
            const scalar* rf = rhof.values().data();
            scalar* ph = phiHbyA.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) <= 0) return;
                    Vec3 u;
                    if (f < nInt) {
                        const label ow = mv.owner[f], n = mv.neighbour[f];
                        const scalar w = mv.weights[f];
                        u = w * (uc[ow] - uc[n]) + uc[n];
                    } else {
                        u = ubp[f - nInt];
                    }
                    ph[f] = ph[f] + rf[f] * (am * (pp[f] - dot(u, mv.Sf[f])));
                });
        }
    }
    if (!mrf_->empty()) mrf_->makeRelative(rhof, phiHbyA);

    // fvm::ddt(psi, p) + fvc::div(phiHbyA) - fvm::laplacian(rhorAUf, p) = 0
    p0_.ensure0(p.internal(), p.boundary());
    const DdtCoeffs k = ddtCoeffs("ddt(" + psiName() + "," + pName + ")");
    if (k.backward) p0_.ensure00();
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rhorAUf," + pName + ")");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= o.nNonOrthCorr; ++nonOrth) {
        const bool finalNonOrth = nonOrth == o.nNonOrthCorr;
        fv::fvScalarMatrix pEqn(p);
        {
            scalar* D = pEqn.ldu().diag().data();
            scalar* S = pEqn.source().data();
            const scalar* ps = psiA_->internal().data();
            const scalar* ps0 = psiA0_.data();
            const scalar* ps00 = psiA00_.data();
            const scalar* pp0 = p0_.c0.data();
            const scalar* pp00 = k.backward ? p0_.c00.data() : pp0;
            const scalar rDt = k.rDt, c = k.c, c0 = k.c0, c00 = k.c00;
            const bool bw = k.backward;
            parallel_for(
                nc, VELA_LAMBDA(label i) {
                    const scalar V = mv.V[i];
                    if (bw) {
                        D[i] = (c * rDt) * ps[i] * V;
                        S[i] = (rDt * V) * (c0 * ps0[i] * pp0[i] - c00 * ps00[i] * pp00[i]);
                    } else {
                        D[i] = rDt * ps[i] * V;
                        S[i] = rDt * ps0[i] * pp0[i] * V;
                    }
                });
        }
        pEqn.addSource(divPhiHbyA.internal(), -1);
        pEqn -= fv::fvm::laplacian(rhorAUf, p, lapS, gradP);
        // pimpleControl::finalInnerIter: the last corrector and
        // non-orthogonal corrector of every outer iteration.
        const bool finalInner = o.finalCorrector && (o.finalOuter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (finalNonOrth) {
            const auto fl = pEqn.flux();
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? a[f] + b[f] : scalar(0); });
        }
    }
    // phiByRho = phi/interpolate(rho)
    {
        const scalar* ph = phi_->values().data();
        const scalar* rf = rhof.values().data();
        scalar* out = phiByRho_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) > 0 ? ph[f] / rf[f] : scalar(0); });
    }

    solveContinuity();
    compressibleContinuityErrors();

    // p.relax()
    {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", pName, o.finalOuter);
        if (a >= 0 && pPrevIter_.size() == p.internal().size() && pPrevB_.size() == p.boundary().size())
            relaxField(p, pPrevIter_, pPrevB_, static_cast<scalar>(a));
    }
    // U = HbyA - rAU*grad(p)
    {
        const auto gp = fv::fvc::grad(p, gradP);
        const Vec3* g = gp.internal().data();
        const Vec3* hb = HbyA.internal().data();
        const scalar* r = rAU.internal().data();
        Vec3* u = U.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { u[c] = hb[c] - r[c] * g[c]; });
        U.correctBoundaryConditions();
        fvOptions_->correct(U);
    }
    // rho = thermo.rho(): psi p with the thermo's psi, after every corrector.
    rhoFromThermo();
}

void RhoPimpleAdiabaticSolver::solveAdiabaticEnergy(bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    // Cp and Cv before the update (OpenFOAM keeps them for psi).
    Array<scalar> CpC, CpB, CvC, CvB;
    heatCapacities(CpC, CpB, CvC, CvB);
    // gamma = Cp/Cv, which must be uniform.
    scalar gmax, gmin;
    {
        const scalar* a = CpC.data();
        const scalar* b = CvC.data();
        const scalar* ab = CpB.data();
        const scalar* bb = CvB.data();
        gmax = maxS(parallel_max<scalar>(
                        nc, VELA_LAMBDA(label c) { return a[c] / b[c]; }, -kGreat),
                    parallel_max<scalar>(nb, VELA_LAMBDA(label c) { return ab[c] / bb[c]; }, -kGreat));
        gmin = -maxS(parallel_max<scalar>(
                         nc, VELA_LAMBDA(label c) { return -(a[c] / b[c]); }, -kGreat),
                     parallel_max<scalar>(nb, VELA_LAMBDA(label c) { return -(ab[c] / bb[c]); }, -kGreat));
    }
    if (absS(gmax - gmin) > scalar(1e-300))
        io::refuse("thermophysicalProperties", "rhoPimpleAdiabaticFoam: gamma not constant in space");
    const scalar gamma = gmax;
    // T = T0 (p/p0)^((gamma - 1)/gamma); he = he(p, T); thermo.correct().
    {
        fv::volScalarField Tn = scalarTemp(ctx, "T");
        const scalar* pc = p_->internal().data();
        const scalar* pb = p_->boundary().data();
        scalar* tc = Tn.internal().data();
        scalar* tb = Tn.boundary().data();
        const scalar ex = (gamma - scalar(1)) / gamma, T0 = T0_, p0 = p0Eos_;
        parallel_for(nc, VELA_LAMBDA(label c) { tc[c] = pow(pc[c] / p0, ex) * T0; });
        parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = pow(pb[b] / p0, ex) * T0; });
        thermo_->setEnergyFrom(Tn);
    }
    thermo_->correct();
    updatePsi(CpC, CpB, CvC, CvB);
    // rho = thermo.rho(); rho.relax()
    rhoFromThermo();
    {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", rho_->name(), finalIter);
        if (a >= 0 && rhoPrevC_.size() == rho_->internal().size())
            relaxField(*rho_, rhoPrevC_, rhoPrevB_, static_cast<scalar>(a));
    }
    {
        const scalar* r = rho_->internal().data();
        const scalar* rb = rho_->boundary().data();
        const scalar mx = maxS(parallel_max<scalar>(
                                   nc, VELA_LAMBDA(label c) { return r[c]; }, -kGreat),
                               parallel_max<scalar>(nb, VELA_LAMBDA(label c) { return rb[c]; }, -kGreat));
        const scalar mn = -maxS(parallel_max<scalar>(
                                    nc, VELA_LAMBDA(label c) { return -r[c]; }, -kGreat),
                                parallel_max<scalar>(nb, VELA_LAMBDA(label c) { return -rb[c]; }, -kGreat));
        log_ << "min/max(rho) = " << num(mn) << ", " << num(mx) << "\n";
    }
}

void RhoPimpleAdiabaticSolver::step() {
    clearSolverRecords();
    storeOldTimesRho();
    psiA00_ = std::move(psiA0_);
    psiA0_ = psiA_->internal().clone();
    TOldC_ = thermo_->T().internal().clone();
    TOldB_ = thermo_->T().boundary().clone();
    hasTOld_ = true;
    if (hasPbr0_) {
        if (hasPbr00_) pbr00_ = std::move(pbr0_);
        pbr0_ = phiByRho_->values().clone();
    }
    const io::Dictionary& d = algorithmDict();
    const label nOuter = std::max<label>(1, d.getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d.getOrDefault<label>("nCorrectors", 1);
    const bool momentumPredictor = d.getOrDefault<bool>("momentumPredictor", true);
    const bool turbFinalOnly = d.getOrDefault<bool>("turbOnFinalIterOnly", true);
    PressureCorrectorOptions o;
    o.transient = true;
    o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    if (nOuter <= 1) solveContinuity();
    OuterLoop loop(*this, d, nOuter);
    while (loop.next()) {
        const bool final = loop.final;
        storePrevIterRho();
        UPrevC_ = U_->internal().clone();
        UPrevB_ = U_->boundary().clone();
        pbrPrev_ = phiByRho_->values().clone();
        auto UEqn = assembleMomentumRho(final);
        if (momentumPredictor) solveMomentum(*UEqn, final);
        o.finalOuter = final;
        for (label corr = 1; corr <= nCorr; ++corr) {
            o.finalCorrector = corr == nCorr;
            correctPressureAdiabatic(*UEqn, o);
            profileMark("pressure correction");
        }
        solveAdiabaticEnergy(final);
        if (!turbFinalOnly || final) correctTurbulence(final);
        profileMark("turbulence");
    }
}

int RhoPimpleAdiabaticSolver::run() {
    scalar mean = 0, co = 0;
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courantNumberRho(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        adjustDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        step();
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

