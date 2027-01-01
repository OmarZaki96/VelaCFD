// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Energy options of the compressible solvers, written from the OpenFOAM
// v1912 user documentation and checked against rhoSimpleFoam and
// rhoPimpleFoam (tests/fvOptions/openfoam_validation.sh):
//
//   limitTemperature            clips the energy to the values of min/max
//                               temperature (correction after the solve)
//   fixedTemperatureConstraint  fixes the energy to that of a temperature
//   buoyancyEnergy              adds rho U.g to the energy equation
//   solidificationMeltingSource melting and solidification of a pure
//                               substance: liquid fraction alpha1 relaxed
//                               towards Tmelt, latent heat on the energy
//                               equation, Carman-Kozeny drag and a
//                               Boussinesq buoyancy on the momentum one
//   effectivenessHeatExchangerSource  heat exchanged with a secondary flow,
//                               from an effectiveness table of the primary
//                               mass flux through a face zone and the
//                               secondary mass flow rate (from the v1912
//                               source, matched to round-off)
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/thermo/thermo_kernels.hpp"

namespace fs = std::filesystem;

namespace vela::fv {

namespace {

using thermo::ThermoProperties;
using MixtureView = thermo::FluidThermo::MixtureView;

// Name of the energy variable from constant/thermophysicalProperties
// ("h" or "e"); refuses cases without one (incompressible solvers).
// With `phase` (Euler-Euler solvers): constant/thermophysicalProperties.<phase>
// and the phase's energy field ("h.<phase>" or "e.<phase>").
std::string energyFieldName(const OptionsHost& host, const std::string& who, const std::string& phase = {}) {
    fs::path f = fs::path(host.dir("constant")) /
                 (phase.empty() ? "thermophysicalProperties" : "thermophysicalProperties." + phase);
    // OpenFOAM Foundation: constant/physicalProperties(.<phase>).
    if (!fs::exists(f) && (io::foundationDialect() || io::foundationLegacy()))
        f = fs::path(host.dir("constant")) / (phase.empty() ? "physicalProperties" : "physicalProperties." + phase);
    if (!fs::exists(f))
        io::refuse("fvOptions", phase.empty() ? who + " acts on the energy equation of the compressible solvers"
                                              : who + ": phase " + phase + ": no " + f.filename().string());
    io::ParseOptions po;
    po.caseDir = host.caseDir;
    const io::Dictionary d = io::readDictionary(f.string(), po);
    const io::Dictionary* tt = d.findDict("thermoType");
    std::string energy;
    if (tt) tt->readIfPresent("energy", energy);
    const std::string he = energy == "sensibleInternalEnergy" ? "e" : "h";
    return phase.empty() ? he : he + "." + phase;
}

// Two overloads (no defaulted phase argument): a defaulted std::string
// temporary bound to a reference parameter trips gcc's -Wdangling-reference
// at every call site that binds the returned reference.
const thermo::FluidThermo& requireThermo(const OptionsHost& host, const std::string& who) {
    if (!host.thermo) io::refuse("fvOptions", who + " acts on the energy equation of the compressible solvers");
    return *host.thermo;
}

const thermo::FluidThermo& requireThermo(const OptionsHost& host, const std::string& who, const std::string& phase) {
    if (phase.empty()) return requireThermo(host, who);
    const thermo::FluidThermo* th = host.phaseThermo ? host.phaseThermo(phase) : nullptr;
    if (!th) io::refuse("fvOptions", who + ": phase " + phase + ": no such phase thermophysical model");
    return *th;
}

// he = clamp(he, HE(p, Tmin), HE(p, Tmax)) on the selected cells.
void limitCellsKernel(scalar* he, const scalar* p, const label* cells, label n, MixtureView mv, scalar Tmin,
                      scalar Tmax) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const ThermoProperties tp = mv.cell(c);
            const scalar lo = tp.HE(p[c], Tmin), hi = tp.HE(p[c], Tmax);
            he[c] = he[c] < lo ? lo : (he[c] > hi ? hi : he[c]);
        });
}

void limitFacesKernel(scalar* hb, const scalar* pb, label b0, label n, MixtureView mv, scalar Tmin, scalar Tmax) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
            const ThermoProperties tp = mv.face(b);
            const scalar lo = tp.HE(pb[b], Tmin), hi = tp.HE(pb[b], Tmax);
            hb[b] = hb[b] < lo ? lo : (hb[b] > hi ? hi : hb[b]);
        });
}

// limitTemperature: min, max [K]; selectionMode all also limits the
// boundary values of non-coupled patches.
class LimitTemperature final : public FvOption {
public:
    LimitTemperature(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        Tmin_ = static_cast<scalar>(coeffs().get<double>("min"));
        Tmax_ = static_cast<scalar>(coeffs().get<double>("max"));
        coeffs().readIfPresent("phase", phase_);
        setFieldNames({energyFieldName(host, type_, phase_)});
    }
    void correct(volScalarField& he) override {
        const thermo::FluidThermo& th = requireThermo(host_, type_, phase_);
        const MixtureView tp = th.mixtureView();
        const volScalarField& p = th.p();
        limitCellsKernel(he.internal().data(), p.internal().data(), sel_.dev.data(), sel_.size(), tp, Tmin_, Tmax_);
        if (sel_.mode != "all") return;
        for (label i = 0; i < he.nPatches(); ++i) {
            const PatchField<scalar>& pf = he.patchField(i);
            // (OpenFOAM leaves the patches that fix their value as they are)
            if (pf.isEmpty() || pf.coupled() || pf.size() == 0 || pf.fixesValue()) continue;
            limitFacesKernel(he.boundary().data(), p.boundary().data(), pf.boundaryStart(), pf.size(), tp, Tmin_,
                             Tmax_);
        }
    }

private:
    CellSelection sel_;
    scalar Tmin_ = 0, Tmax_ = 0;
    std::string phase_;
};

void fixedEnergyMaskKernel(Array<scalar>& mask, Array<scalar>& value, const CellSelection& sel, const scalar* p,
                           MixtureView mv, scalar T) {
    scalar* m = mask.data();
    scalar* vv = value.data();
    const label* cells = sel.dev.data();
    parallel_for(
        mask.size(), VELA_LAMBDA(label c) {
            m[c] = 0;
            vv[c] = 0;
        });
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            m[c] = 1;
            vv[c] = mv.cell(c).HE(p[c], T);
        });
}

void fixedEnergyLookupKernel(Array<scalar>& mask, Array<scalar>& value, const CellSelection& sel, const scalar* p,
                             const scalar* Tf, MixtureView mv) {
    scalar* m = mask.data();
    scalar* vv = value.data();
    const label* cells = sel.dev.data();
    parallel_for(
        mask.size(), VELA_LAMBDA(label c) {
            m[c] = 0;
            vv[c] = 0;
        });
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            m[c] = 1;
            vv[c] = mv.cell(c).HE(p[c], Tf[c]);
        });
}

// OpenFOAM 13 fvMatrix::setValues with a fraction f of the way to the fixed
// value (0 < f < 1): psi = (1 - f) psi + f v, and the diagonal less its
// time-derivative part ddtDiag gains f/(1 - f) of itself, with source the
// same times v. mask/value as fixedEnergy*Kernel.
void partialFixKernel(fvScalarMatrix& eqn, const Array<scalar>& mask, const Array<scalar>& value, scalar f,
                      scalar ddtRDt) {
    const FvView v = eqn.context().view();
    const scalar* m = mask.data();
    const scalar* vv = value.data();
    scalar* psi = eqn.psi().internal().data();
    scalar* d = eqn.ldu().diag().data();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            if (m[c] == 0) return;
            psi[c] = (1 - f) * psi[c] + f * vv[c];
            const scalar coeff = f / (1 - f) * (d[c] - ddtRDt * v.m.V[c]);
            d[c] += coeff;
            src[c] += coeff * vv[c];
        });
}

// fixedTemperatureConstraint: mode uniform (temperature, a Function1 of
// time) or lookup (the temperature field named by T, default "T").
class FixedTemperatureConstraint final : public FvOption {
public:
    FixedTemperatureConstraint(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        mode_ = coeffs().get<std::string>("mode");
        if (mode_ == "uniform") {
            T_ = Function1<scalar>::New("temperature", coeffs());
        } else if (mode_ == "lookup") {
            coeffs().readIfPresent("T", TName_);
        } else {
            throw std::runtime_error(coeffs().path() + "/mode: unknown mode " + mode_ + " (uniform or lookup)");
        }
        if (coeffs().found("phase")) io::refuse("fvOptions", coeffs().path() + "/phase: multiphase thermo");
        setFieldNames({energyFieldName(host, type_)});
        mask_.resize(host.ctx.nCells());
        value_.resize(host.ctx.nCells());
        // OpenFOAM 13: the fraction of the way to the fixed temperature, a
        // Function1 of time (1 fixes it, 0 leaves the equation alone).
        if (coeffs().found("fraction")) {
            fraction_ = Function1<scalar>::New("fraction", coeffs());
            readFractionTerms();
        }
    }
    void constrain(fvScalarMatrix& eqn, label) override {
        const thermo::FluidThermo& th = requireThermo(host_, type_);
        const scalar* p = th.p().internal().data();
        if (mode_ == "uniform") {
            const scalar T = static_cast<scalar>(T_->value(host_.time()));
            fixedEnergyMaskKernel(mask_, value_, sel_, p, th.mixtureView(), T);
        } else {
            const volScalarField* Tf = host_.ctx.registry().scalarField(TName_);
            if (!Tf) throw std::runtime_error(name_ + ": temperature field " + TName_ + " not found");
            fixedEnergyLookupKernel(mask_, value_, sel_, p, Tf->internal().data(), th.mixtureView());
        }
        if (!fraction_) {
            eqn.setValues(mask_, value_);
            return;
        }
        // OpenFOAM 13's thresholds: within rootSmall of 0 or 1.
        const scalar rootSmall =
            std::sqrt(std::numeric_limits<scalar>::epsilon() < 1e-10 ? scalar(1e-15) : scalar(1e-6));
        const scalar f = static_cast<scalar>(fraction_->value(host_.time()));
        if (-rootSmall < f && f < rootSmall) return;
        if (1 - rootSmall < f && f < 1 + rootSmall) {
            eqn.setValues(mask_, value_);
            return;
        }
        const scalar rDt = ddtEuler_ ? static_cast<scalar>(1.0 / host_.ctx.registry().deltaT()) : scalar(0);
        partialFixKernel(eqn, mask_, value_, f, rDt);
    }

private:
    // The part of the diagonal OpenFOAM leaves out of the partial fix: the
    // plain fvm::ddt(he) coefficient (Euler V/deltaT, steadyState none) and
    // (1 - alpha) of it for a relaxed equation (refused here).
    void readFractionTerms() {
        const std::string he = energyFieldName(host_, type_);
        if (!host_.schemes) io::refuse("fvConstraints", name_ + "/fraction: needs the region's fvSchemes");
        const DdtScheme s = host_.schemes->ddt("ddt(" + he + ")");
        if (s.kind != DdtScheme::Kind::Euler && s.kind != DdtScheme::Kind::steadyState)
            io::refuse("ddtSchemes", name_ + "/fraction: a ddt scheme other than Euler or steadyState for " + he);
        ddtEuler_ = s.kind == DdtScheme::Kind::Euler;
        io::ParseOptions po;
        po.caseDir = host_.caseDir;
        const io::Dictionary sol = io::readDictionary(host_.dir("system") + "/fvSolution", po);
        for (bool fin : {false, true}) {
            const double a = relaxFactor(sol, "equations", he, fin);
            if (a > 0 && a != 1)
                io::refuse("fvConstraints", name_ + "/fraction: an under-relaxed " + he + " equation (factor " +
                                                std::to_string(a) + ")");
        }
    }

    CellSelection sel_;
    std::string mode_, TName_ = "T";
    std::unique_ptr<Function1<scalar>> T_;
    std::unique_ptr<Function1<scalar>> fraction_;
    bool ddtEuler_ = true;
    Array<scalar> mask_, value_;
};

// RHS += V rho (U.g) on every cell.
void workOfGravityKernel(fvScalarMatrix& eqn, const Vec3* U, const scalar* rho, Vec3 g) {
    const FvView v = eqn.context().view();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(),
        VELA_LAMBDA(label c) { src[c] += v.m.V[c] * (rho ? rho[c] : scalar(1)) * dot(U[c], g); });
}

// buoyancyEnergy: the work of gravity rho U.g in the energy equation
// (fields: the energy variable; U: the velocity, default "U").
class BuoyancyEnergy final : public FvOption {
public:
    BuoyancyEnergy(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        auto names = coeffs().get<std::vector<std::string>>("fields");
        if (names.size() != 1)
            throw std::runtime_error(coeffs().path() + "/fields: buoyancyEnergy applies to one field");
        setFieldNames(std::move(names));
        coeffs().readIfPresent("U", UName_);
        const fs::path gp = fs::path(host.caseDir) / "constant" / "g";
        if (!fs::exists(gp)) throw std::runtime_error(name_ + ": buoyancyEnergy needs constant/g");
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        const io::Dictionary gd = io::readDictionary(gp.string(), po);
        g_ = options_detail::readDimensionedVector(gd, "value");
    }
    void addSup(fvScalarMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    void apply(fvScalarMatrix& eqn, const scalar* rho) {
        const volVectorField* U = host_.ctx.registry().vectorField(UName_);
        if (!U) throw std::runtime_error(name_ + ": velocity field " + UName_ + " not found");
        workOfGravityKernel(eqn, U->internal().data(), rho, g_);
    }
    std::string UName_ = "U";
    Vec3 g_{0, 0, 0};
};

// RHS += V muEff (dev(twoSymm(gradU)) && gradU), muEff = mu + rho nut.
void dissipationKernel(fvScalarMatrix& eqn, const Tensor* G, const scalar* mu, const scalar* rho, const scalar* nut) {
    const FvView v = eqn.context().view();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const Tensor g = G[c];
            Tensor s = g + transpose(g);
            const scalar t = tr(s) / 3;
            s.xx -= t;
            s.yy -= t;
            s.zz -= t;
            const scalar dd = s.xx * g.xx + s.xy * g.xy + s.xz * g.xz + s.yx * g.yx + s.yy * g.yy + s.yz * g.yz +
                              s.zx * g.zx + s.zy * g.zy + s.zz * g.zz;
            const scalar muEff = mu[c] + (nut ? rho[c] * nut[c] : scalar(0));
            src[c] += v.m.V[c] * muEff * dd;
        });
}

// viscousDissipation: the viscous heating -(devRhoReff && grad(U)) in the
// energy equation (fields: default the energy variable; U: the velocity).
class ViscousDissipation final : public FvOption {
public:
    ViscousDissipation(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        std::vector<std::string> names;
        if (!coeffs().readIfPresent("fields", names)) names = {energyFieldName(host, type_)};
        setFieldNames(std::move(names));
        coeffs().readIfPresent("U", UName_);
    }
    void addSup(fvScalarMatrix&, label) override {
        io::refuse("fvOptions", name_ + ": viscousDissipation is implemented for the compressible solvers only");
    }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override {
        requireThermo(host_, type_);
        const volVectorField* U = host_.ctx.registry().vectorField(UName_);
        if (!U) throw std::runtime_error(name_ + ": velocity field " + UName_ + " not found");
        const GradScheme gs = host_.schemes ? host_.schemes->grad("grad(" + UName_ + ")") : GradScheme{};
        const auto gradU = fvc::grad(*U, gs);
        const volScalarField* nut = host_.nut ? host_.nut() : nullptr;
        dissipationKernel(eqn, gradU.internal().data(), host_.mu->internal().data(), rho.internal().data(),
                          nut ? nut->internal().data() : nullptr);
    }

private:
    std::string UName_ = "U";
};

// solidificationMeltingSource (v1912): once per time step, at the first
// source it adds, alpha1 += relax Cp (T - Tmelt)/L clipped to [0, 1] (Cp
// of the thermo at the current T) and dT = T - Tmelt are updated on the
// selected cells, after alpha1's old level is taken (in a run's first step
// the old level ends up equal to the updated alpha1). Energy:
// eqn -= L fvc::ddt(rho, alpha1). Momentum (Boussinesq, also in the
// density-weighted form): an implicit sink Cu (1 - alpha1)^2/(alpha1^3 + q)
// and the force -rhoRef g beta dT. alpha1 is read from <name>:alpha1 if
// present (else 0) and written with zeroGradient patches.
struct SolidMeltData {
    scalar Tmelt, L, relax, Cu, q, rhoRef, beta;
    Vec3 g;
};

void solidMeltUpdateKernel(scalar* alpha1, scalar* alpha0, scalar* dT, const label* cells, label n,
                           thermo::FluidThermo::MixtureView mv, const scalar* p, const scalar* T, SolidMeltData d,
                           label nc) {
    parallel_for(nc, VELA_LAMBDA(label c) { alpha0[c] = alpha1[c]; });
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar Tc = T[c];
            const scalar Cpc = mv.cell(c).Cp(p[c], Tc);
            const scalar a = alpha1[c] + d.relax * Cpc * (Tc - d.Tmelt) / d.L;
            alpha1[c] = a < scalar(0) ? scalar(0) : (a > scalar(1) ? scalar(1) : a);
            dT[i] = Tc - d.Tmelt;
        });
}

void solidMeltMomentumKernel(fvVectorMatrix& eqn, const scalar* alpha1, const scalar* dT, const label* cells, label n,
                             SolidMeltData d) {
    const FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    Vec3* src = eqn.source().data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar Vc = v.m.V[c];
            const scalar a = alpha1[c];
            const scalar S = -d.Cu * ((scalar(1) - a) * (scalar(1) - a)) / (a * a * a + d.q);
            // OpenFOAM adds V S to the option matrix's diagonal and V Sb to
            // its source, so the momentum equation's right-hand side gets
            // S U - Sb (a sink and, with g downwards, an upward force on
            // warmer cells).
            diag[c] -= Vc * S;
            src[c] -= Vc * (d.rhoRef * d.g * d.beta * dT[i]);
        });
}

// eqn -= L fvc::ddt(rho, alpha1) (Euler) on every cell.
void solidMeltEnergyKernel(fvScalarMatrix& eqn, const scalar* alpha1, const scalar* alpha0, const scalar* rho,
                           const scalar* rho0, scalar L, scalar rDt) {
    const FvView v = eqn.context().view();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar r = rho ? rho[c] : scalar(1);
            const scalar r0 = rho0 ? rho0[c] : r;
            const scalar ddt = rDt * (r * alpha1[c] - r0 * alpha0[c]);
            src[c] -= v.m.V[c] * (L * ddt);
        });
}

class SolidificationMeltingSource final : public FvOption {
public:
    SolidificationMeltingSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        sel_.read(c, host_);
        d_.Tmelt = static_cast<scalar>(c.get<double>("Tmelt"));
        d_.L = static_cast<scalar>(c.get<double>("L"));
        d_.relax = static_cast<scalar>(c.getOrDefault<double>("relax", 0.9));
        const std::string mode = c.get<std::string>("thermoMode");
        if (mode != "thermo")
            io::refuse("fvOptions",
                       c.path() + "/thermoMode " + mode + " (thermo, with the compressible solvers, is supported)");
        d_.rhoRef = static_cast<scalar>(c.get<double>("rhoRef"));
        c.readIfPresent("T", TName_);
        c.readIfPresent("U", UName_);
        for (const char* k : {"Cp", "phi"})
            if (const io::Entry* e = c.findEntry(k)) e->markUsed();
        d_.Cu = static_cast<scalar>(c.getOrDefault<double>("Cu", 100000.0));
        d_.q = static_cast<scalar>(c.getOrDefault<double>("q", 0.001));
        d_.beta = static_cast<scalar>(c.get<double>("beta"));
        // meshObjects::gravity: the case's constant/g (not the region's).
        const fs::path gp = fs::path(host.caseDir) / "constant" / "g";
        if (!fs::exists(gp)) throw std::runtime_error(name_ + ": solidificationMeltingSource needs constant/g");
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        const io::Dictionary gd = io::readDictionary(gp.string(), po);
        d_.g = options_detail::readDimensionedVector(gd, "value");
        setFieldNames({UName_, energyFieldName(host, type_)});

        const label nc = host.ctx.nCells();
        std::vector<scalar> a(static_cast<std::size_t>(nc), scalar(0));
        const fs::path af = fs::path(host.timeDir(host.startTime)) / (name_ + ":alpha1");
        if (fs::exists(af)) {
            io::ParseOptions fo;
            fo.caseDir = host.caseDir;
            const io::FieldData fdata = io::readField(af.string(), nullptr, nullptr, -1, fo);
            const std::vector<double> v = fdata.internalValues(static_cast<std::size_t>(nc));
            for (label i = 0; i < nc; ++i) a[static_cast<std::size_t>(i)] = static_cast<scalar>(v[i]);
        }
        alpha1_.assign(a);
        alpha0_ = alpha1_.clone();
        fillArray(dT_, sel_.size(), scalar(0));
    }
    void addSup(fvScalarMatrix& eqn, label) override { energy(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { energy(eqn, &rho); }
    void addSup(fvVectorMatrix& eqn, label) override {
        update();
        solidMeltMomentumKernel(eqn, alpha1_.data(), dT_.data(), sel_.dev.data(), sel_.size(), d_);
    }
    void addSup(const volScalarField&, fvVectorMatrix& eqn, label fieldi) override { addSup(eqn, fieldi); }
    std::vector<io::FieldData> writeData() const override {
        io::FieldData out;
        out.name = name_ + ":alpha1";
        out.className = "volScalarField";
        out.nComponents = 1;
        out.internalUniform = false;
        for (scalar x : alpha1_.toHost()) out.internal.push_back(static_cast<double>(x));
        const auto& patches = host_.ctx.patches();
        const PolyMesh& pm = host_.polyMesh;
        for (std::size_t i = 0; i < patches.size(); ++i) {
            io::PatchFieldData pd;
            pd.name = patches[i].name;
            // Constraint patches keep their own type (reconstructPar reads
            // the processors' files); a processor patch writes the value of
            // its face cells (alpha1 is zero-gradient).
            pd.type = isConstraintPatchType(patches[i].type) ? patches[i].type : "zeroGradient";
            if (patches[i].type == "processor" || patches[i].type == "processorCyclic") {
                const Patch& pp = pm.patches[i];
                pd.hasValue = true;
                pd.valueUniform = false;
                for (label k = 0; k < pp.size; ++k)
                    pd.value.push_back(
                        out.internal[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pp.start + k)])]);
            }
            out.patches.push_back(std::move(pd));
        }
        return {out};
    }

private:
    void update() {
        const long long ti = host_.ctx.registry().timeIndex();
        if (ti == curTimeIndex_) return;
        const thermo::FluidThermo& th = requireThermo(host_, type_);
        const volScalarField* T = host_.ctx.registry().scalarField(TName_);
        if (!T) throw std::runtime_error(name_ + ": temperature field " + TName_ + " not found");
        solidMeltUpdateKernel(alpha1_.data(), alpha0_.data(), dT_.data(), sel_.dev.data(), sel_.size(),
                              th.mixtureView(), th.p().internal().data(), T->internal().data(), d_, host_.ctx.nCells());
        // v1912: the first oldTime() creates the old level, but the field
        // keeps its construction time index, so the ddt's oldTime() of the
        // same step stores the updated alpha1 as the old level again: no
        // latent heat in the first step of a run.
        if (curTimeIndex_ < 0) alpha0_ = alpha1_.clone();
        curTimeIndex_ = ti;
    }
    void energy(fvScalarMatrix& eqn, const volScalarField* rho) {
        update();
        if (!host_.schemes) throw std::runtime_error(name_ + ": no discretisation schemes");
        const DdtScheme s =
            host_.schemes->ddt("ddt(" + (rho ? rho->name() : std::string("rho")) + "," + name_ + ":alpha1)");
        if (s.kind == DdtScheme::Kind::steadyState) return;
        if (s.kind != DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes", name_ +
                                         ": fvc::ddt(rho, alpha1) with a ddt scheme other than Euler or "
                                         "steadyState");
        const scalar rDt = static_cast<scalar>(1.0 / host_.ctx.registry().deltaT());
        const scalar* r0 = rho && host_.rhoOld ? host_.rhoOld() : nullptr;
        solidMeltEnergyKernel(eqn, alpha1_.data(), alpha0_.data(), rho ? rho->internal().data() : nullptr, r0, d_.L,
                              rDt);
    }

    CellSelection sel_;
    SolidMeltData d_{};
    std::string TName_ = "T", UName_ = "U";
    Array<scalar> alpha1_, alpha0_, dT_;
    long long curTimeIndex_ = -1;
};

// VoFSolidificationMeltingSource (v1912, compressibleInterFilmFoam only):
// once per time step, at the first source it adds, the solid fraction of the
// first phase alphaSolid = min(relax alpha1 alphaSolidT(T) + (1 - relax)
// alphaSolid, alpha1) on the selected cells, after its old level is taken
// (in a run's first step the old level ends up equal to the updated field,
// as solidificationMeltingSource). Energy (T): eqn += L/Cp1 fvc::ddt(rho,
// alphaSolid) on every cell (Cp1: the first phase's). Momentum (also in the
// density-weighted form): the implicit sink Cu alphaSolid^2/((1 -
// alphaSolid)^3 + q). alphaSolid is alpha.<phase1>.solid, read if present
// and written with zero-gradient patches.
struct VoFMeltData {
    scalar Cu, q;
};

void vofMeltMomentumKernel(fvVectorMatrix& eqn, const scalar* aS, const label* cells, label n, VoFMeltData d) {
    const FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar af = scalar(1) - aS[c];
            const scalar S = d.Cu * ((scalar(1) - af) * (scalar(1) - af)) / (af * af * af + d.q);
            // OpenFOAM subtracts V S from the option matrix's diagonal: the
            // momentum equation's right-hand side gets -S U.
            diag[c] += v.m.V[c] * S;
        });
}

// eqn += L/Cp1 fvc::ddt(rho, alphaSolid) (Euler) on every cell.
void vofMeltEnergyKernel(fvScalarMatrix& eqn, const scalar* aS, const scalar* aS0, const scalar* rho,
                         const scalar* rho0, const scalar* cp, scalar L, scalar rDt) {
    const FvView v = eqn.context().view();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar r = rho ? rho[c] : scalar(1);
            const scalar r0 = rho0 ? rho0[c] : r;
            const scalar ddt = rDt * (r * aS[c] - r0 * aS0[c]);
            src[c] += v.m.V[c] * (L / cp[c] * ddt);
        });
}

class VoFSolidificationMeltingSource final : public FvOption {
public:
    VoFSolidificationMeltingSource(std::string name, std::string type, const io::Dictionary& dict,
                                   const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        sel_.read(c, host_);
        alphaSolidT_ = Function1<scalar>::New("alphaSolidT", c);
        L_ = static_cast<scalar>(options_detail::readDimensionedScalar(c, "L"));
        relax_ = static_cast<scalar>(c.getOrDefault<double>("relax", 0.9));
        d_.Cu = static_cast<scalar>(c.getOrDefault<double>("Cu", 100000.0));
        d_.q = static_cast<scalar>(c.getOrDefault<double>("q", 0.001));
        setFieldNames({"U", "T"});
    }
    void bind(const VoFMeltingBinding& b) {
        b_ = b;
        if (!b_.alpha1 || !b_.thermo1 || !b_.T) throw std::runtime_error(name_ + ": incomplete VoF binding");
        fieldName_ = b_.alpha1->name() + ".solid";
        const label nc = host_.ctx.nCells();
        std::vector<scalar> a(static_cast<std::size_t>(nc), scalar(0));
        const fs::path af = fs::path(host_.timeDir(host_.startTime)) / fieldName_;
        if (fs::exists(af)) {
            io::ParseOptions fo;
            fo.caseDir = host_.caseDir;
            const io::FieldData fdata = io::readField(af.string(), nullptr, nullptr, -1, fo);
            const std::vector<double> v = fdata.internalValues(static_cast<std::size_t>(nc));
            for (label i = 0; i < nc; ++i) a[static_cast<std::size_t>(i)] = static_cast<scalar>(v[i]);
        }
        aS_.assign(a);
        aS0_ = aS_.clone();
    }
    void addSup(fvScalarMatrix& eqn, label) override { energy(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { energy(eqn, &rho); }
    void addSup(fvVectorMatrix& eqn, label) override {
        update();
        vofMeltMomentumKernel(eqn, aS_.data(), sel_.dev.data(), sel_.size(), d_);
    }
    // The momentum source is not density-weighted (Boussinesq).
    void addSup(const volScalarField&, fvVectorMatrix& eqn, label fieldi) override { addSup(eqn, fieldi); }
    std::vector<io::FieldData> writeData() const override {
        if (fieldName_.empty()) return {};
        io::FieldData out;
        out.name = fieldName_;
        out.className = "volScalarField";
        out.nComponents = 1;
        out.internalUniform = false;
        for (scalar x : aS_.toHost()) out.internal.push_back(static_cast<double>(x));
        const auto& patches = host_.ctx.patches();
        for (std::size_t i = 0; i < patches.size(); ++i) {
            io::PatchFieldData pd;
            pd.name = patches[i].name;
            pd.type = isConstraintPatchType(patches[i].type) ? patches[i].type : "zeroGradient";
            out.patches.push_back(std::move(pd));
        }
        return {out};
    }

private:
    void requireBound() const {
        if (!b_.alpha1)
            io::refuse("fvOptions", name_ +
                                        ": VoFSolidificationMeltingSource is an option of "
                                        "compressibleInterFilmFoam only");
    }
    void update() {
        requireBound();
        const long long ti = host_.ctx.registry().timeIndex();
        if (ti == curTimeIndex_) return;
        aS0_ = aS_.clone();
        // alphaSolidT is a Function1 of T: evaluated on the host.
        std::vector<scalar> a = aS_.toHost();
        const std::vector<scalar> T = b_.T->internal().toHost();
        const std::vector<scalar> a1 = b_.alpha1->internal().toHost();
        for (label c : sel_.cells) {
            const std::size_t k = static_cast<std::size_t>(c);
            const scalar x = relax_ * a1[k] * alphaSolidT_->value(T[k]) + (scalar(1) - relax_) * a[k];
            a[k] = x < a1[k] ? x : a1[k];
        }
        aS_.assign(a);
        // v1912: the first oldTime() keeps the construction time index, so
        // the ddt's oldTime() of the same step takes the updated field as
        // the old level: no latent heat in the first step of a run.
        if (curTimeIndex_ < 0) aS0_ = aS_.clone();
        curTimeIndex_ = ti;
    }
    void energy(fvScalarMatrix& eqn, const volScalarField* rho) {
        update();
        const FvSchemes* sch = b_.schemes ? b_.schemes : host_.schemes;
        if (!sch) throw std::runtime_error(name_ + ": no discretisation schemes");
        const DdtScheme s = sch->ddt("ddt(" + (rho ? rho->name() : std::string("rho")) + "," + fieldName_ + ")");
        if (s.kind == DdtScheme::Kind::steadyState) return;
        if (s.kind != DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes",
                       name_ + ": fvc::ddt(rho, " + fieldName_ + ") with a ddt scheme other than Euler or steadyState");
        Array<scalar> cp, cpb;
        b_.thermo1->Cp(cp, cpb);
        const scalar rDt = static_cast<scalar>(1.0 / host_.ctx.registry().deltaT());
        const scalar* r0 = rho && b_.rhoOld ? b_.rhoOld() : nullptr;
        vofMeltEnergyKernel(eqn, aS_.data(), aS0_.data(), rho ? rho->internal().data() : nullptr, r0, cp.data(), L_,
                            rDt);
    }

    CellSelection sel_;
    std::unique_ptr<Function1<scalar>> alphaSolidT_;
    scalar L_ = 0, relax_ = 0.9;
    VoFMeltData d_{};
    VoFMeltingBinding b_;
    std::string fieldName_;
    Array<scalar> aS_, aS0_;
    long long curTimeIndex_ = -1;
};

// interpolation2DTable<scalar> of v1912 read with the openFoam table reader:
// ( (x ( (y value) ... )) ... ); outOfBounds error, warn (as clamp) or clamp.
class Table2D {
public:
    Table2D() = default;
    Table2D(const io::Dictionary& c, const OptionsHost& host, const std::string& where) {
        const std::string reader = c.getOrDefault<std::string>("readerType", "openFoam");
        if (reader != "openFoam") io::refuse("fvOptions", where + "/readerType " + reader + " (openFoam is supported)");
        const std::string b = c.getOrDefault<std::string>("outOfBounds", "warn");
        if (b == "error")
            error_ = true;
        else if (b != "warn" && b != "clamp")
            throw std::runtime_error(where + "/outOfBounds: unknown bounding " + b + " (error, warn or clamp)");
        std::string file = c.get<std::string>("file");
        for (const std::string v : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
            const auto at = file.find(v);
            if (at != std::string::npos) file.replace(at, v.size(), host.caseDir);
        }
        if (!file.empty() && file[0] != '/') file = host.caseDir + "/" + file;
        read(file);
    }
    // Row lookup at x, then interpolation in y (operator()(x, y) of v1912).
    double operator()(double x, double y) const {
        const std::size_t nX = rows_.size();
        if (nX == 1) return row(rows_.front().second, y);
        std::size_t lo = 0, hi = nX - 1;
        if (x < rows_.front().first) {
            bounds(x);
        } else {
            lo = nX - 1;
            while (lo > 0 && x < rows_[lo].first) --lo;
        }
        if (x > rows_.back().first) {
            bounds(x);
        } else {
            hi = 0;
            while (hi < nX && x > rows_[hi].first) ++hi;
        }
        if (lo == hi) return row(rows_[lo].second, y);
        const double y0 = row(rows_[lo].second, y), y1 = row(rows_[hi].second, y);
        return y0 + (y1 - y0) * (x - rows_[lo].first) / (rows_[hi].first - rows_[lo].first);
    }

private:
    using Row = std::vector<std::pair<double, double>>;
    void bounds(double v) const {
        if (error_) throw std::runtime_error(file_ + ": value (" + std::to_string(v) + ") out of bounds");
    }
    double row(const Row& list, double y) const {
        const std::size_t n = list.size();
        if (n <= 1) return list.front().second;
        if (y < list.front().first) {
            bounds(y);
            return list.front().second;
        }
        if (y >= list.back().first) {
            if (y > list.back().first) bounds(y);
            return list.back().second;
        }
        std::size_t lo = 0, hi = 0;
        for (std::size_t i = 0; i < n; ++i) {
            if (y >= list[i].first) {
                lo = hi = i;
            } else {
                hi = i;
                break;
            }
        }
        if (lo == hi) return list[hi].second;
        return list[lo].second +
               (list[hi].second - list[lo].second) * (y - list[lo].first) / (list[hi].first - list[lo].first);
    }
    void read(const std::string& file) {
        file_ = file;
        std::ifstream in(file);
        if (!in) throw std::runtime_error("cannot read the table file " + file);
        std::stringstream ss;
        ss << in.rdbuf();
        const io::TokenList ts = io::tokenize(ss.str(), file);
        using T = io::Token::Type;
        std::size_t i = 0;
        const auto bad = [&](const std::string& what) {
            return std::runtime_error(file + ": " + what + " (expected ( (x ( (y value) ... )) ... ))");
        };
        const auto open = [&]() {
            if (i < ts.size() && ts[i].type == T::Label) ++i;  // optional list size
            if (!(i < ts.size() && ts[i].type == T::Punctuation && ts[i].punct == '(')) throw bad("missing (");
            ++i;
        };
        const auto close = [&]() { return i < ts.size() && ts[i].type == T::Punctuation && ts[i].punct == ')'; };
        const auto number = [&]() {
            if (i >= ts.size() || (ts[i].type != T::Scalar && ts[i].type != T::Label)) throw bad("expected a number");
            const double v = ts[i].type == T::Scalar ? ts[i].scalarValue : static_cast<double>(ts[i].labelValue);
            ++i;
            return v;
        };
        open();
        while (!close()) {
            open();
            std::pair<double, Row> r;
            r.first = number();
            open();
            while (!close()) {
                open();
                const double y = number();
                const double v = number();
                if (!close()) throw bad("expected ) after (y value)");
                ++i;
                r.second.emplace_back(y, v);
            }
            ++i;
            if (!close()) throw bad("expected ) after a row");
            ++i;
            if (r.second.empty()) throw bad("empty row");
            rows_.push_back(std::move(r));
        }
        if (rows_.empty()) throw std::runtime_error("table read from " + file + " is empty");
        for (std::size_t k = 1; k < rows_.size(); ++k)
            if (rows_[k].first <= rows_[k - 1].first)
                throw std::runtime_error(file + ": out-of-order value " + std::to_string(rows_[k].first));
    }
    std::vector<std::pair<double, Row>> rows_;
    std::string file_;
    bool error_ = false;
};

// Cp of the thermo on cells and boundary faces.
void cpFieldKernel(fv::volScalarField& Cp, const thermo::FluidThermo& th) {
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    const label nc = Cp.context().nCells(), nb = Cp.context().nBoundaryFaces();
    const scalar* pc = th.p().internal().data();
    const scalar* pb = th.p().boundary().data();
    const scalar* Tc = th.T().internal().data();
    const scalar* Tb = th.T().boundary().data();
    scalar* oc = Cp.internal().data();
    scalar* ob = Cp.boundary().data();
    thermo::forThermoCells(
        mv, nc, VELA_LAMBDA(label c, const thermo::ThermoProperties& tp) { oc[c] = tp.Cp(pc[c], Tc[c]); });
    thermo::forThermoFaces(
        mv, 0, nb, VELA_LAMBDA(label b, const thermo::ThermoProperties& tp) { ob[b] = tp.Cp(pb[b], Tb[b]); });
}

// out[k*n + i] = values_k[faces[i]] for the three face fields.
void gatherFacesKernel(Array<scalar>& out, const scalar* a, const scalar* b, const scalar* c, const label* faces,
                       label n) {
    scalar* o = out.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = faces[i];
            o[i] = a[f];
            o[n + i] = b[f];
            o[2 * n + i] = c[f];
        });
}

// out[i] = T[cells[i]], out[n + i] = |U[cells[i]]|.
void gatherCellsKernel(Array<scalar>& out, const scalar* T, const Vec3* U, const label* cells, label n) {
    scalar* o = out.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            o[i] = T[c];
            o[n + i] = mag(U[c]);
        });
}

void addCellSourceKernel(fvScalarMatrix& eqn, const scalar* q, const label* cells, label n) {
    scalar* src = eqn.source().data();
    parallel_for(n, VELA_LAMBDA(label i) { src[cells[i]] += q[i]; });
}

// effectivenessHeatExchangerSource (v1912): the primary flow through the
// face zone (mass flux phi, faces signed by the zone's flipMap) exchanges
// Qt = e(|sum phi|, secondaryMassFlowRate) Cp_mean |sum phi| (T_sec - T_prim)
// with a secondary flow; Cp_mean and T_prim (unless primaryInletT is given)
// are |phi|-weighted means of the linearly interpolated Cp and T on the zone
// faces. Qt is spread over the selected cells with the weights V |U| dT, dT
// the distance of T from the zone's max (heating) or min (cooling). With
// targetQdot the secondary inlet temperature is relaxed towards the target
// every targetQdotCalcInterval time steps (at each source evaluation of such
// a step, and not written, as v1912).
class EffectivenessHeatExchangerSource final : public FvOption {
public:
    EffectivenessHeatExchangerSource(std::string name, std::string type, const io::Dictionary& dict,
                                     const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        sel_.read(c, host_);
        c.readIfPresent("U", UName_);
        c.readIfPresent("T", TName_);
        std::string phiName = "phi";
        c.readIfPresent("phi", phiName);
        if (phiName != "phi")
            io::refuse("fvOptions", c.path() + "/phi " + phiName + " (the solver's phi is supported)");
        const std::string zone = c.get<std::string>("faceZone");
        secondaryMassFlowRate_ = c.get<double>("secondaryMassFlowRate");
        secondaryInletT_ = c.get<double>("secondaryInletT");
        if (c.readIfPresent("primaryInletT", primaryInletT_)) {
            userPrimaryInletT_ = true;
            host.log << type_ << " " << name_
                     << ": \nemploying user-specified primary flow inlet temperature: " << host.num(primaryInletT_)
                     << "\n";
        } else {
            host.log << type_ << " " << name_ << ": \nemploying flux-weighted primary flow inlet temperature\n";
        }
        if (c.readIfPresent("targetQdot", targetQdot_)) {
            targetQdotActive_ = true;
            host.log << "employing target heat rejection of " << host.num(targetQdot_) << "\n";
            c.readIfPresent("targetQdotCalcInterval", targetQdotCalcInterval_);
            if (targetQdotCalcInterval_ <= 0)
                throw std::runtime_error(c.path() + "/targetQdotCalcInterval: must be positive");
            host.log << "updating secondary inlet temperature every " << targetQdotCalcInterval_ << " iterations\n";
            c.readIfPresent("targetQdotRelax", targetQdotRelax_);
            host.log << "temperature relaxation:  " << host.num(targetQdotRelax_) << "\n";
        }
        setFieldNames({energyFieldName(host, type_)});
        eTable_ = Table2D(c, host, c.path());
        setupZone(zone, c.path());
        cellsH_ = sel_.cells;
        const MeshGeometry& g = host.ctx.mesh().hostGeometry();
        cellV_.resize(cellsH_.size());
        for (std::size_t i = 0; i < cellsH_.size(); ++i)
            cellV_[i] = static_cast<double>(g.cellVolumes[static_cast<std::size_t>(cellsH_[i])]);
    }
    void addSup(fvScalarMatrix&, label) override {}
    void addSup(const volScalarField&, fvScalarMatrix& eqn, label) override {
        const thermo::FluidThermo& th = requireThermo(host_, type_);
        const surfaceScalarField* phi = host_.phi ? host_.phi() : nullptr;
        if (!phi) throw std::runtime_error(name_ + ": the solver provides no flux phi");
        const volScalarField* T = host_.ctx.registry().scalarField(TName_);
        if (!T) throw std::runtime_error(name_ + ": temperature field " + TName_ + " not found");
        const volVectorField* U = host_.ctx.registry().vectorField(UName_);
        if (!U) throw std::runtime_error(name_ + ": velocity field " + UName_ + " not found");

        // Zone face sums (in the zone's face order, as v1912).
        const label nf = static_cast<label>(signs_.size());
        double sumPhi = 0, sumMagPhi = 0, CpfMean = 0, primaryInletTfMean = 0;
        // (Filled on every processor, also one without faces of the zone.)
        volScalarField Cp(host_.ctx, "Cp", scalar(0), "calculated");
        cpFieldKernel(Cp, th);
        Cp.updateGhosts();
        if (nf > 0) {
            const surfaceScalarField Cpf = fvc::interpolate(Cp);
            const surfaceScalarField Tf = fvc::interpolate(*T);
            gatherFacesKernel(faceBuf_, phi->values().data(), Cpf.values().data(), Tf.values().data(), faces_.data(),
                              nf);
            const std::vector<scalar> v = faceBuf_.toHost();
            for (label i = 0; i < nf; ++i) {
                const double phii =
                    static_cast<double>(v[static_cast<std::size_t>(i)]) * signs_[static_cast<std::size_t>(i)];
                const double magPhii = std::fabs(phii);
                sumPhi += phii;
                sumMagPhi += magPhii;
                CpfMean += static_cast<double>(v[static_cast<std::size_t>(nf + i)]) * magPhii;
                primaryInletTfMean += static_cast<double>(v[static_cast<std::size_t>(2 * nf + i)]) * magPhii;
            }
        }
        CpfMean = static_cast<double>(parallel::sum(static_cast<scalar>(CpfMean)));
        sumPhi = static_cast<double>(parallel::sum(static_cast<scalar>(sumPhi)));
        sumMagPhi = static_cast<double>(parallel::sum(static_cast<scalar>(sumMagPhi)));
        constexpr double rootVSmall = 1e-150, vSmall = 1e-300;
        CpfMean /= sumMagPhi + rootVSmall;
        double primaryInletT = primaryInletT_;
        if (!userPrimaryInletT_) {
            primaryInletTfMean = static_cast<double>(parallel::sum(static_cast<scalar>(primaryInletTfMean)));
            primaryInletT = primaryInletTfMean / (sumMagPhi + rootVSmall);
        }
        const double effectiveness = eTable_(std::fabs(sumPhi), secondaryMassFlowRate_);
        const double alpha = effectiveness * CpfMean * std::fabs(sumPhi);
        const double Qt = alpha * (secondaryInletT_ - primaryInletT);
        if (targetQdotActive_ && host_.ctx.registry().timeIndex() % targetQdotCalcInterval_ == 0) {
            const double dT = (targetQdot_ - Qt) / (alpha + rootVSmall);
            secondaryInletT_ += targetQdotRelax_ * dT;
        }

        // Cell weights V |U| dT.
        const label n = sel_.size();
        std::vector<double> TC(static_cast<std::size_t>(n)), magU(static_cast<std::size_t>(n));
        if (n > 0) {
            gatherCellsKernel(cellBuf_, T->internal().data(), U->internal().data(), sel_.dev.data(), n);
            const std::vector<scalar> v = cellBuf_.toHost();
            for (label i = 0; i < n; ++i) {
                TC[static_cast<std::size_t>(i)] = static_cast<double>(v[static_cast<std::size_t>(i)]);
                magU[static_cast<std::size_t>(i)] = static_cast<double>(v[static_cast<std::size_t>(n + i)]);
            }
        }
        std::vector<double> dTC(static_cast<std::size_t>(n), 0.0);
        double Tref = 0;
        if (Qt > 0) {
            double m = -1e300;
            for (double t : TC) m = t > m ? t : m;
            Tref = static_cast<double>(parallel::max(static_cast<scalar>(m)));
            for (label i = 0; i < n; ++i) {
                const double d = Tref - TC[static_cast<std::size_t>(i)];
                dTC[static_cast<std::size_t>(i)] = d > 0.0 ? d : 0.0;
            }
        } else {
            double m = 1e300;
            for (double t : TC) m = t < m ? t : m;
            Tref = static_cast<double>(parallel::min(static_cast<scalar>(m)));
            for (label i = 0; i < n; ++i) {
                const double d = TC[static_cast<std::size_t>(i)] - Tref;
                dTC[static_cast<std::size_t>(i)] = d > 0.0 ? d : 0.0;
            }
        }
        double sumWeight = 0;
        for (label i = 0; i < n; ++i) {
            const auto k = static_cast<std::size_t>(i);
            sumWeight += cellV_[k] * magU[k] * dTC[k];
        }
        sumWeight = static_cast<double>(parallel::sum(static_cast<scalar>(sumWeight)));
        if (static_cast<double>(sel_.V) > vSmall && std::fabs(Qt) > vSmall && n > 0) {
            std::vector<scalar> q(static_cast<std::size_t>(n));
            for (label i = 0; i < n; ++i) {
                const auto k = static_cast<std::size_t>(i);
                q[k] = static_cast<scalar>(Qt * cellV_[k] * magU[k] * dTC[k] / (sumWeight + rootVSmall));
            }
            qBuf_.assign(q);
            addCellSourceKernel(eqn, qBuf_.data(), sel_.dev.data(), n);
        }
        host_.log << type_ << ": " << name_ << "\n    Net mass flux [Kg/s]      : " << host_.num(sumPhi)
                  << "\n    Total heat exchange [W] : " << host_.num(Qt)
                  << "\n    Secondary inlet T [K]     : " << host_.num(secondaryInletT_)
                  << "\n    Tref [K]                  : " << host_.num(Tref)
                  << "\n    Effectiveness             : " << host_.num(effectiveness) << "\n\n";
    }

private:
    // v1912 initialise(): internal faces, the faces of non-coupled patches
    // (empty ones skipped), each signed -1 where the zone flips it.
    void setupZone(const std::string& zone, const std::string& where) {
        const io::Zone* z = nullptr;
        for (const auto& fz : host_.extras.faceZones)
            if (fz.name == zone) z = &fz;
        if (!z) {
            std::string list;
            for (const auto& fz : host_.extras.faceZones) list += (list.empty() ? "" : " ") + fz.name;
            throw std::runtime_error(where + "/faceZone: unknown face zone " + zone + " (face zones: " + list + ")");
        }
        const PolyMesh& pm = host_.polyMesh;
        const label nPolyInt = pm.nInternalFaces();
        const label nFvInt = host_.ctx.nInternalFaces();
        std::vector<label> faces;
        for (std::size_t k = 0; k < z->labels.size(); ++k) {
            const label f = z->labels[k];
            const bool flip = k < z->flipMap.size() && z->flipMap[k];
            label fv = -1;
            if (f < nPolyInt) {
                fv = f;
            } else {
                const label pi = pm.whichPatch(f);
                const std::string& pt = host_.extras.patches[static_cast<std::size_t>(pi)].type;
                if (pt == "empty") continue;
                if (host_.ctx.coupledPatch(pi) || pt == "processor" || pt == "processorCyclic" || pt == "cyclic" ||
                    pt == "cyclicAMI" || pt == "cyclicACMI" || pt == "cyclicSlip")
                    io::refuse("fvOptions", where + "/faceZone: face zone " + zone + " has faces on coupled patch " +
                                                host_.extras.patches[static_cast<std::size_t>(pi)].name);
                fv = f - nPolyInt + nFvInt;
            }
            faces.push_back(fv);
            signs_.push_back(flip ? -1.0 : 1.0);
        }
        faces_.assign(faces);
        fillArray(faceBuf_, static_cast<label>(3 * faces.size()), scalar(0));
        fillArray(cellBuf_, 2 * sel_.size(), scalar(0));
    }

    CellSelection sel_;
    std::string UName_ = "U", TName_ = "T";
    double secondaryMassFlowRate_ = 0, secondaryInletT_ = 0, primaryInletT_ = 0;
    bool userPrimaryInletT_ = false, targetQdotActive_ = false;
    double targetQdot_ = 0, targetQdotRelax_ = 0.5;
    label targetQdotCalcInterval_ = 5;
    Table2D eTable_;
    Array<label> faces_;
    std::vector<double> signs_;
    std::vector<label> cellsH_;
    std::vector<double> cellV_;
    Array<scalar> faceBuf_, cellBuf_, qBuf_;
};

}  // namespace

std::unique_ptr<FvOption> makeEnergyOption(const std::string& name, const std::string& type, const io::Dictionary& dict,
                                           const OptionsHost& host) {
    if (type == "limitTemperature") return std::make_unique<LimitTemperature>(name, type, dict, host);
    if (type == "fixedTemperatureConstraint")
        return std::make_unique<FixedTemperatureConstraint>(name, type, dict, host);
    if (type == "buoyancyEnergy") return std::make_unique<BuoyancyEnergy>(name, type, dict, host);
    if (type == "viscousDissipation") return std::make_unique<ViscousDissipation>(name, type, dict, host);
    if (type == "solidificationMeltingSource")
        return std::make_unique<SolidificationMeltingSource>(name, type, dict, host);
    if (type == "VoFSolidificationMeltingSource")
        return std::make_unique<VoFSolidificationMeltingSource>(name, type, dict, host);
    if (type == "effectivenessHeatExchangerSource")
        return std::make_unique<EffectivenessHeatExchangerSource>(name, type, dict, host);
    return nullptr;
}

bool bindVoFSolidificationMelting(FvOption& o, const VoFMeltingBinding& b) {
    auto* m = dynamic_cast<VoFSolidificationMeltingSource*>(&o);
    if (!m) return false;
    m->bind(b);
    return true;
}

}  // namespace vela::fv
