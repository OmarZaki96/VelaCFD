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
#include <filesystem>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace fs = std::filesystem;

namespace vela::fv {

namespace {

using thermo::ThermoProperties;

// Name of the energy variable from constant/thermophysicalProperties
// ("h" or "e"); refuses cases without one (incompressible solvers).
// With `phase` (Euler-Euler solvers): constant/thermophysicalProperties.<phase>
// and the phase's energy field ("h.<phase>" or "e.<phase>").
std::string energyFieldName(const OptionsHost& host, const std::string& who, const std::string& phase = {}) {
    const fs::path f = fs::path(host.dir("constant")) /
                       (phase.empty() ? "thermophysicalProperties" : "thermophysicalProperties." + phase);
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
void limitCellsKernel(scalar* he, const scalar* p, const label* cells, label n, ThermoProperties tp, scalar Tmin,
                      scalar Tmax) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar lo = tp.HE(p[c], Tmin), hi = tp.HE(p[c], Tmax);
            he[c] = he[c] < lo ? lo : (he[c] > hi ? hi : he[c]);
        });
}

void limitFacesKernel(scalar* hb, const scalar* pb, label b0, label n, ThermoProperties tp, scalar Tmin, scalar Tmax) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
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
        const ThermoProperties tp = th.properties();
        const volScalarField& p = th.p();
        limitCellsKernel(he.internal().data(), p.internal().data(), sel_.dev.data(), sel_.size(), tp, Tmin_, Tmax_);
        if (sel_.mode != "all") return;
        for (label i = 0; i < he.nPatches(); ++i) {
            const PatchField<scalar>& pf = he.patchField(i);
            if (pf.isEmpty() || pf.coupled() || pf.size() == 0) continue;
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
                           ThermoProperties tp, scalar T) {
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
            vv[c] = tp.HE(p[c], T);
        });
}

void fixedEnergyLookupKernel(Array<scalar>& mask, Array<scalar>& value, const CellSelection& sel, const scalar* p,
                             const scalar* Tf, ThermoProperties tp) {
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
            vv[c] = tp.HE(p[c], Tf[c]);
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
    }
    void constrain(fvScalarMatrix& eqn, label) override {
        const thermo::FluidThermo& th = requireThermo(host_, type_);
        const scalar* p = th.p().internal().data();
        if (mode_ == "uniform") {
            const scalar T = static_cast<scalar>(T_->value(host_.time()));
            fixedEnergyMaskKernel(mask_, value_, sel_, p, th.properties(), T);
        } else {
            const volScalarField* Tf = host_.ctx.registry().scalarField(TName_);
            if (!Tf) throw std::runtime_error(name_ + ": temperature field " + TName_ + " not found");
            fixedEnergyLookupKernel(mask_, value_, sel_, p, Tf->internal().data(), th.properties());
        }
        eqn.setValues(mask_, value_);
    }

private:
    CellSelection sel_;
    std::string mode_, TName_ = "T";
    std::unique_ptr<Function1<scalar>> T_;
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
        const fs::path af = fs::path(host.dir(host.startTime)) / (name_ + ":alpha1");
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
        for (std::size_t i = 0; i < patches.size(); ++i) {
            io::PatchFieldData pd;
            pd.name = patches[i].name;
            pd.type = patches[i].type == "empty" ? "empty" : "zeroGradient";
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
    return nullptr;
}

}  // namespace vela::fv
