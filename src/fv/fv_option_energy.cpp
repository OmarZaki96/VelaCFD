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
#include <filesystem>
#include <stdexcept>

#include "vela/core/exec.hpp"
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
std::string energyFieldName(const OptionsHost& host, const std::string& who) {
    const fs::path f = fs::path(host.caseDir) / "constant" / "thermophysicalProperties";
    if (!fs::exists(f)) io::refuse("fvOptions", who + " acts on the energy equation of the compressible solvers");
    io::ParseOptions po;
    po.caseDir = host.caseDir;
    const io::Dictionary d = io::readDictionary(f.string(), po);
    const io::Dictionary* tt = d.findDict("thermoType");
    std::string energy;
    if (tt) tt->readIfPresent("energy", energy);
    return energy == "sensibleInternalEnergy" ? "e" : "h";
}

const thermo::FluidThermo& requireThermo(const OptionsHost& host, const std::string& who) {
    if (!host.thermo) io::refuse("fvOptions", who + " acts on the energy equation of the compressible solvers");
    return *host.thermo;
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
        if (coeffs().found("phase")) io::refuse("fvOptions", coeffs().path() + "/phase: multiphase thermo");
        setFieldNames({energyFieldName(host, type_)});
    }
    void correct(volScalarField& he) override {
        const thermo::FluidThermo& th = requireThermo(host_, type_);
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

}  // namespace

std::unique_ptr<FvOption> makeEnergyOption(const std::string& name, const std::string& type, const io::Dictionary& dict,
                                           const OptionsHost& host) {
    if (type == "limitTemperature") return std::make_unique<LimitTemperature>(name, type, dict, host);
    if (type == "fixedTemperatureConstraint")
        return std::make_unique<FixedTemperatureConstraint>(name, type, dict, host);
    if (type == "buoyancyEnergy") return std::make_unique<BuoyancyEnergy>(name, type, dict, host);
    if (type == "viscousDissipation") return std::make_unique<ViscousDissipation>(name, type, dict, host);
    return nullptr;
}

}  // namespace vela::fv
