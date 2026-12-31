// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's atmospheric-boundary-layer fvOptions (atmosphericModels
// library). Every one acts on all cells, whatever the cell selection:
//   atmCoriolisUSource        U:   -= (2 Omega) x U (explicit)
//   atmPlantCanopyUSource     U:   -= Sp(Cd LAD |U|)
//   atmPlantCanopyTSource     T:   += qPlant/Cp0
//   atmPlantCanopyTurbSource  epsilon: -= Sp((C1 - C2) P), omega:
//                             -= Sp((gamma - beta) P), P = 12 sqrt(Cmu) Cd LAD |U|
//   atmAmbientTurbSource      epsilon: += Sp(C2 epsAmb^2/(kAmb epsilon)),
//                             omega: += Sp(betaStar beta omegaAmb^2/omega),
//                             k: += Sp(epsAmb/k) or Sp(betaStar omegaAmb kAmb/k)
//   atmBuoyancyTurbSource     B = beta alphat (grad T . g), set at the
//                             epsilon/omega source; epsilon/omega:
//                             += Sp(C3 B/k), k: += Sp(B/k)
//   atmLengthScaleTurbSource  epsilon: += (C2 - C1)(L/Lmax)^n GbyNu Cmu k,
//                             L = Cmu^0.75 k^1.5/epsilon; omega:
//                             += (gamma - beta)(L/Lmax)^n GbyNu, L = sqrt(k)/(betaStar^0.25 omega)
// "+=" is on the right-hand side of the equation. The turbulence terms come
// from TurbulenceSourceTerms, which the kEpsilon and kOmegaSST models fill.
// Cd, LAD and qPlant are read from the start time and written with the
// fields, as OpenFOAM's auto-written objects.

#include <cmath>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"

namespace fs = std::filesystem;

namespace vela::fv {

namespace atm_detail {

// OpenFOAM SMALL for the scalar type.
constexpr scalar small() { return sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15); }

// OpenFOAM pow025.
inline scalar pow025(scalar x) { return std::sqrt(std::sqrt(x)); }

void negate(Array<scalar>& a) {
    scalar* p = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label c) { p[c] = -p[c]; });
}

// src -= V (2 Omega) x U (times rho).
void coriolis(fvVectorMatrix& eqn, const Vec3* U, const scalar* rho, Vec3 twoOmega) {
    const FvView v = eqn.context().view();
    Vec3* src = eqn.source().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            Vec3 s = cross(twoOmega, U[c]);
            if (rho) s = rho[c] * s;
            src[c] -= v.m.V[c] * s;
        });
}

// sp[c] = (rho) Cd LAD |U|
void canopyU(Array<scalar>& sp, const scalar* Cd, const scalar* LAD, const Vec3* U, const scalar* rho) {
    scalar* s = sp.data();
    parallel_for(
        sp.size(), VELA_LAMBDA(label c) {
            scalar a = Cd[c] * LAD[c];
            if (rho) a = rho[c] * a;
            s[c] = a * mag(U[c]);
        });
}

// su[c] = (rho) qPlant/Cp0 (as -(-q/Cp0)).
void canopyT(Array<scalar>& su, const scalar* q, const scalar* rho, scalar Cp0) {
    scalar* s = su.data();
    parallel_for(
        su.size(), VELA_LAMBDA(label c) {
            scalar a = -q[c] / Cp0;
            if (rho) a = rho[c] * a;
            s[c] = -a;
        });
}

// sp[c] = coeff (12 sqrt(Cmu) Cd LAD |U|), coeff = C1 - C2 or gamma - beta.
void canopyTurb(Array<scalar>& sp, const scalar* Cd, const scalar* LAD, const Vec3* U, const scalar* rho, scalar c12,
                scalar C1mC2, const scalar* gamma, const scalar* beta) {
    scalar* s = sp.data();
    parallel_for(
        sp.size(), VELA_LAMBDA(label c) {
            const scalar P = ((c12 * Cd[c]) * LAD[c]) * mag(U[c]);
            scalar a = gamma ? gamma[c] - beta[c] : C1mC2;
            if (rho) a = rho[c] * a;
            s[c] = a * P;
        });
}

// Ambient sources num/(kAmb psi) (withKAmb), num/psi, or
// ((num beta) omegaAmb^2)/psi (beta given): epsilon (C2 epsAmb^2)/(kAmb
// eps), omega (betaStar beta omegaAmb^2)/omega; k epsAmb/k or (betaStar
// omegaAmb kAmb)/k.
void ambient(Array<scalar>& sp, const scalar* psi, const scalar* beta, const scalar* rho, scalar num, bool withKAmb,
             scalar kAmb, scalar omegaAmb2) {
    scalar* s = sp.data();
    parallel_for(
        sp.size(), VELA_LAMBDA(label c) {
            scalar a = rho ? rho[c] * num : num;
            if (beta) a = (a * beta[c]) * omegaAmb2;
            s[c] = withKAmb ? a / (kAmb * psi[c]) : a / psi[c];
        });
}

// B = beta alphat (grad T . g).
void buoyancyB(Array<scalar>& B, scalar beta, const scalar* alphat, const Vec3* gradT, Vec3 g) {
    scalar* b = B.data();
    parallel_for(B.size(), VELA_LAMBDA(label c) { b[c] = (beta * alphat[c]) * dot(gradT[c], g); });
}

// The epsilon/omega coefficient C3 B/k of atmBuoyancyTurbSource.
void buoyancyTurb(Array<scalar>& sp, const scalar* B, const scalar* k, const scalar* psi, const scalar* GbyNu,
                  const scalar* gamma, const scalar* beta, const scalar* rho, scalar Cmu, scalar C1, scalar C2,
                  scalar Lmax) {
    scalar* s = sp.data();
    const scalar sm = small();
    const scalar Cmu75L = std::pow(Cmu, scalar(0.75)) / Lmax;
    const scalar Cmu25L = scalar(1) / (pow025(Cmu) * Lmax);
    const scalar aNeg = scalar(1) + (C2 - scalar(1)) / (C2 - C1);
    parallel_for(
        sp.size(), VELA_LAMBDA(label c) {
            scalar C3;
            if (!gamma) {
                const scalar G = ((GbyNu[c] * Cmu) * (k[c] * k[c])) / psi[c];
                const scalar Rig = -B[c] / (G + sm);
                const scalar L = (Cmu75L * std::pow(k[c], scalar(1.5))) / psi[c];
                const scalar aB = (Rig <= 0 ? scalar(1) : scalar(0)) * (scalar(1) - aNeg * L) +
                                  (Rig > 0 ? scalar(1) : scalar(0)) * (scalar(1) - L);
                C3 = (C1 - C2) * aB + scalar(1);
            } else {
                const scalar G = ((GbyNu[c] * Cmu) * k[c]) / psi[c];
                const scalar Rig = -B[c] / (G + sm);
                const scalar L = (Cmu25L * std::sqrt(k[c])) / psi[c];
                const scalar a = scalar(1) + beta[c] / (beta[c] - gamma[c]);
                const scalar aB = (Rig <= 0 ? scalar(1) : scalar(0)) * (scalar(1) - a * L) +
                                  (Rig > 0 ? scalar(1) : scalar(0)) * (scalar(1) - L);
                C3 = (gamma[c] - beta[c]) * aB;
            }
            scalar a = rho ? rho[c] * C3 : C3;
            s[c] = (a * B[c]) / k[c];
        });
}

// sp[c] = (rho) B/k.
void buoyancyK(Array<scalar>& sp, const scalar* B, const scalar* k, const scalar* rho) {
    scalar* s = sp.data();
    parallel_for(sp.size(), VELA_LAMBDA(label c) { s[c] = (rho ? rho[c] * B[c] : B[c]) / k[c]; });
}

// The explicit atmLengthScaleTurbSource source.
void lengthScale(Array<scalar>& su, const scalar* k, const scalar* psi, const scalar* GbyNu, const scalar* gamma,
                 const scalar* beta, const scalar* rho, scalar Cmu, scalar C2mC1, scalar Lmax, scalar n) {
    scalar* s = su.data();
    const scalar Cmu75 = std::pow(Cmu, scalar(0.75));
    const scalar Cmu25 = pow025(Cmu);
    parallel_for(
        su.size(), VELA_LAMBDA(label c) {
            if (!gamma) {
                const scalar L = (Cmu75 * std::pow(k[c], scalar(1.5))) / psi[c];
                const scalar C1s = C2mC1 * std::pow(L / Lmax, n);
                const scalar a = rho ? rho[c] * C1s : C1s;
                s[c] = ((a * GbyNu[c]) * Cmu) * k[c];
            } else {
                const scalar L = std::sqrt(k[c]) / (Cmu25 * psi[c]);
                const scalar gs = (gamma[c] - beta[c]) * std::pow(L / Lmax, n);
                const scalar a = rho ? rho[c] * gs : gs;
                s[c] = a * GbyNu[c];
            }
        });
}

}  // namespace atm_detail

namespace {

using namespace atm_detail;

io::FieldData readCaseField(const OptionsHost& host, const std::string& name, const std::string& who) {
    const std::string file = host.timeDir(host.startTime) + "/" + name;
    if (!fs::exists(file) && !fs::exists(file + ".gz"))
        throw std::runtime_error(who + ": cannot find the field file " + file);
    io::ParseOptions po;
    po.caseDir = host.caseDir;
    std::vector<label> sizes;
    for (const auto& p : host.ctx.patches()) sizes.push_back(p.size);
    return io::readField(fs::exists(file) ? file : file + ".gz", &host.extras.patches, &sizes, host.ctx.nCells(), po);
}

// Fields an option reads once per case (OpenFOAM getOrReadField: the first
// option reads and registers them, the rest find them).
struct AtmCaseFields : RegistryObject {
    std::map<std::string, io::FieldData> data;
    std::map<std::string, std::unique_ptr<volScalarField>> fields;
};

}  // namespace

const VolField<scalar>* atmCaseField(const FieldRegistry& registry, const std::string& name) {
    auto o = std::dynamic_pointer_cast<AtmCaseFields>(registry.object("atmCaseFields"));
    if (!o) return nullptr;
    auto it = o->fields.find(name);
    return it == o->fields.end() ? nullptr : it->second.get();
}

namespace {

class AtmOption : public FvOption {
public:
    AtmOption(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        // OpenFOAM's cellSetOption reads the selection; these sources act
        // on every cell anyway.
        coeffs().getOrDefault<std::string>("selectionMode", "all");
    }

    std::vector<io::FieldData> writeData() const override { return owned_; }

protected:
    // The turbulence model's terms (refused when the model does not publish
    // them).
    TurbulenceSourceTerms& terms() const {
        auto t = std::dynamic_pointer_cast<TurbulenceSourceTerms>(
            host_.ctx.registry().object(TurbulenceSourceTerms::registryName));
        if (!t || t->model.empty())
            io::refuse("fvOptions",
                       name_ + ": " + type_ + " is supported with the kEpsilon and kOmegaSST RAS models only");
        return *t;
    }
    void registerTerms() {
        FieldRegistry& r = host_.ctx.registry();
        if (!r.object(TurbulenceSourceTerms::registryName))
            r.storeObject(TurbulenceSourceTerms::registryName, std::make_shared<TurbulenceSourceTerms>());
    }
    // Field names an epsilon- or omega-model option applies to: the
    // equation's name decides at addSup time (k always second).
    void turbulenceFields(bool withK) {
        if (withK)
            setFieldNames({"epsilon", "omega", "k"});
        else
            setFieldNames({"epsilon", "omega"});
    }
    const volScalarField& caseField(const std::string& name) {
        FieldRegistry& r = host_.ctx.registry();
        auto o = std::dynamic_pointer_cast<AtmCaseFields>(r.object("atmCaseFields"));
        if (!o) {
            o = std::make_shared<AtmCaseFields>();
            r.storeObject("atmCaseFields", o);
        }
        auto it = o->fields.find(name);
        if (it == o->fields.end()) {
            io::FieldData fd = readCaseField(host_, name, name_);
            auto f = std::make_unique<volScalarField>(solvers::makeVolField<scalar>(host_.ctx, fd));
            owned_.push_back(fd);
            o->data[name] = std::move(fd);
            it = o->fields.emplace(name, std::move(f)).first;
        }
        return *it->second;
    }
    const scalar* field(const std::string& name) const {
        const volScalarField* f = host_.ctx.registry().scalarField(name);
        if (!f) throw std::runtime_error(name_ + ": field " + name + " not found");
        return f->internal().data();
    }
    const Vec3* velocity() const {
        const volVectorField* U = host_.ctx.registry().vectorField("U");
        if (!U) throw std::runtime_error(name_ + ": field U not found");
        return U->internal().data();
    }
    scalar positive(const char* key, scalar def) {
        const scalar v = static_cast<scalar>(coeffs().getOrDefault<double>(key, def));
        if (!(v > small())) throw std::runtime_error(coeffs().path() + "/" + key + ": must be positive");
        return v;
    }

    std::vector<io::FieldData> owned_;
};

class AtmCoriolisUSource final : public AtmOption {
public:
    AtmCoriolisUSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : AtmOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        const double lat = c.getOrDefault<double>("latitude", 0.0);
        if (!(std::abs(lat) <= 90)) throw std::runtime_error(c.path() + "/latitude: must be in [-90, 90]");
        const double T = c.getOrDefault<double>("planetaryRotationPeriod", 23.9344694);
        if (!(T > 1e-15)) throw std::runtime_error(c.path() + "/planetaryRotationPeriod: must be positive");
        const double twoPi = 2 * M_PI, rad = lat * M_PI / 180.0;
        const Vec3 def{0, static_cast<scalar>(twoPi / (T * 3600.0) * std::cos(rad)),
                       static_cast<scalar>(twoPi / (T * 3600.0) * std::sin(rad))};
        Omega_ = c.found("Omega") ? c.get<Vec3>("Omega") : def;
        setFieldNames({"U"});
    }
    void addSup(fvVectorMatrix& eqn, label) override {
        coriolis(eqn, eqn.psi().internal().data(), nullptr, 2 * Omega_);
    }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        coriolis(eqn, eqn.psi().internal().data(), rho.internal().data(), 2 * Omega_);
    }

private:
    Vec3 Omega_{0, 0, 0};
};

class AtmPlantCanopyUSource final : public AtmOption {
public:
    AtmPlantCanopyUSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : AtmOption(std::move(name), std::move(type), dict, host) {
        Cd_ = &caseField(coeffs().getOrDefault<std::string>("Cd", "Cd"));
        LAD_ = &caseField(coeffs().getOrDefault<std::string>("LAD", "LAD"));
        setFieldNames({"U"});
    }
    void addSup(fvVectorMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    void apply(fvVectorMatrix& eqn, const scalar* rho) {
        Array<scalar> sp(host_.ctx.nCells());
        canopyU(sp, Cd_->internal().data(), LAD_->internal().data(), eqn.psi().internal().data(), rho);
        eqn.addSp(sp);
    }
    const volScalarField* Cd_ = nullptr;
    const volScalarField* LAD_ = nullptr;
};

class AtmPlantCanopyTSource final : public AtmOption {
public:
    AtmPlantCanopyTSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : AtmOption(std::move(name), std::move(type), dict, host) {
        coeffs().getOrDefault<std::string>("rho", "rho");
        Cp0_ = static_cast<scalar>(coeffs().getOrDefault<double>("Cp0", 1005.0));
        if (!(Cp0_ >= small())) throw std::runtime_error(coeffs().path() + "/Cp0: must be positive");
        q_ = &caseField("qPlant");
        setFieldNames({"T"});
    }
    void addSup(fvScalarMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    void apply(fvScalarMatrix& eqn, const scalar* rho) {
        Array<scalar> su(host_.ctx.nCells());
        canopyT(su, q_->internal().data(), rho, Cp0_);
        eqn.addSource(su, 1);
    }
    scalar Cp0_ = 1005;
    const volScalarField* q_ = nullptr;
};

class AtmPlantCanopyTurbSource final : public AtmOption {
public:
    AtmPlantCanopyTurbSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : AtmOption(std::move(name), std::move(type), dict, host) {
        Cd_ = &caseField(coeffs().getOrDefault<std::string>("Cd", "Cd"));
        LAD_ = &caseField(coeffs().getOrDefault<std::string>("LAD", "LAD"));
        coeffs().getOrDefault<std::string>("rho", "rho");
        registerTerms();
        turbulenceFields(false);
    }
    void addSup(fvScalarMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    void apply(fvScalarMatrix& eqn, const scalar* rho) {
        const TurbulenceSourceTerms& t = terms();
        if (eqn.psi().name() != (t.epsilon ? "epsilon" : "omega")) return;
        Array<scalar> sp(host_.ctx.nCells());
        const scalar c12 = scalar(12) * std::sqrt(t.Cmu);
        canopyTurb(sp, Cd_->internal().data(), LAD_->internal().data(), velocity(), rho, c12, t.C1 - t.C2,
                   t.epsilon ? nullptr : t.gamma.data(), t.epsilon ? nullptr : t.beta.data());
        eqn.addSp(sp);
    }
    const volScalarField* Cd_ = nullptr;
    const volScalarField* LAD_ = nullptr;
};

class AtmAmbientTurbSource final : public AtmOption {
public:
    AtmAmbientTurbSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : AtmOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        c.getOrDefault<std::string>("rho", "rho");
        kAmb_ = static_cast<scalar>(c.getOrDefault<double>("kAmb", small()));
        if (!(kAmb_ > -1e-300)) throw std::runtime_error(c.path() + "/kAmb: must not be negative");
        epsilonAmb_ = static_cast<scalar>(c.getOrDefault<double>("epsilonAmb", 0.0));
        omegaAmb_ = static_cast<scalar>(c.getOrDefault<double>("omegaAmb", 0.0));
        registerTerms();
        turbulenceFields(true);
    }
    void addSup(fvScalarMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    void apply(fvScalarMatrix& eqn, const scalar* rho) {
        const TurbulenceSourceTerms& t = terms();
        const std::string& f = eqn.psi().name();
        Array<scalar> sp(host_.ctx.nCells());
        const scalar* psi = eqn.psi().internal().data();
        if (f == "k") {
            if (t.epsilon)
                ambient(sp, psi, nullptr, rho, epsilonAmb_, false, 0, 0);
            else
                ambient(sp, psi, nullptr, rho, (t.Cmu * omegaAmb_) * kAmb_, false, 0, 0);
        } else if (f == (t.epsilon ? "epsilon" : "omega")) {
            if (t.epsilon)
                ambient(sp, psi, nullptr, rho, t.C2 * (epsilonAmb_ * epsilonAmb_), true, kAmb_, 0);
            else
                ambient(sp, psi, t.beta.data(), rho, t.Cmu, false, 0, omegaAmb_ * omegaAmb_);
        } else {
            return;
        }
        negate(sp);
        eqn.addSp(sp);
    }
    scalar kAmb_ = 0, epsilonAmb_ = 0, omegaAmb_ = 0;
};

class AtmBuoyancyTurbSource final : public AtmOption {
public:
    AtmBuoyancyTurbSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : AtmOption(std::move(name), std::move(type), dict, host) {
        coeffs().getOrDefault<std::string>("rho", "rho");
        Lmax_ = positive("Lmax", 41.575);
        beta_ = positive("beta", 3.3e-3);
        const fs::path gp = fs::path(host.caseDir) / "constant" / "g";
        if (!fs::exists(gp)) throw std::runtime_error(name_ + ": atmBuoyancyTurbSource needs constant/g");
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        const io::Dictionary gd = io::readDictionary(gp.string(), po);
        g_ = options_detail::readDimensionedVector(gd, "value");
        fillArray(B_, host.ctx.nCells(), scalar(0));
        registerTerms();
        turbulenceFields(true);
    }
    void addSup(fvScalarMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    void apply(fvScalarMatrix& eqn, const scalar* rho) {
        const TurbulenceSourceTerms& t = terms();
        const std::string& f = eqn.psi().name();
        Array<scalar> sp(host_.ctx.nCells());
        const scalar* k = field("k");
        if (f == "k") {
            buoyancyK(sp, B_.data(), k, rho);
        } else if (f == (t.epsilon ? "epsilon" : "omega")) {
            calcB();
            buoyancyTurb(sp, B_.data(), k, eqn.psi().internal().data(), t.GbyNu.data(),
                         t.epsilon ? nullptr : t.gamma.data(), t.epsilon ? nullptr : t.beta.data(), rho, t.Cmu, t.C1,
                         t.C2, Lmax_);
        } else {
            return;
        }
        negate(sp);
        eqn.addSp(sp);
    }
    void calcB() {
        const volScalarField* T = host_.ctx.registry().scalarField("T");
        if (!T) throw std::runtime_error(name_ + ": field T not found");
        const volVectorField gradT = host_.schemes ? fvc::grad(*T, host_.schemes->grad("grad(T)")) : fvc::grad(*T);
        buoyancyB(B_, beta_, field("alphat"), gradT.internal().data(), g_);
    }
    scalar Lmax_ = 41.575, beta_ = 3.3e-3;
    Vec3 g_{0, 0, 0};
    Array<scalar> B_;
};

class AtmLengthScaleTurbSource final : public AtmOption {
public:
    AtmLengthScaleTurbSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : AtmOption(std::move(name), std::move(type), dict, host) {
        coeffs().getOrDefault<std::string>("rho", "rho");
        Lmax_ = positive("Lmax", 41.575);
        n_ = positive("n", 3.0);
        registerTerms();
        turbulenceFields(false);
    }
    void addSup(fvScalarMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    void apply(fvScalarMatrix& eqn, const scalar* rho) {
        const TurbulenceSourceTerms& t = terms();
        if (eqn.psi().name() != (t.epsilon ? "epsilon" : "omega")) return;
        Array<scalar> su(host_.ctx.nCells());
        lengthScale(su, field("k"), eqn.psi().internal().data(), t.GbyNu.data(), t.epsilon ? nullptr : t.gamma.data(),
                    t.epsilon ? nullptr : t.beta.data(), rho, t.Cmu, t.C2 - t.C1, Lmax_, n_);
        eqn.addSource(su, 1);
    }
    scalar Lmax_ = 41.575, n_ = 3;
};

}  // namespace

std::unique_ptr<FvOption> makeAtmOption(const std::string& name, const std::string& type, const io::Dictionary& dict,
                                        const OptionsHost& host) {
    // The atmosphericModels library is not part of v1912.
    if (type.rfind("atm", 0) != 0 || !io::v2412Dialect()) return nullptr;
    if (type == "atmCoriolisUSource") return std::make_unique<AtmCoriolisUSource>(name, type, dict, host);
    if (type == "atmPlantCanopyUSource") return std::make_unique<AtmPlantCanopyUSource>(name, type, dict, host);
    if (type == "atmPlantCanopyTSource") return std::make_unique<AtmPlantCanopyTSource>(name, type, dict, host);
    if (type == "atmPlantCanopyTurbSource") return std::make_unique<AtmPlantCanopyTurbSource>(name, type, dict, host);
    if (type == "atmAmbientTurbSource") return std::make_unique<AtmAmbientTurbSource>(name, type, dict, host);
    if (type == "atmBuoyancyTurbSource") return std::make_unique<AtmBuoyancyTurbSource>(name, type, dict, host);
    if (type == "atmLengthScaleTurbSource") return std::make_unique<AtmLengthScaleTurbSource>(name, type, dict, host);
    return nullptr;
}

}  // namespace vela::fv
