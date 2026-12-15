// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's solidThermalEquilibrium fvModel (translated to type
// foundationSolidThermalEquilibrium): a solid of volume fraction A (read
// from constant/alpha.<solidPhase>) in thermal equilibrium with the fluid
// stores heat in the fluid's energy equation; B = 1 - A. OpenFOAM 13
// subtracts
//   A/B ddt(rho_solid, he)
// from the energy equation's right-hand side. (Its source also builds
// - 1/B laplacian(A kappa/Cpv, he) but, as written in OpenFOAM 13, in a
// separate statement whose result is dropped, so the solid conduction does
// not enter; VelaCFD does the same.) The solid density comes from
// constant/physicalProperties.<solidPhase> (equationOfState rhoConst only).
// Euler time scheme only.

#include <filesystem>
#include <memory>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::fv {

namespace fs = std::filesystem;

// eqn += w ddt(he) with w = A/B rho_solid per cell, Euler: the diagonal
// takes w V/dt, the source w V/dt he0. Public free function: it holds
// device lambdas.
void addSolidThermalEquilibrium(fvScalarMatrix& eqn, const scalar* w, const scalar* he0, scalar rDt) {
    const FvMeshView m = eqn.context().mesh().view();
    scalar* d = eqn.ldu().diag().data();
    scalar* s = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar k = w[c] * m.V[c] * rDt;
            d[c] += k;
            s[c] += k * he0[c];
        });
}

namespace {

class FoundationSolidThermalEquilibrium final : public FvOption {
public:
    FoundationSolidThermalEquilibrium(std::string name, std::string type, const io::Dictionary& dict,
                                      const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        if (!c.getOrDefault<std::string>("phase", "").empty())
            io::refuse("fvModels", name_ + ": solidThermalEquilibrium in a phase of a multiphase solver");
        const std::string solid = c.get<std::string>("solidPhase");
        // The solid density (rhoConst).
        const std::string props = host.dir("constant") + "/physicalProperties." + solid;
        if (!fs::exists(props)) throw std::runtime_error(name_ + ": cannot find " + props);
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        const io::Dictionary pd = io::readDictionary(props, po);
        const io::Dictionary& tt = pd.subDict("thermoType");
        if (tt.get<std::string>("equationOfState") != "rhoConst")
            io::refuse(props,
                       "thermoType/equationOfState: solidThermalEquilibrium with a solid density other "
                       "than rhoConst");
        rhoSolid_ = pd.subDict("mixture").subDict("equationOfState").get<scalar>("rho");
        // The fluid's energy variable names the field the source applies to.
        std::string he = "h";
        const std::string fp = host.dir("constant") + "/physicalProperties";
        if (fs::exists(fp)) {
            const io::Dictionary f = io::readDictionary(fp, po);
            if (const io::Dictionary* t = f.findDict("thermoType"))
                if (t->getOrDefault<std::string>("energy", "") == "sensibleInternalEnergy" ||
                    t->getOrDefault<std::string>("energy", "") == "absoluteInternalEnergy")
                    he = "e";
        }
        setFieldNames({he});
        const std::string file = host.dir("constant") + "/alpha." + solid;
        if (!fs::exists(file) && !fs::exists(file + ".gz"))
            throw std::runtime_error(name_ + ": cannot find the volume fraction file " + file);
        std::vector<label> sizes;
        for (const auto& p : host.ctx.patches()) sizes.push_back(p.size);
        const io::FieldData fd =
            io::readField(fs::exists(file) ? file : file + ".gz", &host.extras.patches, &sizes, host.ctx.nCells(), po);
        const volScalarField A = solvers::makeVolField<scalar>(host.ctx, fd);
        w_ = Array<scalar>(host.ctx.nCells());
        weights(A);
    }

    // w = A/(1 - A) rho_solid (public: device lambdas).
    void weights(const volScalarField& A) {
        const scalar* a = A.internal().data();
        scalar* w = w_.data();
        const scalar r = rhoSolid_;
        parallel_for(host_.ctx.nCells(), VELA_LAMBDA(label c) { w[c] = a[c] / (scalar(1) - a[c]) * r; });
    }

    void addSup(fvScalarMatrix& eqn, label) override {
        io::refuse("fvModels",
                   name_ + ": solidThermalEquilibrium in an incompressible solver (" + eqn.psi().name() + ")");
    }

    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override {
        if (!host_.schemes) throw std::runtime_error(name_ + ": no discretisation schemes");
        const DdtScheme s = host_.schemes->ddt("ddt(" + rho.name() + "," + eqn.psi().name() + ")");
        if (s.kind == DdtScheme::Kind::steadyState) return;
        if (s.kind != DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes", name_ +
                                         ": solidThermalEquilibrium with a ddt scheme other than Euler or "
                                         "steadyState");
        // The energy at the start of the time step (the first use in a
        // step comes before the energy solution).
        const long long ti = host_.ctx.registry().timeIndex();
        if (ti != timeIndex_ || he0_.empty()) {
            timeIndex_ = ti;
            he0_ = eqn.psi().internal().clone();
        }
        const scalar rDt = static_cast<scalar>(1.0 / host_.ctx.registry().deltaT());
        addSolidThermalEquilibrium(eqn, w_.data(), he0_.data(), rDt);
    }

private:
    scalar rhoSolid_ = 0;
    Array<scalar> w_, he0_;
    long long timeIndex_ = -1;
};

}  // namespace

std::unique_ptr<FvOption> makeSolidThermalEquilibriumOption(const std::string& name, const std::string& type,
                                                            const io::Dictionary& dict, const OptionsHost& host) {
    if (type != "foundationSolidThermalEquilibrium") return nullptr;
    return std::make_unique<FoundationSolidThermalEquilibrium>(name, type, dict, host);
}

}  // namespace vela::fv
