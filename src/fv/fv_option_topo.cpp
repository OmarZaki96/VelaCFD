// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// topOSource: the Brinkman sink of OpenFOAM v2412's adjoint topology
// optimisation (fv::topOSource), Sp(betaMax f(beta), psi) on the named
// fields, with beta the indicator field of the design.

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/topo_interpolation.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

namespace {

// diag += V s, the sink of every cell (a free function: CUDA lambdas may not
// live in private members).
void addTopOSink(const FvView& v, scalar* diag, const scalar* sp, label nc) {
    parallel_for(nc, VELA_LAMBDA(label c) { diag[c] += v.m.V[c] * sp[c]; });
}

class TopOSource final : public FvOption {
public:
    TopOSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        setFieldNames(c.get<std::vector<std::string>>("names"));
        interp_ = TopOInterpolationFunction::read(c, name_);
        host_.log << "topOInterpolationFunction type : " << interp_.name() << "\n";
        const std::string field = c.get<std::string>("interpolationField");
        if (field != "beta")
            io::refuse("topOSource interpolationField " + field,
                       name_ + ": interpolationField " + field + " (only beta, the porosity-based design)");
        if (c.findEntry("betaMax")) {
            betaMax_ = c.get<scalar>("betaMax");
            betaMaxSet_ = true;
        }
        if (c.getOrDefault<bool>("darcyFlow", false)) io::refuse("topOSource darcyFlow", name_ + ": darcyFlow");
    }

    void bind(const TopOBinding& b) {
        binding_ = b;
        if (!betaMaxSet_) betaMax_ = b.betaMax;
        bound_ = true;
    }

    void addSup(fvVectorMatrix& eqn, label /*fieldi*/) override { add(eqn); }
    void addSup(fvScalarMatrix& eqn, label /*fieldi*/) override { add(eqn); }

    // sens *= betaMax f'(beta) (topOVariablesBase::sourceTermSensitivities).
    void sensitivities(const scalar* beta, label n, scalar* sens) const {
        const scalar b = interp_.bDerivative(host_.time ? host_.time() : 0.0);
        for (label c = 0; c < n; ++c) sens[c] *= betaMax_ * interp_.derivative(beta[c], b);
    }

private:
    template <class T>
    void add(FvMatrix<T>& eqn) {
        // v2412 getSource: no source before the design variables exist (the
        // wall distance of the turbulence model's construction).
        if (!bound_ && eqn.psi().name() == "yWall") return;
        if (!bound_)
            io::refuse("topOSource", name_ +
                                         ": topOSource needs the topology optimisation of adjointOptimisationFoam "
                                         "(designVariables type topO)");
        const label nc = eqn.context().nCells();
        const scalar* beta = binding_.beta();
        // Interpolated sink per cell (host; the arrays are shared memory).
        const scalar b = interp_.bValue(host_.time ? host_.time() : 0.0);
        Array<scalar> s(nc);
        mem::synchronize();
        for (label c = 0; c < nc; ++c) s.data()[c] = betaMax_ * interp_.value(beta[c], b);
        addTopOSink(eqn.context().view(), eqn.ldu().diag().data(), s.data(), nc);
    }

    TopOInterpolationFunction interp_;
    TopOBinding binding_;
    scalar betaMax_ = 0;
    bool betaMaxSet_ = false, bound_ = false;
};

}  // namespace

std::unique_ptr<FvOption> makeTopOSourceOption(const std::string& name, const std::string& type,
                                               const io::Dictionary& dict, const OptionsHost& host) {
    return std::make_unique<TopOSource>(name, type, dict, host);
}

bool bindTopOSource(FvOption& o, const TopOBinding& b) {
    auto* t = dynamic_cast<TopOSource*>(&o);
    if (!t) return false;
    t->bind(b);
    return true;
}

bool topOSourceSensitivities(const FvOption& o, const std::string& field, const scalar* beta, label n, scalar* sens) {
    const auto* t = dynamic_cast<const TopOSource*>(&o);
    if (!t || o.applyToField(field) < 0) return false;
    t->sensitivities(beta, n, sens);
    return true;
}

}  // namespace vela::fv
