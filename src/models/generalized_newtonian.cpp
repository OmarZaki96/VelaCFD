// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// simulationType laminar, laminar model generalizedNewtonian (OpenFOAM
// v2412 laminarModels::generalizedNewtonian): nuEff is the field
// generalizedNewtonian:nu = viscosityModel(nu, strainRate), with
// strainRate = sqrt(2) |symm(grad(U))| and nu the fluid's viscosity (mu/rho
// for a compressible fluid), set at construction and at every correct();
// nut is zero. Viscosity model: powerLaw,
//   nu = max(nuMin, min(nuMax, nu max(strainRate, SMALL)^(n - 1))).

#include <cmath>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

namespace {

constexpr scalar kSmallGN = 1e-15;  // OpenFOAM SMALL

// "n 0.4;", "n [0 0 0 0 0 0 0] 0.4;" or "n n [..] 0.4;"
scalar coeff(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream())
        throw std::runtime_error("laminar model generalizedNewtonian: coefficient " + key + " not found");
    e->markUsed();
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error("laminar model generalizedNewtonian: cannot read a value for " + key);
}

}  // namespace

LaminarGeneralizedNewtonian::LaminarGeneralizedNewtonian(const ModelContext& mc, const io::Dictionary& coeffs)
    : LaminarStokes(mc), gnNu_(mc.U.context(), "generalizedNewtonian:nu", scalar(0), "calculated") {
    const std::string model = coeffs.get<std::string>("viscosityModel");
    if (model != "powerLaw")
        io::refuse("laminarModel", "generalizedNewtonian: viscosityModel " + model + " is not implemented (powerLaw)");
    // powerLaw reads its coefficients from powerLawCoeffs when present.
    const io::Dictionary* sub = coeffs.findDict("powerLawCoeffs");
    const io::Dictionary& d = sub ? *sub : coeffs;
    n_ = coeff(d, "n");
    nuMin_ = coeff(d, "nuMin");
    nuMax_ = coeff(d, "nuMax");
    update();
}

void LaminarGeneralizedNewtonian::update() {
    const fv::FvView v = U_.context().view();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    const scalar* nc = nuCells();
    const scalar* nf = nuFaces();
    const scalar nuC = nu_, n1 = n_ - 1, lo = nuMin_, hi = nuMax_;
    scalar* oi = gnNu_.internal().data();
    scalar* ob = gnNu_.boundary().data();
    // OpenFOAM: max(nuMin, min(nuMax, nu*pow(max(1[s]*sr, SMALL), n - 1))).
    const auto law = [=] VELA_HD(scalar nu0, const Tensor& g) {
        const scalar sr = std::sqrt(scalar(2)) * std::sqrt(magSqr(symm(g)));
        const scalar v1 = nu0 * std::pow(sr > kSmallGN ? sr : kSmallGN, n1);
        const scalar v2 = v1 < hi ? v1 : hi;
        return v2 > lo ? v2 : lo;
    };
    parallel_for(v.m.nCells, VELA_LAMBDA(label i) { oi[i] = law(nc ? nc[i] : nuC, gi[i]); });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { ob[b] = v.boundaryActive[b] != 0 ? law(nf ? nf[b] : nuC, gb[b]) : scalar(0); });
    gnNu_.updateGhosts();
}

void LaminarGeneralizedNewtonian::correct(bool /*finalIter*/) {
    // correct() follows the momentum equation in every solver: a solver whose
    // momentum equation did not take the model's viscosity would silently run
    // with the fluid's.
    if (!used_)
        io::refuse("laminarModel",
                   "generalizedNewtonian: this solver's momentum equation does not use the model's viscosity yet");
    update();
}

std::vector<io::FieldData> LaminarGeneralizedNewtonian::writeData() const {
    io::DimensionSet dims;
    dims.exponents[1] = 2;
    dims.exponents[2] = -1;
    return {solvers::toFieldData(gnNu_, dims)};
}

}  // namespace vela::models
