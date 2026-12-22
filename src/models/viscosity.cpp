// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Generalised-Newtonian viscosity models, following OpenFOAM v1912
// viscosityModels::calcNu(): nu is a function of the strain rate
// sqrt(2)|symm(grad U)|, evaluated on cells and boundary faces in device
// kernels.
#include "vela/models/viscosity.hpp"

#include <cmath>
#include <stdexcept>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"

namespace vela::models {

using detail::maxS;
using detail::minS;

namespace {

// A dimensioned scalar entry: "nu0 [0 2 -1 0 0 0 0] 1e-3;", "nu0 nu0 [..] 1e-3;"
// or "nu0 1e-3;" (the last number before any closing bracket).
bool readDimScalar(const io::Dictionary& d, const char* key, scalar& out) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) return false;
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) {
            out = static_cast<scalar>(it->number());
            return true;
        }
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

scalar required(const io::Dictionary& d, const char* key, const std::string& model) {
    scalar v = 0;
    if (!readDimScalar(d, key, v)) throw std::runtime_error(d.sourceName() + ": " + model + " needs " + key);
    return v;
}

constexpr scalar kVSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);

VELA_HD inline scalar viscosity(const ViscosityModel::Coeffs& c, scalar sr) {
    using K = ViscosityModel::Kind;
    switch (c.kind) {
        case K::CrossPowerLaw:
            return (c.nu0 - c.nuInf) / (1 + std::pow(c.m * sr, c.n)) + c.nuInf;
        case K::BirdCarreau:
            return c.nuInf + (c.nu0 - c.nuInf) * std::pow(1 + std::pow(c.k * sr, c.a), (c.n - 1) / c.a);
        case K::HerschelBulkley:
            return minS(c.nu0, (c.tau0 + c.k * std::pow(sr, c.n)) / maxS(sr, kVSmall));
        case K::powerLaw:
            return maxS(c.nuMin, minS(c.nuMax, c.k * std::pow(maxS(sr, detail::kSmall), c.n - 1)));
        case K::Newtonian:
            return c.nu0;
        case K::Casson: {
            const scalar s = std::sqrt(c.tau0 / maxS(sr, kVSmall)) + std::sqrt(c.m);
            return maxS(c.nuMin, minS(c.nuMax, s * s));
        }
    }
    return 0;
}

VELA_HD inline scalar strainRate(const Tensor& g) { return std::sqrt(scalar(2) * magSqr(detail::symm(g))); }

}  // namespace

bool ViscosityModel::isGeneralisedNewtonian(const std::string& m) {
    if (m.rfind("Arrhenius", 0) == 0) {
        const std::string b = m.substr(9);
        return b == "Newtonian" || b == "BirdCarreau" || b == "Casson" || b == "CrossPowerLaw" ||
               b == "HerschelBulkley";
    }
    return m == "CrossPowerLaw" || m == "BirdCarreau" || m == "HerschelBulkley" || m == "powerLaw" || m == "Casson";
}

ViscosityModel::ViscosityModel(const io::TransportProperties& tp) : type_(tp.model) {
    if (!isGeneralisedNewtonian(type_)) {
        io::refuse("transportModel", "transport model " + type_ +
                                         " is not implemented (Newtonian, CrossPowerLaw, BirdCarreau, "
                                         "HerschelBulkley, powerLaw, Casson, Arrhenius<Newtonian, BirdCarreau, "
                                         "Casson, CrossPowerLaw, HerschelBulkley>)");
    }
    // Arrhenius<base>: the base model's coefficients, and alpha, Talpha and
    // field from "Arrhenius<base>Coeffs" or the top level.
    std::string base = type_;
    if (type_.rfind("Arrhenius", 0) == 0) {
        base = type_.substr(9);
        arrhenius_ = true;
        const io::Dictionary* ac = tp.dict.findDict("Arrhenius<" + base + ">Coeffs");
        const io::Dictionary& a = ac ? *ac : tp.dict;
        alpha_ = required(a, "alpha", type_);
        Talpha_ = required(a, "Talpha", type_);
        field_ = a.getOrDefault<std::string>("field", "T");
    }
    const io::Dictionary* cd = tp.dict.findDict(base + "Coeffs");
    const io::Dictionary& d = cd ? *cd : tp.dict;
    if (base == "Newtonian") {
        c_.kind = Kind::Newtonian;
        c_.nu0 = required(tp.dict, "nu", type_);
    } else if (base == "CrossPowerLaw") {
        c_.kind = Kind::CrossPowerLaw;
        c_.nu0 = required(d, "nu0", type_);
        c_.nuInf = required(d, "nuInf", type_);
        c_.m = required(d, "m", type_);
        c_.n = required(d, "n", type_);
    } else if (base == "BirdCarreau") {
        c_.kind = Kind::BirdCarreau;
        c_.nu0 = required(d, "nu0", type_);
        c_.nuInf = required(d, "nuInf", type_);
        c_.k = required(d, "k", type_);
        c_.n = required(d, "n", type_);
        readDimScalar(d, "a", c_.a);
    } else if (base == "HerschelBulkley") {
        c_.kind = Kind::HerschelBulkley;
        c_.k = required(d, "k", type_);
        c_.n = required(d, "n", type_);
        c_.tau0 = required(d, "tau0", type_);
        c_.nu0 = required(d, "nu0", type_);
    } else if (base == "powerLaw") {
        c_.kind = Kind::powerLaw;
        c_.k = required(d, "k", type_);
        c_.n = required(d, "n", type_);
        c_.nuMin = required(d, "nuMin", type_);
        c_.nuMax = required(d, "nuMax", type_);
    } else {
        c_.kind = Kind::Casson;
        c_.m = required(d, "m", type_);
        c_.tau0 = required(d, "tau0", type_);
        c_.nuMin = required(d, "nuMin", type_);
        c_.nuMax = required(d, "nuMax", type_);
    }
}

ViscosityModel::ViscosityModel(const io::Dictionary& laminar, scalar nu0, const std::string& file)
    : type_(laminar.get<std::string>("viscosityModel")) {
    if (type_ != "CrossPowerLaw")
        io::refuse("laminarModel", file + ": generalisedNewtonian viscosityModel " + type_ +
                                       " is not implemented (CrossPowerLaw)");
    const io::Dictionary* cd = laminar.findDict(type_ + "Coeffs");
    const io::Dictionary& d = cd ? *cd : laminar;
    if (d.found("tauStar"))
        io::refuse("laminarModel", file + ": CrossPowerLaw tauStar is not implemented (give m)");
    c_.kind = Kind::CrossPowerLaw;
    c_.nu0 = nu0;
    c_.nuInf = required(d, "nuInf", type_);
    c_.m = required(d, "m", type_);
    c_.n = required(d, "n", type_);
}

void ViscosityModel::correct(const fv::volVectorField& U, const fv::FvSchemes& schemes, fv::volScalarField& nu,
                             bool arrhenius) const {
    const Coeffs c = c_;
    const fv::FvView v = U.context().view();
    scalar* ni = nu.internal().data();
    scalar* nb = nu.boundary().data();
    const fv::volScalarField* T = arrhenius_ && arrhenius ? U.context().registry().scalarField(field_) : nullptr;
    if (c.kind == Kind::Newtonian) {
        // Newtonian::correct() does nothing: the constant at construction,
        // then the current nu times the Arrhenius factor at every call.
        if (!arrhenius) {
            parallel_for(v.m.nCells, VELA_LAMBDA(label i) { ni[i] = c.nu0; });
            parallel_for(
                v.nBoundaryFaces, VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? c.nu0 : scalar(0); });
        }
    } else {
        const auto gradU = fv::fvc::grad(U, schemes.grad("grad(" + U.name() + ")"));
        const Tensor* gi = gradU.internal().data();
        const Tensor* gb = gradU.boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label i) { ni[i] = viscosity(c, strainRate(gi[i])); });
        parallel_for(
            v.nBoundaryFaces,
            VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? viscosity(c, strainRate(gb[b])) : scalar(0); });
    }
    if (T) {
        // nu *= exp(-alpha (T - Talpha)) on cells and boundary faces.
        const scalar a = alpha_, Ta = Talpha_;
        const scalar* ti = T->internal().data();
        const scalar* tb = T->boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label i) { ni[i] *= std::exp(-a * (ti[i] - Ta)); });
        parallel_for(
            v.nBoundaryFaces, VELA_LAMBDA(label b) {
                if (v.boundaryActive[b] != 0) nb[b] *= std::exp(-a * (tb[b] - Ta));
            });
    }
}

}  // namespace vela::models
