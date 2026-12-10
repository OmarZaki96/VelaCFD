// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Vegetation (mangrove) options of OpenFOAM's wave library, for the
// interFoam wave cases:
//
//  * multiphaseMangrovesSource: in each region's cell zone, the momentum
//    loses the drag of N stems of diameter a per unit volume,
//    0.5 Cd a N |U| U, and gains the added mass of the stems,
//    0.25 (Cm + 1) pi a^2 N ddt(U) (both times the density in the
//    density-weighted momentum equation of the VOF solvers);
//  * multiphaseMangrovesTurbulenceModel: the stems' sink of turbulence,
//    Ckp Cd a N |U| k in the k equation and Cep Cd a N |U| epsilon in the
//    epsilon equation.
//
// Both are implicit (fvm::Sp, fvm::ddt with the Euler scheme). Where two
// regions share a cell, the later region's coefficients apply.
#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

namespace {

constexpr double kPi = 3.14159265358979323846;

// The cells of a region's cellZone (a plain name: OpenFOAM also accepts a
// regular expression there).
std::vector<label> zoneCells(const io::Dictionary& region, const OptionsHost& host) {
    const std::string zone = region.get<std::string>("cellZone");
    if (zone.find_first_of("^$.*+?()[]{}|\\") != std::string::npos) {
        io::refuse("fvOptions", region.path() + "/cellZone: a regular expression (" + zone +
                                    ") is not supported yet; name the zone");
    }
    CellSelection s;
    s.readZone(zone, region.path(), host);
    return s.cells;
}

// fvm::ddt(U) of the option must be the Euler scheme (ddt(U) or default).
void requireEulerDdt(const OptionsHost& host, const std::string& field, const std::string& where) {
    const std::filesystem::path p = std::filesystem::path(host.dir("system")) / "fvSchemes";
    io::ParseOptions po;
    po.caseDir = host.caseDir;
    const io::Dictionary schemes = io::readDictionary(p.string(), po);
    const io::Dictionary* d = schemes.findDict("ddtSchemes");
    std::string s;
    if (d) {
        if (d->found("ddt(" + field + ")"))
            s = d->get<std::string>("ddt(" + field + ")");
        else if (d->found("default"))
            s = d->get<std::string>("default");
    }
    if (s != "Euler") {
        io::refuse("fvOptions", where + ": the added-mass term needs the Euler ddt scheme for " + field + " (found '" +
                                    s + "')");
    }
}

// eqn -= (-fvm::Sp(rho drag, U) - rho inertia fvm::ddt(U)), the option
// matrix built and subtracted as OpenFOAM does (eqn == fvOptions); rho
// null: the kinematic form.
void mangroveMomentumKernel(fvVectorMatrix& eqn, const scalar* kd, const scalar* ki, const scalar* rho, scalar rDt) {
    const FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    Vec3* src = eqn.source().data();
    const Vec3* U = eqn.psi().internal().data();
    const Vec3* U0 = eqn.psi().oldTime().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar cd = rho ? rho[c] * (kd[c] * mag(U[c])) : kd[c] * mag(U[c]);
            const scalar ci = rho ? rho[c] * ki[c] : ki[c];
            const scalar V = v.m.V[c];
            const scalar d = -(V * cd) - (rDt * V) * ci;
            const Vec3 s = ((rDt * U0[c]) * v.m.V0[c]) * ci;
            diag[c] -= d;
            src[c] += s;
        });
}

// eqn -= -fvm::Sp(rho coeff |U|, psi).
void mangroveTurbulenceKernel(fvScalarMatrix& eqn, const scalar* coeff, const Vec3* U, const scalar* rho) {
    const FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar k = coeff[c] * mag(U[c]);
            const scalar sp = rho ? rho[c] * k : k;
            diag[c] -= -(v.m.V[c] * sp);
        });
}

class MangrovesSource final : public FvOption {
public:
    MangrovesSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        std::vector<std::string> names;
        if (!coeffs().readIfPresent("UNames", names)) names = {coeffs().getOrDefault<std::string>("U", "U")};
        setFieldNames(names);
        const io::Dictionary& regions = coeffs().subDict("regions");
        const label nc = host.ctx.nCells();
        std::vector<scalar> drag(static_cast<std::size_t>(nc), 0), inertia(static_cast<std::size_t>(nc), 0);
        for (const std::string& rn : regions.keys()) {
            const io::Dictionary* r = regions.findDict(rn);
            if (!r) continue;
            const std::vector<label> cells = zoneCells(*r, host);
            const double a = r->get<double>("a"), N = r->get<double>("N");
            const double Cm = r->get<double>("Cm"), Cd = r->get<double>("Cd");
            // 0.5 Cd a N (times |U| per cell) and 0.25 (Cm + 1) pi a^2 N,
            // in OpenFOAM's order of operations.
            const scalar kd = static_cast<scalar>(0.5 * Cd * a * N);
            const scalar ki = static_cast<scalar>(0.25 * (Cm + 1) * kPi * a * a * N);
            for (label c : cells) {
                drag[static_cast<std::size_t>(c)] = kd;
                inertia[static_cast<std::size_t>(c)] = ki;
            }
        }
        drag_.assign(drag);
        inertia_.assign(inertia);
        for (const std::string& f : fieldNames_) requireEulerDdt(host, f, coeffs().path());
    }
    void addSup(fvVectorMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        apply(eqn, rho.internal().data());
    }

private:
    void apply(fvVectorMatrix& eqn, const scalar* rho) {
        const scalar rDt = static_cast<scalar>(1.0 / host_.ctx.registry().deltaT());
        mangroveMomentumKernel(eqn, drag_.data(), inertia_.data(), rho, rDt);
    }

    Array<scalar> drag_, inertia_;
};

class MangrovesTurbulence final : public FvOption {
public:
    MangrovesTurbulence(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        std::vector<std::string> names;
        if (!coeffs().readIfPresent("epsilonNames", names)) {
            if (coeffs().found("epsilon"))
                names = {coeffs().get<std::string>("epsilon")};
            else
                names = {"epsilon", "k"};
        }
        setFieldNames(names);
        const io::Dictionary& regions = coeffs().subDict("regions");
        const label nc = host.ctx.nCells();
        std::vector<scalar> ck(static_cast<std::size_t>(nc), 0), ce(static_cast<std::size_t>(nc), 0);
        for (const std::string& rn : regions.keys()) {
            const io::Dictionary* r = regions.findDict(rn);
            if (!r) continue;
            const std::vector<label> cells = zoneCells(*r, host);
            const double a = r->get<double>("a"), N = r->get<double>("N");
            const double Ckp = r->get<double>("Ckp"), Cep = r->get<double>("Cep"), Cd = r->get<double>("Cd");
            const scalar kk = static_cast<scalar>(Ckp * Cd * a * N);
            const scalar ke = static_cast<scalar>(Cep * Cd * a * N);
            for (label c : cells) {
                ck[static_cast<std::size_t>(c)] = kk;
                ce[static_cast<std::size_t>(c)] = ke;
            }
        }
        kCoeff_.assign(ck);
        epsilonCoeff_.assign(ce);
    }
    void addSup(fvScalarMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvScalarMatrix& eqn, label) override {
        apply(eqn, rho.internal().data());
    }

private:
    // k (kName k) and epsilon (epsilonName epsilon); other listed fields
    // take nothing.
    void apply(fvScalarMatrix& eqn, const scalar* rho) {
        const std::string& n = eqn.psi().name();
        const scalar* coeff = n == "epsilon" ? epsilonCoeff_.data() : n == "k" ? kCoeff_.data() : nullptr;
        if (!coeff) return;
        const volVectorField* U = host_.ctx.registry().vectorField("U");
        if (!U) throw std::runtime_error(name_ + ": no velocity field U");
        mangroveTurbulenceKernel(eqn, coeff, U->internal().data(), rho);
    }

    Array<scalar> kCoeff_, epsilonCoeff_;
};

}  // namespace

std::unique_ptr<FvOption> makeMangroveOption(const std::string& name, const std::string& type,
                                             const io::Dictionary& dict, const OptionsHost& host) {
    if (type == "multiphaseMangrovesSource") return std::make_unique<MangrovesSource>(name, type, dict, host);
    if (type == "multiphaseMangrovesTurbulenceModel")
        return std::make_unique<MangrovesTurbulence>(name, type, dict, host);
    return nullptr;
}

}  // namespace vela::fv
