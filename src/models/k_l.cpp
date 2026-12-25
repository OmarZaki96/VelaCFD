// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// kL: the one-equation k-L model of OpenFOAM v2412's atmosphericModels
// (Axell & Liungman 2001, Koblitz 2013 canopy terms) for atmospheric
// boundary layers. k is transported with the shear production, the buoyancy
// production of the stratification and a dissipation from the length scale
// L; L is the mixing length kappa y limited by the stratification after
// every solve, and nut = Cmu(Rt) sqrt(k) L with the Richardson-like number
// Rt = fBV (k/epsilon)^2, fBV = -beta grad(T) . g.
#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <string>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::coeff;
using detail::maxS;
using detail::minS;
using detail::readModelField;
using detail::sqr;

namespace {

namespace fs = std::filesystem;

VELA_HD inline scalar cmuKL(scalar Rt) {
    return (scalar(0.556) + scalar(0.108) * Rt) / (scalar(1.0) + scalar(0.308) * Rt + scalar(0.00837) * (Rt * Rt));
}
VELA_HD inline scalar cmuPrimeKL(scalar Rt) { return scalar(0.556) / (scalar(1.0) + scalar(0.277) * Rt); }

// Reads `name` from the start time when the file exists (OpenFOAM
// READ_IF_PRESENT), else a field of value v with calculated patches.
fv::volScalarField readIfPresent(const ModelContext& mc, const std::string& name, scalar v, io::FieldData& data,
                                 bool& read) {
    read = mc.caseRef.hasField(mc.fieldName(name), mc.startTime);
    if (read) return readModelField(mc, name, data);
    return fv::volScalarField(mc.U.context(), mc.fieldName(name), v, "calculated");
}

// a[i] = f over n entries (cells, or boundary faces).
void fillEpsilon(label n, scalar c3, const scalar* k, const scalar* L, const scalar* Cd, const scalar* LAD,
                 const Vec3* U, scalar* eps) {
    if (n <= 0) return;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar plain = (c3 * std::pow(k[i], scalar(1.5))) / L[i];
            const scalar canopy = Cd ? ((Cd[i] * LAD[i]) * mag(U[i])) * k[i] : scalar(0);
            eps[i] = maxS(plain, canopy);
        });
}

void fillFbv(label n, scalar mBeta, const Vec3* gradT, Vec3 g, scalar* f) {
    if (n <= 0) return;
    parallel_for(n, VELA_LAMBDA(label i) { f[i] = mBeta * dot(gradT[i], g); });
}

void fillRt(label n, const scalar* fBV, const scalar* k, const scalar* eps, scalar* Rt) {
    if (n <= 0) return;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar r = k[i] / eps[i];
            Rt[i] = fBV[i] * (r * r);
        });
}

void fillNut(label n, const scalar* Rt, const scalar* k, const scalar* L, scalar* nut, const scalar* active) {
    if (n <= 0) return;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            nut[i] = active && active[i] == 0 ? scalar(0) : (cmuKL(Rt[i]) * std::sqrt(k[i])) * L[i];
        });
}

void minLmax(label n, scalar Lmax, scalar* L) {
    if (n <= 0) return;
    parallel_for(n, VELA_LAMBDA(label i) { L[i] = minS(L[i], Lmax); });
}

}  // namespace

KL::KL(const ModelContext& mc, const io::Dictionary& coeffs)
    : EddyViscosity(mc),
      k_(readModelField(mc, "k", kData_)),
      L_(readIfPresent(mc, "L", 1, LData_, LRead_)),
      Rt_(readIfPresent(mc, "Rt", 0, RtData_, RtRead_)) {
    if (mc.services.rho())
        io::refuse("kL", "kL: the compressible form is not implemented (incompressible solvers only)");
    mc.U.context().registry().add(k_);
    c_.kappa = coeff(coeffs, "kappa", c_.kappa);
    c_.sigmak = coeff(coeffs, "sigmak", c_.sigmak);
    c_.beta = coeff(coeffs, "beta", c_.beta);
    c_.Cmu0 = coeff(coeffs, "Cmu0", c_.Cmu0);
    c_.Lmax = coeff(coeffs, "Lmax", c_.Lmax);
    c_.CbStable = coeff(coeffs, "CbStable", c_.CbStable);
    c_.CbUnstable = coeff(coeffs, "CbUnstable", c_.CbUnstable);

    readNutWallFunctions("kL");
    const auto& patches = mc.U.context().patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& kt = kData_.patches[i].type;
        if (kt.find("WallFunction") != std::string::npos && kt != "kqRWallFunction")
            throw std::runtime_error("kL: k boundary condition " + kt + " is not implemented");
    }
    wall_ = makeWallData(polyMesh_, mc.U.context().mesh().hostGeometry().cellCentres,
                         std::vector<bool>(patches.size(), false));
    y_.assign(caseWallDistance(mc, "kL").cells);

    const fs::path gp = fs::path(mc.caseRef.constantDir()) / "g";
    if (!fs::exists(gp)) throw std::runtime_error("kL: needs constant/g");
    io::ParseOptions po;
    po.caseDir = mc.caseRef.dir();
    g_ = fv::options_detail::readDimensionedVector(io::readDictionary(gp.string(), po), "value");
    bound(k_, kMin_);
}

void KL::validate() {
    // OpenFOAM's k patch fields are evaluated when read (slip,
    // zeroGradient-derived): the first nut on the boundary uses them.
    k_.correctBoundaryConditions();
    correctNut();
}

void KL::storeOldTimes() { k_.storeOldTime(); }

void KL::correctNut() {
    const fv::FvView v = k_.context().view();
    fillNut(v.m.nCells, Rt_.internal().data(), k_.internal().data(), L_.internal().data(), nut_.internal().data(),
            nullptr);
    fillNut(v.nBoundaryFaces, Rt_.boundary().data(), k_.boundary().data(), L_.boundary().data(), nut_.boundary().data(),
            v.boundaryActive);
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

// The canopy fields Cd and LAD when an option has read them (OpenFOAM's
// kL finds them in the registry: atmPlantCanopy*Source registers them).
void KL::canopyFields(const scalar*& Cdi, const scalar*& Cdb, const scalar*& LADi, const scalar*& LADb) const {
    const fv::FieldRegistry& r = k_.context().registry();
    const fv::volScalarField* Cd = fv::atmCaseField(r, "Cd");
    const fv::volScalarField* LAD = fv::atmCaseField(r, "LAD");
    Cdi = Cdb = LADi = LADb = nullptr;
    if (!Cd || !LAD) return;
    Cdi = Cd->internal().data();
    Cdb = Cd->boundary().data();
    LADi = LAD->internal().data();
    LADb = LAD->boundary().data();
}

void KL::stratify(const fv::volScalarField& fBV) {
    const label nc = k_.context().nCells();
    const Coeffs c = c_;
    const scalar* y = y_.data();
    const scalar* f = fBV.internal().data();
    const scalar* ki = k_.internal().data();
    scalar* L = L_.internal().data();
    scalar* Rt = Rt_.internal().data();
    const scalar cmu06 = std::pow(c.Cmu0, scalar(6.0)), cbu = std::pow(c.CbUnstable, scalar(-2.0));
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            // No canopyHeight field: the canopy length is 0, so Lg = kappa y.
            const scalar Lg = maxS(scalar(0), c.kappa * y[i]);
            if (y[i] > 0) {
                if (f[i] > 0) {
                    const scalar Lb = (c.CbStable * std::sqrt(ki[i])) / std::sqrt(f[i]);
                    L[i] = std::sqrt(sqr(Lg * Lb) / (sqr(Lg) + sqr(Lb)));
                } else {
                    const scalar r = Rt[i];
                    Rt[i] = minS(maxS(r, scalar(-1.0)), r - sqr(r + scalar(1.0)) / (r - scalar(1.0)));
                    L[i] = Lg * std::sqrt(scalar(1.0) - (cmu06 * cbu) * Rt[i]);
                }
            } else {
                L[i] = 0;
            }
        });
    minLmax(nc, c.Lmax, L);
    minLmax(L_.boundary().size(), c.Lmax, L_.boundary().data());
}

void KL::correct(bool finalIter) {
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells, nb = v.nBoundaryFaces;
    const Coeffs c = c_;

    // G = nut 2|devSymm(grad U)|^2.
    Array<scalar> G(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g = G.data();
        parallel_for(nc, VELA_LAMBDA(label i) { g[i] = ni[i] * (2 * magSqr(detail::dev(detail::symm(gu[i])))); });
    }
    const fv::volScalarField* T = k_.context().registry().scalarField("T");
    if (!T) throw std::runtime_error("kL: needs the temperature field T");
    fv::volScalarField fBV(k_.context(), "fBV", fv::volScalarField::Unset{}, "calculated");
    {
        const auto gradT = fv::fvc::grad(*T, schemes_.grad("grad(" + T->name() + ")"));
        fillFbv(nc, -c.beta, gradT.internal().data(), g_, fBV.internal().data());
        fillFbv(nb, -c.beta, gradT.boundary().data(), g_, fBV.boundary().data());
    }
    // epsilon = max(Cmu0^3 k^1.5/L, Cd LAD |U| k), bounded.
    fv::volScalarField eps(k_.context(), "epsilon", fv::volScalarField::Unset{}, "calculated");
    {
        const scalar *Cdi, *Cdb, *LADi, *LADb;
        canopyFields(Cdi, Cdb, LADi, LADb);
        const scalar c3 = (c.Cmu0 * c.Cmu0) * c.Cmu0;
        fillEpsilon(nc, c3, k_.internal().data(), L_.internal().data(), Cdi, LADi, U_.internal().data(),
                    eps.internal().data());
        fillEpsilon(nb, c3, k_.boundary().data(), L_.boundary().data(), Cdb, LADb, U_.boundary().data(),
                    eps.boundary().data());
        bound(eps, epsilonMin_);
    }
    // SuSp coefficients (Pb - epsilon)/k, Pb = -fBV CmuPrime sqrt(k) L.
    Array<scalar> a(nc), b(nc), cs(nc);
    {
        const auto divU = this->divU();
        const scalar* dU = divU.internal().data();
        const scalar* f = fBV.internal().data();
        const scalar* ki = k_.internal().data();
        const scalar* Li = L_.internal().data();
        const scalar* Rt = Rt_.internal().data();
        const scalar* ei = eps.internal().data();
        scalar* ap = a.data();
        scalar* bp = b.data();
        scalar* cp = cs.data();
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar nutPrime = (cmuPrimeKL(Rt[i]) * std::sqrt(ki[i])) * Li[i];
                const scalar Pb = -f[i] * nutPrime;
                // == + SuSp(x), x = (Pb - epsilon)/k: OpenFOAM's SuSp splits
                // by the sign of x before the right-hand side is negated, so
                // a sink (x < 0) is explicit and a source implicit.
                const scalar x = (Pb - ei[i]) / ki[i];
                ap[i] = -maxS(x, scalar(0));
                cp[i] = minS(x, scalar(0)) * ki[i];
                bp[i] = (scalar(2.0) / scalar(3.0)) * dU[i];
            });
    }
    {
        const auto D = diffusivity("DkEff", c.sigmak);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        rhoScale(G);
        rhoScale(b);
        eqn.addSource(G, 1);
        eqn.addSp(a);
        eqn.addSource(cs, 1);
        eqn.addSuSp(b);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }
    fillRt(nc, fBV.internal().data(), k_.internal().data(), eps.internal().data(), Rt_.internal().data());
    fillRt(nb, fBV.boundary().data(), k_.boundary().data(), eps.boundary().data(), Rt_.boundary().data());
    stratify(fBV);
    correctNut();
}

std::vector<io::FieldData> KL::writeData() const {
    io::DimensionSet dimL, dimless;
    dimL.exponents = {0, 1, 0, 0, 0, 0, 0};
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_),
            LRead_ ? solvers::toFieldData(L_, LData_) : solvers::toFieldData(L_, dimL),
            RtRead_ ? solvers::toFieldData(Rt_, RtData_) : solvers::toFieldData(Rt_, dimless)};
}

}  // namespace vela::models
