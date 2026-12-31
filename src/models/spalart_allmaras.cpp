// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Spalart-Allmaras one-equation model (Spalart & Allmaras 1994, without the
// ft2 trip term), matching OpenFOAM v1912 SpalartAllmaras: transport of
// nuTilda with production Cb1 Stilda nuTilda, the Cb2 |grad nuTilda|^2 term
// and wall destruction Cw1 fw (nuTilda/y)^2; nut = nuTilda fv1. All field
// work runs in device kernels.
#include <cmath>
#include <stdexcept>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::coeff;
using detail::maxS;
using detail::minS;
using detail::readModelField;
using detail::sqr;

namespace {

VELA_HD inline scalar pow3(scalar a) { return a * a * a; }
VELA_HD inline scalar pow6(scalar a) { return pow3(a) * pow3(a); }

VELA_HD inline scalar fv1(scalar chi, scalar Cv1) {
    const scalar chi3 = pow3(chi);
    return chi3 / (chi3 + pow3(Cv1));
}

}  // namespace

SpalartAllmaras::SpalartAllmaras(const ModelContext& mc, const io::Dictionary& coeffs)
    : EddyViscosity(mc),
      nuTilda_(readModelField(mc, "nuTilda", nuTildaData_)),
      kZero_(mc.U.context(), "k", scalar(0), "zeroGradient") {
    mc.U.context().registry().add(nuTilda_);
    c_.sigmaNut = coeff(coeffs, "sigmaNut", c_.sigmaNut);
    c_.kappa = coeff(coeffs, "kappa", c_.kappa);
    c_.Cb1 = coeff(coeffs, "Cb1", c_.Cb1);
    c_.Cb2 = coeff(coeffs, "Cb2", c_.Cb2);
    c_.Cw2 = coeff(coeffs, "Cw2", c_.Cw2);
    c_.Cw3 = coeff(coeffs, "Cw3", c_.Cw3);
    c_.Cv1 = coeff(coeffs, "Cv1", c_.Cv1);
    c_.Cs = coeff(coeffs, "Cs", c_.Cs);
    c_.Cw1 = c_.Cb1 / sqr(c_.kappa) + (1 + c_.Cb2) / c_.sigmaNut;
    if (io::v2412Dialect() && !io::foundationDialect()) {
        // v2412 SpalartAllmarasBase: the trip term, a switch off by default.
        c_.ft2 = coeffs.getOrDefault<bool>("ft2", false);
        c_.Ct3 = coeff(coeffs, "Ct3", c_.Ct3);
        c_.Ct4 = coeff(coeffs, "Ct4", c_.Ct4);
    }

    readNutWallFunctions("SpalartAllmaras");
    if (!nutkPatches_.empty()) {
        // v1912's and OpenFOAM 13's SpalartAllmaras have no k (k() is a zero
        // field), so nutkWallFunction gives nut = 0 on these walls; v2412
        // estimates k from nuTilda and the strain rate (correctNut).
        if (!io::esiSince(2106))
            svc_.log() << "SpalartAllmaras: nutkWallFunction evaluates with k = 0 (nut = 0 on the wall)\n";
    }
    const auto& patches = mc.U.context().patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& t = nuTildaData_.patches[i].type;
        if (t.find("WallFunction") != std::string::npos)
            throw std::runtime_error("SpalartAllmaras: nuTilda boundary condition " + t + " is not implemented");
    }
    wall_ = makeWallData(polyMesh_, mc.U.context().mesh().hostGeometry().cellCentres,
                         std::vector<bool>(patches.size(), false), {}, foundation_);
    WallDistance wd = caseWallDistance(mc, "SpalartAllmaras");
    y_.assign(wd.cells);
    yBoundary_ = std::move(wd.boundary);
}

void SpalartAllmaras::meshMoved() {
    EddyViscosity::meshMoved();
    if (!wallDistMoveDue(mc_)) return;
    WallDistance prev;
    prev.cells = y_.toHost();
    prev.boundary = yBoundary_;
    WallDistance wd = caseWallDistance(mc_, "SpalartAllmaras", false, &prev);
    y_.assign(wd.cells);
    yBoundary_ = std::move(wd.boundary);
}

void SpalartAllmaras::recomputeWallDistance() {
    EddyViscosity::meshMoved();
    WallDistance wd = caseWallDistance(mc_, "SpalartAllmaras");
    y_.assign(wd.cells);
    yBoundary_ = std::move(wd.boundary);
}

void SpalartAllmaras::validate() { correctNut(); }

void SpalartAllmaras::storeOldTimes() { nuTilda_.storeOldTime(); }

void SpalartAllmaras::storeFv1() {
    const fv::FvView v = nut_.context().view();
    const scalar nu = nu_, Cv1 = c_.Cv1;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ti = nuTilda_.internal().data();
    const scalar* tb = nuTilda_.boundary().data();
    fv1Cells_.resize(v.m.nCells);
    fv1Faces_.resize(v.nBoundaryFaces);
    scalar* fc = fv1Cells_.data();
    scalar* fb = fv1Faces_.data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { fc[c] = fv1(ti[c] / (vc ? vc[c] : nu), Cv1); });
    parallel_for(v.nBoundaryFaces, VELA_LAMBDA(label b) { fb[b] = fv1(tb[b] / (vf ? vf[b] : nu), Cv1); });
}

void SpalartAllmaras::correctNut(bool lagged) {
    const fv::FvView v = nut_.context().view();
    const scalar nu = nu_, Cv1 = c_.Cv1;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ti = nuTilda_.internal().data();
    const scalar* tb = nuTilda_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    if (lagged) {
        const scalar* fc = fv1Cells_.data();
        const scalar* fb = fv1Faces_.data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ti[c] * fc[c]; });
        parallel_for(
            v.nBoundaryFaces, VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? tb[b] * fb[b] : scalar(0); });
    } else {
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ti[c] * fv1(ti[c] / (vc ? vc[c] : nu), Cv1); });
        parallel_for(
            v.nBoundaryFaces, VELA_LAMBDA(label b) {
                nb[b] = v.boundaryActive[b] != 0 ? tb[b] * fv1(tb[b] / (vf ? vf[b] : nu), Cv1) : scalar(0);
            });
    }
    if ((!nutkPatches_.empty() || !nutkRoughPatches_.empty() || !nutkAtmRoughPatches_.empty()) && io::esiSince(2106)) {
        // v2412 SpalartAllmarasBase::k() is an estimate (Bredberg eq. 4.50):
        // cbrt(fv1) nuTilda sqrt(2/Cmu) |symm(grad(U))| with Cmu 0.09, of the
        // nuTilda nut was just made from (v1912 and OpenFOAM 13: zero).
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        scalar* kc = kZero_.internal().data();
        const scalar s2c = std::sqrt(scalar(2) / scalar(0.09));
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label c) {
                const scalar f1 = fv1(ti[c] / (vc ? vc[c] : nu), Cv1);
                kc[c] = std::cbrt(f1) * ti[c] * s2c * std::sqrt(magSqr(symm(gu[c])));
            });
    }
    nutWallFunctions(kZero_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void SpalartAllmaras::correct(bool finalIter) {
    const label nc = nuTilda_.context().nCells();
    const Coeffs c = c_;
    const scalar nu = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();

    Array<scalar> sp(nc), su(nc);
    // OpenFOAM 13/14 (Foundation) set nut from the fv1 of the nuTilda
    // before the solve (correctNut(fv1)); v1912 and v2412 recompute it.
    const bool lagFv1 = io::foundationDialect();
    if (lagFv1) storeFv1();
    // OpenFOAM's right-hand side (fvOptions, fvm::Sp) is built first: grad(nuTilda)
    // and DnuTildaEff see the updated boundary values.
    updateBoundaryCoeffs(nuTilda_);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const auto gradNt = fv::fvc::grad(nuTilda_, schemes_.grad("grad(" + nuTilda_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const Vec3* gn = gradNt.internal().data();
        const scalar* ti = nuTilda_.internal().data();
        const scalar* y = y_.data();
        scalar* spp = sp.data();
        scalar* sup = su.data();
        const scalar small = detail::kSmall;
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                const scalar nt = ti[i];
                const scalar chi = nt / (vc ? vc[i] : nu);
                const scalar f1 = fv1(chi, c.Cv1);
                const scalar f2 = 1 - chi / (1 + chi * f1);
                const scalar Omega = std::sqrt(scalar(2)) * std::sqrt(magSqr(detail::skew(gu[i])));
                const scalar ky2 = sqr(c.kappa * y[i]);
                const scalar Stilda = maxS(Omega + f2 * nt / ky2, c.Cs * Omega);
                const scalar r = minS(nt / (maxS(Stilda, small) * ky2), scalar(10));
                const scalar g = r + c.Cw2 * (pow6(r) - r);
                const scalar fw = g * std::pow((1 + pow6(c.Cw3)) / (pow6(g) + pow6(c.Cw3)), scalar(1.0) / scalar(6.0));
                if (c.ft2) {
                    // v2412: production times (1 - ft2), destruction less
                    // Cb1/kappa^2 ft2.
                    const scalar ft2 = c.Ct3 * std::exp(-c.Ct4 * sqr(chi));
                    sup[i] = c.Cb1 * Stilda * nt * (1 - ft2) + c.Cb2 / c.sigmaNut * magSqr(gn[i]);
                    spp[i] = (c.Cw1 * fw - c.Cb1 / sqr(c.kappa) * ft2) * nt / sqr(y[i]);
                } else {
                    sup[i] = c.Cb1 * Stilda * nt + c.Cb2 / c.sigmaNut * magSqr(gn[i]);
                    spp[i] = c.Cw1 * fw * nt / sqr(y[i]);
                }
            });
    }

    // DnuTildaEff = (nuTilda + nu)/sigmaNut on cells and boundary faces.
    fv::volScalarField D(nuTilda_.context(), "DnuTildaEff", scalar(0), "calculated");
    {
        const scalar rs = scalar(1) / c.sigmaNut;
        const scalar* ti = nuTilda_.internal().data();
        const scalar* tb = nuTilda_.boundary().data();
        scalar* di = D.internal().data();
        scalar* db = D.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label i) { di[i] = (ti[i] + (vc ? vc[i] : nu)) * rs; });
        parallel_for(D.boundary().size(), VELA_LAMBDA(label b) { db[b] = (tb[b] + (vf ? vf[b] : nu)) * rs; });
    }
    fv::fvScalarMatrix eqn = transportMatrix(nuTilda_, D);
    rhoScale(su);
    rhoScale(sp);
    eqn.addSp(sp);
    eqn.addSource(su, 1);
    relax(eqn, finalIter);
    solve(eqn, finalIter);
    bound(nuTilda_, scalar(0));
    nuTilda_.correctBoundaryConditions();

    correctNut(lagFv1);
}

std::vector<io::FieldData> SpalartAllmaras::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(nuTilda_, nuTildaData_)};
}

}  // namespace vela::models
