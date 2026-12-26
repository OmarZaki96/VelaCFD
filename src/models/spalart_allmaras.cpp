// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Spalart-Allmaras one-equation model (Spalart & Allmaras 1994, without the
// ft2 trip term), matching OpenFOAM v1912 SpalartAllmaras: transport of
// nuTilda with production Cb1 Stilda nuTilda, the Cb2 |grad nuTilda|^2 term
// and wall destruction Cw1 fw (nuTilda/y)^2; nut = nuTilda fv1. All field
// work runs in device kernels.
#include <cmath>
#include <memory>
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

    readNutWallFunctions("SpalartAllmaras");
    if (!nutkPatches_.empty()) {
        // OpenFOAM's SpalartAllmaras has no k (k() is a zero field), so
        // nutkWallFunction gives nut = 0 on these walls, here as there.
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

fv::volScalarField SpalartAllmaras::fv1Field() const {
    fv::volScalarField f(nuTilda_.context(), "fv1", scalar(0), "calculated");
    const fv::FvView v = nut_.context().view();
    const scalar nu = nu_, Cv1 = c_.Cv1;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ti = nuTilda_.internal().data();
    const scalar* tb = nuTilda_.boundary().data();
    scalar* fi = f.internal().data();
    scalar* fb = f.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { fi[c] = fv1(ti[c] / (vc ? vc[c] : nu), Cv1); });
    parallel_for(
        v.nBoundaryFaces,
        VELA_LAMBDA(label b) { fb[b] = v.boundaryActive[b] != 0 ? fv1(tb[b] / (vf ? vf[b] : nu), Cv1) : scalar(0); });
    return f;
}

void SpalartAllmaras::correctNut(const fv::volScalarField* fv1Old) {
    const fv::FvView v = nut_.context().view();
    const scalar nu = nu_, Cv1 = c_.Cv1;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ti = nuTilda_.internal().data();
    const scalar* tb = nuTilda_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    if (fv1Old) {
        const scalar* fi = fv1Old->internal().data();
        const scalar* fb = fv1Old->boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ti[c] * fi[c]; });
        parallel_for(
            v.nBoundaryFaces, VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? tb[b] * fb[b] : scalar(0); });
    } else {
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ti[c] * fv1(ti[c] / (vc ? vc[c] : nu), Cv1); });
        parallel_for(
            v.nBoundaryFaces, VELA_LAMBDA(label b) {
                nb[b] = v.boundaryActive[b] != 0 ? tb[b] * fv1(tb[b] / (vf ? vf[b] : nu), Cv1) : scalar(0);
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

    // OpenFOAM 13 and 14 take fv1 from the nuTilda before the solve (and before
    // its boundary update) and set nut = nuTilda fv1 with it afterwards.
    std::unique_ptr<fv::volScalarField> fv1Old;
    if (foundation_) fv1Old = std::make_unique<fv::volScalarField>(fv1Field());

    Array<scalar> sp(nc), su(nc);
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
        // OpenFOAM's SMALL in max(Stilda, small): DBL_EPSILON in OpenFOAM 13 and 14.
        const scalar small = foundation_ && sizeof(scalar) == 8 && io::foundationCompressibleForms()
                                 ? scalar(io::openfoamSmall())
                                 : detail::kSmall;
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
                sup[i] = c.Cb1 * Stilda * nt + c.Cb2 / c.sigmaNut * magSqr(gn[i]);
                spp[i] = c.Cw1 * fw * nt / sqr(y[i]);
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

    correctNut(fv1Old.get());
}

std::vector<io::FieldData> SpalartAllmaras::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(nuTilda_, nuTildaData_)};
}

}  // namespace vela::models
