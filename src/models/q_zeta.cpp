// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// q-zeta low-Reynolds model, matching OpenFOAM v1912's incompressible
// qZeta. With Rt = q k/(2 nu zeta):
//   fMu = exp(-6/(1 + Rt/50)^2) (1 + 3 exp(-Rt/10)), or with `anisotropic`
//         exp((-2.5 + Rt/20)/(1 + Rt/130)^3),
//   f2 = 1 - 0.3 exp(-Rt^2), nut = Cmu fMu k^2/epsilon,
//   G = nut/(2q) 2 |symm(grad U)|^2, E = nu nut/q |grad grad U|^2,
//   zeta: (2 C1 - 1) G zeta/q - SuSp((2 C2 f2 - 1) zeta/q) + E,
//   q: G - Sp(zeta/q), then k = q^2 and epsilon = 2 q zeta.
// q and zeta start from sqrt(k) and epsilon/(2q) and take k's and
// epsilon's patch types. All field work runs in device kernels.
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::coeff;
using detail::sqr;

namespace {

VELA_HD inline scalar qZetaFMu(scalar q, scalar k, scalar nu, scalar zeta, bool aniso) {
    const scalar Rt = q * k / (scalar(2.0) * nu * zeta);
    if (aniso) {
        const scalar a = scalar(1) + Rt / scalar(130.0);
        return std::exp((-scalar(2.5) + Rt / scalar(20.0)) / (a * (a * a)));
    }
    return std::exp(scalar(-6.0) / sqr(scalar(1) + Rt / scalar(50.0))) *
           (scalar(1) + scalar(3.0) * std::exp(-Rt / scalar(10.0)));
}

bool qZetaPatchType(const std::string& t) {
    return t == "fixedValue" || t == "zeroGradient" || t == "inletOutlet" || t == "calculated" || t == "empty" ||
           t == "symmetryPlane" || t == "symmetry" || t == "wedge" || t == "cyclic" || t == "processor";
}

std::string listText(const std::vector<double>& v) {
    std::string text = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    char buf[40];
    for (std::size_t k = 0; k < v.size(); ++k) {
        std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", v[k]);
        text += buf;
    }
    return text + ")";
}

}  // namespace

QZeta::QZeta(const ModelContext& mc, const io::Dictionary& coeffs)
    : KEpsilon(mc, FieldsOnly{}, "qZeta"),
      q_(solvers::makeVolField<scalar>(mc.U.context(), qData_ = startData(mc, kData_, "q", true))),
      zeta_(solvers::makeVolField<scalar>(mc.U.context(), zetaData_ = startData(mc, epsData_, "zeta", false))) {
    Cmu_ = coeff(coeffs, "Cmu", Cmu_);
    C1_ = coeff(coeffs, "C1", C1_);
    C2_ = coeff(coeffs, "C2", C2_);
    sigmaZeta_ = coeff(coeffs, "sigmaZeta", sigmaZeta_);
    coeffs.readIfPresent("anisotropic", anisotropic_);
    qMin_ = std::sqrt(kMin_);
    zetaMin_ = epsilonMin_ / (2 * qMin_);
    if (foundation_)
        boundZeta13();
    else
        bound(zeta_, zetaMin_);
}

void QZeta::boundZeta13() {
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_, nutMax = nutMaxCoeff13_, nu0 = nu_;
    const scalar* qi = q_.internal().data();
    const scalar* nuc = nuCells();
    scalar* zi = zeta_.internal().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar q = qi[c];
            const scalar b = (Cmu * (q * (q * q))) / ((2 * nutMax) * (nuc ? nuc[c] : nu0));
            if (zi[c] < b) zi[c] = b;
        });
    const label nb = v.nBoundaryFaces;
    if (nb == 0) return;
    const scalar* qb = q_.boundary().data();
    const scalar* nub = nuFaces();
    const scalar* zb = zeta_.boundary().data();
    Array<scalar> vals(nb);
    scalar* o = vals.data();
    parallel_for(
        nb, VELA_LAMBDA(label f) {
            const scalar q = qb[f];
            const scalar b = (Cmu * (q * (q * q))) / ((2 * nutMax) * (nub ? nub[f] : nu0));
            o[f] = zb[f] < b ? b : zb[f];
        });
    detail::assignBoundaryValues(zeta_, o);
}

io::FieldData QZeta::startData(const ModelContext& mc, const io::FieldData& from, const std::string& name,
                               bool isQ) const {
    const std::string n = mc.fieldName(name);
    if (foundation_ && mc.caseRef.hasField(n, mc.startTime)) {
        io::FieldData d = mc.caseRef.readField(n, mc.startTime);
        d.name = n;
        return d;
    }
    return derivedData(from, name, isQ);
}

io::FieldData QZeta::derivedData(const io::FieldData& from, const std::string& name, bool isQ) const {
    const fv::FvContext& ctx = k_.context();
    const std::vector<scalar> ki = k_.internalToHost(), kb = k_.boundaryToHost();
    const std::vector<scalar> ei = epsilon_.internalToHost(), eb = epsilon_.boundaryToHost();
    // OpenFOAM 13/14: q = sqrt(max(k, kMin)) and zeta = epsilon/(2 q) of
    // the q just constructed (read or derived).
    std::vector<scalar> qi, qb;
    if (foundation_ && !isQ) {
        qi = q_.internalToHost();
        qb = q_.boundaryToHost();
    }
    const scalar kMin = foundation_ ? kMin_ : scalar(0);
    std::size_t at = 0;
    bool onBoundary = false;
    auto value = [&](scalar k, scalar e) -> double {
        const std::size_t i = at++;
        if (foundation_ && !isQ) return e / (scalar(2.0) * (onBoundary ? qb[i] : qi[i]));
        const scalar q = std::sqrt(k > kMin ? k : kMin);
        return isQ ? q : e / (scalar(2.0) * q);
    };
    io::FieldData d = from;
    d.name = name;
    d.internalUniform = false;
    d.internal.clear();
    for (std::size_t c = 0; c < ki.size(); ++c) d.internal.push_back(value(ki[c], ei[c]));
    onBoundary = true;
    const auto& patches = ctx.patches();
    const label nInt = ctx.nInternalFaces();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        io::PatchFieldData& pd = d.patches[i];
        if (!qZetaPatchType(pd.type))
            throw std::runtime_error("qZeta: " + from.name + " boundary condition " + pd.type + " on patch " +
                                     patches[i].name +
                                     " is not implemented (q and zeta take the types of k and epsilon; "
                                     "fixedValue, zeroGradient, inletOutlet and constraint types work)");
        io::Dictionary dict;
        dict.setText("type", pd.type);
        pd.value.clear();
        pd.valueUniform = false;
        pd.hasValue = patches[i].size > 0 && pd.type != "empty";
        if (pd.hasValue) {
            for (label f = 0; f < patches[i].size; ++f) {
                const label b = patches[i].start - nInt + f;
                at = static_cast<std::size_t>(b);
                pd.value.push_back(value(kb[b], eb[b]));
            }
            dict.setText("value", listText(pd.value));
        }
        if (pd.type == "inletOutlet") dict.setText("inletValue", "uniform 0");
        pd.dict = dict;
    }
    return d;
}

void QZeta::validate() { correctNutQZeta(); }

void QZeta::storeOldTimes() {
    KEpsilon::storeOldTimes();
    q_.storeOldTime();
    zeta_.storeOldTime();
}

void QZeta::correctNutQZeta() {
    const fv::FvView v = k_.context().view();
    const scalar Cmu = Cmu_, nu0 = nu_;
    const bool aniso = anisotropic_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* qi = q_.internal().data();
    const scalar* qb = q_.boundary().data();
    const scalar* zi = zeta_.internal().data();
    const scalar* zb = zeta_.boundary().data();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* ei = epsilon_.internal().data();
    const scalar* eb = epsilon_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            const scalar fMu = qZetaFMu(qi[c], ki[c], vc ? vc[c] : nu0, zi[c], aniso);
            ni[c] = Cmu * fMu * (ki[c] * ki[c]) / ei[c];
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) {
                nb[b] = 0;
                return;
            }
            const scalar fMu = qZetaFMu(qb[b], kb[b], vf ? vf[b] : nu0, zb[b], aniso);
            nb[b] = Cmu * fMu * (kb[b] * kb[b]) / eb[b];
        });
    nutWallFunctions(k_);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void QZeta::updateKEpsilon() {
    const fv::FvView v = k_.context().view();
    const scalar* qi = q_.internal().data();
    const scalar* zi = zeta_.internal().data();
    scalar* ki = k_.internal().data();
    scalar* ei = epsilon_.internal().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            ki[c] = qi[c] * qi[c];
            ei[c] = 2 * qi[c] * zi[c];
        });
    // Assignment leaves fixedValue patches unchanged (as in OpenFOAM); the
    // other patches are evaluated from the cells.
    k_.correctBoundaryConditions();
    epsilon_.correctBoundaryConditions();
}

void QZeta::correct(bool finalIter) {
    const fv::FvContext& ctx = k_.context();
    const label nc = ctx.view().m.nCells;
    const scalar nu0 = nu_;
    const scalar* vc = nuCells();

    Array<scalar> G(nc), E(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        magSqrGradGrad(U_, schemes_, E);
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        const scalar* qi = q_.internal().data();
        scalar* g = G.data();
        scalar* e = E.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                g[c] = ni[c] / (scalar(2.0) * qi[c]) * 2 * magSqr(symm(gu[c]));
                e[c] = (vc ? vc[c] : nu0) * ni[c] / qi[c] * e[c];
            });
    }

    Array<scalar> sp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* sup = su.data();

    // zeta equation.
    {
        const scalar C1 = C1_, C2 = C2_;
        const scalar* qi = q_.internal().data();
        const scalar* zi = zeta_.internal().data();
        const scalar* ki = k_.internal().data();
        const scalar* g = G.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar nu = vc ? vc[c] : nu0;
                const scalar Rt = qi[c] * ki[c] / (scalar(2.0) * nu * zi[c]);
                const scalar f2 = scalar(1) - scalar(0.3) * std::exp(-sqr(Rt));
                sup[c] = (scalar(2.0) * C1 - 1) * g[c] * zi[c] / qi[c];
                spp[c] = ((scalar(2.0) * C2) * f2 - scalar(1.0)) * zi[c] / qi[c];
            });
        const auto D = diffusivity("DzetaEff", sigmaZeta_);
        fv::fvScalarMatrix eqn = transportMatrix(zeta_, D);
        eqn.addSuSp(sp);
        eqn.addSource(su, 1);
        eqn.addSource(E, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        if (foundation_)
            boundZeta13();
        else
            bound(zeta_, zetaMin_);
    }

    // q equation.
    {
        const scalar* qi = q_.internal().data();
        const scalar* zi = zeta_.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { spp[c] = zi[c] / qi[c]; });
        const auto D = diffusivity("DqEff", 1);
        fv::fvScalarMatrix eqn = transportMatrix(q_, D);
        eqn.addSource(G, 1);
        eqn.addSp(sp);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(q_, qMin_);
        if (foundation_) boundZeta13();
    }

    updateKEpsilon();
    correctNutQZeta();
}

std::vector<io::FieldData> QZeta::writeData() const {
    std::vector<io::FieldData> out = KEpsilon::writeData();
    out.push_back(solvers::toFieldData(q_, qData_));
    out.push_back(solvers::toFieldData(zeta_, zetaData_));
    return out;
}

}  // namespace vela::models
