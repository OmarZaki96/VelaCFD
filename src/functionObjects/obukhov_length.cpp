// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's ObukhovLength function object (atmosphericModels): at
// every execute, with B = alphat beta (grad T . g)/rho (rho the registered
// field, else rhoRef),
//   Ustar         = sqrt(max(nut sqrt(2 |symm(grad U)|^2), VSMALL))
//   ObukhovLength = -min(ROOTVGREAT, Ustar^3/(sign(B) kappa max(|B|, VSMALL)))
// on cells and boundary faces. Both fields have zeroGradient patches and are written
// at write times.

#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace obukhov_detail {

// L, Ustar and B on n cells or faces (signFrom: the values whose sign
// denom takes, null for B itself).
void obukhovKernel(label n, const scalar* nut, const Tensor* gU, const scalar* alphat, const Vec3* gT,
                   const scalar* rho, scalar rhoRef, scalar beta, Vec3 g, scalar kappa, const scalar* signFrom,
                   scalar* L, scalar* Ustar, scalar* B) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            scalar b = (alphat[i] * beta) * dot(gT[i], g);
            b = b / (rho ? rho[i] : rhoRef);
            B[i] = b;
            const Tensor& G = gU[i];
            const scalar xy = scalar(0.5) * (G.xy + G.yx), xz = scalar(0.5) * (G.xz + G.zx),
                         yz = scalar(0.5) * (G.yz + G.zy);
            const scalar m2 = G.xx * G.xx + 2 * (xy * xy) + 2 * (xz * xz) + G.yy * G.yy + 2 * (yz * yz) + G.zz * G.zz;
            scalar u = nut[i] * std::sqrt(2 * m2);
            const scalar vsmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);
            u = u > vsmall ? u : vsmall;
            u = std::sqrt(u);
            Ustar[i] = u;
            const scalar sb = signFrom ? signFrom[i] : b;
            const scalar sgn = sb >= 0 ? scalar(1) : scalar(-1);
            const scalar mb = std::abs(b);
            const scalar denom = sgn * (kappa * (mb > vsmall ? mb : vsmall));
            const scalar r = ((u * u) * u) / denom;
            const scalar rootVGreat = sizeof(scalar) == 4 ? scalar(1e18) : scalar(1e150);
            L[i] = -(rootVGreat < r ? rootVGreat : r);
        });
}

}  // namespace obukhov_detail

ObukhovLength::ObukhovLength(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    UName_ = dict.getOrDefault<std::string>("U", "U");
    resultName1_ = dict.getOrDefault<std::string>("ObukhovLength", "ObukhovLength");
    resultName2_ = dict.getOrDefault<std::string>("Ustar", "Ustar");
    if (UName_ != "U" && resultName1_ == "ObukhovLength") resultName1_ += "(" + UName_ + ")";
    // (v2412 compares resultName1 with "Ustar" here, so Ustar keeps its name.)
    rhoRef_ = static_cast<scalar>(dict.getOrDefault<double>("rhoRef", 1.0));
    kappa_ = static_cast<scalar>(dict.getOrDefault<double>("kappa", 0.4));
    beta_ = static_cast<scalar>(dict.getOrDefault<double>("beta", 3e-3));
    if (!(beta_ > scalar(1e-15))) throw std::runtime_error(dict.path() + "/beta: must be positive");
    // result1/result2 are documented but never read (v2412 reads the result
    // names from ObukhovLength and Ustar).
    for (const char* k : {"result1", "result2"})
        if (const io::Entry* e = dict.findEntry(k)) e->markUsed();
    const std::filesystem::path gp = std::filesystem::path(host.caseRef().constantDir()) / "g";
    if (!std::filesystem::exists(gp)) throw std::runtime_error(dict.path() + ": ObukhovLength needs constant/g");
    io::ParseOptions po;
    po.caseDir = host.caseRef().dir();
    const io::Dictionary gd = io::readDictionary(gp.string(), po);
    g_ = gd.get<Vec3>("value");
}

void ObukhovLength::execute() {
    const fv::FvContext& ctx = host_.context();
    auto need = [&](const fv::volScalarField* f, const std::string& n) {
        if (!f) throw std::runtime_error("function object " + name_ + ": field " + n + " not found");
        return f;
    };
    const fv::volScalarField& nut = *need(scalarField("nut"), "nut");
    const fv::volScalarField& alphat = *need(scalarField("alphat"), "alphat");
    const fv::volScalarField& T = *need(scalarField("T"), "T");
    const fv::volVectorField* U = vectorField(UName_);
    if (!U) throw std::runtime_error("function object " + name_ + ": field " + UName_ + " not found");
    const fv::volScalarField* rho = scalarField("rho");
    if (!L_) {
        L_ = std::make_unique<fv::volScalarField>(ctx, resultName1_, scalar(0), "calculated");
        Ustar_ = std::make_unique<fv::volScalarField>(ctx, resultName2_, scalar(0), "calculated");
        const io::DimensionSet dl = solvers::dimensions(0, 1, 0), du = solvers::dimensions(0, 1, -1);
        publish(*L_, &dl);
        publish(*Ustar_, &du);
    }
    const auto gT = fv::fvc::grad(T, host_.schemes().grad("grad(" + T.name() + ")"));
    const auto gU = fv::fvc::grad(*U, host_.schemes().grad("grad(" + U->name() + ")"));
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces();
    Array<scalar> B(nc > nb ? nc : nb);
    obukhov_detail::obukhovKernel(nc, nut.internal().data(), gU.internal().data(), alphat.internal().data(),
                                  gT.internal().data(), rho ? rho->internal().data() : nullptr, rhoRef_, beta_, g_,
                                  kappa_, nullptr, L_->internal().data(), Ustar_->internal().data(), B.data());
    // (Coupled patches are interior faces here: OpenFOAM's owner-cell sign
    // on them never reaches the written fields.)
    obukhov_detail::obukhovKernel(nb, nut.boundary().data(), gU.boundary().data(), alphat.boundary().data(),
                                  gT.boundary().data(), rho ? rho->boundary().data() : nullptr, rhoRef_, beta_, g_,
                                  kappa_, nullptr, L_->boundary().data(), Ustar_->boundary().data(), B.data());
}

void ObukhovLength::write() {
    if (!L_) return;
    writeField(solvers::toFieldData(*L_, solvers::dimensions(0, 1, 0), "zeroGradient"));
    writeField(solvers::toFieldData(*Ustar_, solvers::dimensions(0, 1, -1), "zeroGradient"));
}

}  // namespace vela::functionObjects
