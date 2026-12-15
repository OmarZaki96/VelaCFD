// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's volumeBlockage fvModel (translated to type
// foundationVolumeBlockage; volumeFractionSource is its old name): a part
// alpha of each cell's volume, read from constant/alpha.<volumePhase>, is
// blocked, B = 1 - alpha the open part. The flux and velocity stay
// superficial and every equation takes the terms that turn it into the
// equation of the open volume (on the right-hand side, A = alpha):
//   U:          - div(interpolate(A/B) phi, U)            (div(phi,U) scheme)
//   any other:  - A/B div(phi, psi) + laplacian(D, psi)
//               - 1/B laplacian(B D, psi)       (laplacian(nuEff,psi) scheme)
// with D = nuEff = nu + nut in the incompressible solvers (every field's
// diffusivity is the momentum one in OpenFOAM 13), whose pressure equation
// takes nothing. Compressible solvers (mass flux phi): D = kappaEff/Cpv for
// the energy he, rho nuEff for other fields, and the continuity equations
// (rhoEqn and the pressure equation) take the mass source -A/B div(phi).

#include <cmath>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::fv {

namespace fs = std::filesystem;

// Every row c of M times a[c] (OpenFOAM's volScalarField*fvMatrix): the
// diagonal, source, the off-diagonal coefficients of the row (upper in the
// owner's row, lower in the neighbour's) and the boundary coefficients of
// the face's cell. Public free function: it holds device lambdas.
void scaleMatrixRows(fvScalarMatrix& M, const volScalarField& a) {
    const FvMeshView m = M.context().mesh().view();
    const label nc = M.context().nCells();
    const label nf = M.ldu().nFaces();
    const label nb = M.context().nBoundaryFaces();
    const label nInt = m.nInternalFaces;
    const scalar* ac = a.internal().data();
    scalar* d = M.ldu().diag().data();
    scalar* s = M.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            d[c] *= ac[c];
            s[c] *= ac[c];
        });
    const linalg::LduAddressingView addr = M.ldu().addressing().view();
    const label* lo = addr.lowerAddr;
    const label* up = addr.upperAddr;
    if (M.ldu().asymmetric()) {
        scalar* u = M.ldu().upper().data();
        scalar* l = M.ldu().lower().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                u[f] *= ac[lo[f]];
                l[f] *= ac[up[f]];
            });
    } else {
        // Symmetric: lower() makes the separate copy first.
        scalar* l = M.ldu().lower().data();
        scalar* u = M.ldu().upper().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                u[f] *= ac[lo[f]];
                l[f] *= ac[up[f]];
            });
    }
    scalar* ic = M.internalCoeffs().data();
    scalar* bc = M.boundaryCoeffs().data();
    const label* own = m.owner;
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            const scalar x = ac[own[nInt + b]];
            ic[b] *= x;
            bc[b] *= x;
        });
}

namespace {

class FoundationVolumeBlockage final : public FvOption {
public:
    FoundationVolumeBlockage(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        UName_ = c.getOrDefault<std::string>("U", "U");
        phiName_ = c.getOrDefault<std::string>("phi", "phi");
        c.getOrDefault<std::string>("rho", "rho");
        const std::string phase = c.get<std::string>("volumePhase");
        if ((host.rho != nullptr) != (host.thermo != nullptr))
            io::refuse("fvModels", name_ +
                                       ": volumeBlockage is supported in the incompressible solvers and "
                                       "the single-phase compressible solvers only");
        for (const auto& pt : host.ctx.patches())
            if (pt.type == "cyclic" || pt.type == "cyclicAMI" || pt.type == "processor" || pt.type == "cyclicACMI")
                io::refuse("fvModels", name_ + ": volumeBlockage on meshes with coupled patches is not supported yet");
        const std::string file = host.dir("constant") + "/alpha." + phase;
        if (!fs::exists(file) && !fs::exists(file + ".gz"))
            throw std::runtime_error(name_ + ": cannot find the volume fraction file " + file);
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        std::vector<label> sizes;
        for (const auto& p : host.ctx.patches()) sizes.push_back(p.size);
        const io::FieldData fd =
            io::readField(fs::exists(file) ? file : file + ".gz", &host.extras.patches, &sizes, host.ctx.nCells(), po);
        alpha_ = std::make_unique<volScalarField>(solvers::makeVolField<scalar>(host.ctx, fd));
        computeFactors();
        AByBf_ = std::make_unique<surfaceScalarField>(fvc::interpolate(*AByB_));
        // Applies to every equation (addsSupToField is true for all fields).
        setFieldNames({UName_});
    }

    // A/B and 1/B on cells and boundary faces (a member function: a
    // constructor cannot hold device lambdas).
    void computeFactors() {
        const label nc = host_.ctx.nCells(), nb = host_.ctx.nBoundaryFaces();
        AByB_ = std::make_unique<volScalarField>(host_.ctx, "AByB", scalar(0), "calculated");
        rB_ = std::make_unique<volScalarField>(host_.ctx, "rB", scalar(0), "calculated");
        {
            const scalar* ai = alpha_->internal().data();
            const scalar* ab = alpha_->boundary().data();
            scalar* oi = AByB_->internal().data();
            scalar* ob = AByB_->boundary().data();
            scalar* ri = rB_->internal().data();
            scalar* rb = rB_->boundary().data();
            parallel_for(
                nc, VELA_LAMBDA(label i) {
                    oi[i] = ai[i] / (scalar(1) - ai[i]);
                    ri[i] = scalar(1) / (scalar(1) - ai[i]);
                });
            parallel_for(
                nb, VELA_LAMBDA(label i) {
                    ob[i] = ab[i] / (scalar(1) - ab[i]);
                    rb[i] = scalar(1) / (scalar(1) - ab[i]);
                });
        }
    }

    label applyToField(const std::string& field) const override {
        (void)field;
        return 0;
    }

    void addSup(fvVectorMatrix& eqn, label) override {
        if (eqn.psi().name() != UName_)
            io::refuse("fvModels", name_ + ": volumeBlockage for the vector field " + eqn.psi().name());
        // eqn == -div(interpolate(A/B) phi, U)  ->  eqn += div(...).
        const surfaceScalarField& phi = flux();
        surfaceScalarField F(host_.ctx, "AByBphi", scalar(0));
        {
            const scalar* a = AByBf_->values().data();
            const scalar* p = phi.values().data();
            scalar* o = F.values().data();
            parallel_for(host_.ctx.nFaces(), VELA_LAMBDA(label f) { o[f] = a[f] * p[f]; });
        }
        const FvSchemes& sc = schemes();
        const DivScheme ds = sc.div("div(" + phiName_ + "," + eqn.psi().name() + ")");
        const GradScheme gs =
            sc.grad(ds.interp.gradName.empty() ? "grad(" + eqn.psi().name() + ")" : ds.interp.gradName);
        eqn += fvm::div(F, eqn.psi(), ds, gs);
    }

    void addSup(fvScalarMatrix& eqn, label) override {
        // eqn == -A/B div(phi, psi) + laplacian(D, psi) - 1/B laplacian(B D, psi)
        volScalarField& psi = eqn.psi();
        const std::string n = psi.name();
        const FvSchemes& sc = schemes();
        const DivScheme ds = sc.div("div(" + phiName_ + "," + n + ")");
        const GradScheme gs = sc.grad(ds.interp.gradName.empty() ? "grad(" + n + ")" : ds.interp.gradName);
        fvScalarMatrix C = fvm::div(flux(), psi, ds, gs);
        scaleMatrixRows(C, *AByB_);
        eqn += C;
        const volScalarField D = host_.rho ? massDiffusivity(n) : nuEff();
        volScalarField BD(host_.ctx, "BD", scalar(0), "calculated");
        {
            const scalar* di = D.internal().data();
            const scalar* db = D.boundary().data();
            const scalar* ri = rB_->internal().data();
            const scalar* rb = rB_->boundary().data();
            scalar* oi = BD.internal().data();
            scalar* ob = BD.boundary().data();
            parallel_for(host_.ctx.nCells(), VELA_LAMBDA(label i) { oi[i] = di[i] / ri[i]; });
            parallel_for(host_.ctx.nBoundaryFaces(), VELA_LAMBDA(label i) { ob[i] = db[i] / rb[i]; });
        }
        // Compressible: OpenFOAM 13 names the scheme after its diffusivity
        // field (kappaEff/Cpv, rho*nuEff); the default entry serves.
        const LaplacianScheme ls = sc.laplacian(std::string(host_.rho ? "laplacian(D," : "laplacian(nuEff,") + n + ")");
        const GradScheme lg = sc.grad("grad(" + n + ")");
        eqn -= fvm::laplacian(D, psi, ls, lg);
        fvScalarMatrix L = fvm::laplacian(BD, psi, ls, lg);
        scaleMatrixRows(L, *rB_);
        eqn += L;
    }

    void addSup(const volScalarField&, fvVectorMatrix& eqn, label i) override {
        if (!host_.rho) density();
        addSup(eqn, i);
    }
    void addSup(const volScalarField&, fvScalarMatrix& eqn, label i) override {
        if (!host_.rho) density();
        addSup(eqn, i);
    }

    // Compressible: rhoEqn and the pressure equation == -A/B div(phi), a
    // mass rate (kg/s) per cell with the flux of the moment of the call.
    bool addMassSource(scalar* S) override {
        if (!host_.rho) return false;
        const volScalarField divPhi = fvc::div(flux());
        const scalar* dp = divPhi.internal().data();
        const scalar* ab = AByB_->internal().data();
        const FvMeshView m = host_.ctx.mesh().view();
        parallel_for(host_.ctx.nCells(), VELA_LAMBDA(label c) { S[c] -= ab[c] * dp[c] * m.V[c]; });
        return true;
    }
    void addSup(FvMatrix<SymmTensor>& eqn, label) override {
        io::refuse("fvModels", name_ + ": volumeBlockage for the tensor field " + eqn.psi().name());
    }

    // Public only because it holds device lambdas (nvcc).
    // nu + nut (the laminar nu field of a non-Newtonian model).
    volScalarField nuEff() const {
        volScalarField D(host_.ctx, "nuEff", host_.nu, "calculated");
        const volScalarField* nuF = host_.ctx.registry().scalarField("nu");
        const volScalarField* nut = host_.ctx.registry().scalarField("nut");
        scalar* di = D.internal().data();
        scalar* db = D.boundary().data();
        const scalar nu0 = host_.nu;
        const scalar* ni = nuF ? nuF->internal().data() : nullptr;
        const scalar* nbv = nuF ? nuF->boundary().data() : nullptr;
        const scalar* ti = nut ? nut->internal().data() : nullptr;
        const scalar* tb = nut ? nut->boundary().data() : nullptr;
        parallel_for(
            host_.ctx.nCells(), VELA_LAMBDA(label i) { di[i] = (ni ? ni[i] : nu0) + (ti ? ti[i] : scalar(0)); });
        parallel_for(
            host_.ctx.nBoundaryFaces(),
            VELA_LAMBDA(label i) { db[i] = (nbv ? nbv[i] : nu0) + (tb ? tb[i] : scalar(0)); });
        return D;
    }

    // Compressible: kappaEff/Cpv for the energy (thermo alphahe, or
    // alphaEff with the turbulent alphat), rho nut + mu for other fields.
    volScalarField massDiffusivity(const std::string& field) const {
        const thermo::FluidThermo& th = *host_.thermo;
        const volScalarField* alphat = host_.ctx.registry().scalarField("alphat");
        if (field == th.he().name()) return alphat ? th.alphaEff(*alphat) : th.alphahe();
        volScalarField D(host_.ctx, "rhoNuEff", scalar(0), "calculated");
        const volScalarField* nut = host_.nut ? host_.nut() : nullptr;
        const scalar* rc = host_.rho->internal().data();
        const scalar* rb = host_.rho->boundary().data();
        const scalar* mc = host_.mu->internal().data();
        const scalar* mb = host_.mu->boundary().data();
        const scalar* tc = nut ? nut->internal().data() : nullptr;
        const scalar* tb = nut ? nut->boundary().data() : nullptr;
        scalar* oc = D.internal().data();
        scalar* ob = D.boundary().data();
        parallel_for(host_.ctx.nCells(), VELA_LAMBDA(label i) { oc[i] = mc[i] + (tc ? rc[i] * tc[i] : scalar(0)); });
        parallel_for(
            host_.ctx.nBoundaryFaces(), VELA_LAMBDA(label i) { ob[i] = mb[i] + (tb ? rb[i] * tb[i] : scalar(0)); });
        return D;
    }

private:
    std::string UName_, phiName_;
    std::unique_ptr<volScalarField> alpha_, AByB_, rB_;
    std::unique_ptr<surfaceScalarField> AByBf_;

    [[noreturn]] void density() const {
        io::refuse("fvModels", name_ + ": volumeBlockage is supported in the incompressible solvers only");
    }
    const surfaceScalarField& flux() const {
        const surfaceScalarField* phi = host_.phi ? host_.phi() : nullptr;
        if (!phi || phi->name() != phiName_) throw std::runtime_error(name_ + ": flux " + phiName_ + " not found");
        return *phi;
    }
    const FvSchemes& schemes() const {
        if (!host_.schemes) throw std::runtime_error(name_ + ": no discretisation schemes");
        return *host_.schemes;
    }
};

}  // namespace

std::unique_ptr<FvOption> makeVolumeBlockageOption(const std::string& name, const std::string& type,
                                                   const io::Dictionary& dict, const OptionsHost& host) {
    if (type != "foundationVolumeBlockage") return nullptr;
    return std::make_unique<FoundationVolumeBlockage>(name, type, dict, host);
}

}  // namespace vela::fv
