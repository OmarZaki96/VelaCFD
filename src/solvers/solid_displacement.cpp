// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/fill.hpp"
#include "vela/solvers/solid_displacement.hpp"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// A property of mechanicalProperties/thermalProperties:
//   name { type uniform; value 7854; }
scalar readUniformProperty(const io::Dictionary& d, const std::string& file, const std::string& key) {
    const io::Dictionary* p = d.findDict(key);
    if (!p)
        throw std::runtime_error(file + ": " + key + " not found (expected " + key + " { type uniform; value ...; })");
    const std::string type = p->getOrDefault<std::string>("type", "uniform");
    if (type != "uniform")
        io::refuse("solidProperties", file + ": " + key + " type " + type + " (uniform is supported)");
    return static_cast<scalar>(p->get<double>("value"));
}

// OpenFOAM 13 constant/physicalProperties: `name { type uniform; value v; }`
// or `name v;`.
scalar readFoundationProperty(const io::Dictionary& d, const std::string& file, const std::string& key) {
    if (d.findDict(key)) return readUniformProperty(d, file, key);
    if (!d.found(key)) throw std::runtime_error(file + ": " + key + " not found");
    return static_cast<scalar>(d.get<double>(key));
}

// sigmaD = mu twoSymm(G) + lambda I tr(G) on n values; with `exp`, also
// exp = sigmaD - (2 mu + lambda) G (the explicit part of the stress).
void sigmaKernel(label n, const Tensor* G, scalar mu, scalar lambda, scalar twoMuLambda, Tensor* sigma, Tensor* exp) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor g = G[i];
            const scalar lt = lambda * (g.xx + g.yy + g.zz);
            const scalar sxy = mu * (g.xy + g.yx), sxz = mu * (g.xz + g.zx), syz = mu * (g.yz + g.zy);
            const Tensor s(mu * (scalar(2) * g.xx) + lt, sxy, sxz, sxy, mu * (scalar(2) * g.yy) + lt, syz, sxz, syz,
                           mu * (scalar(2) * g.zz) + lt);
            sigma[i] = s;
            if (exp) exp[i] = s - twoMuLambda * g;
        });
}

// sigmaD on symmetry planes: the transformed cell value (S + R S R)/2,
// R = I - 2 n n; exp = sigmaD - (2 mu + lambda) grad(D) with the patch
// gradient.
void symmetrySigmaKernel(label n, label start, label bstart, const FvMeshView m, const Tensor* sigmaC, const Tensor* G,
                         scalar twoMuLambda, Tensor* sigmaB, Tensor* expB) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Tensor R(1 - 2 * nf.x * nf.x, -2 * nf.x * nf.y, -2 * nf.x * nf.z, -2 * nf.y * nf.x,
                           1 - 2 * nf.y * nf.y, -2 * nf.y * nf.z, -2 * nf.z * nf.x, -2 * nf.z * nf.y,
                           1 - 2 * nf.z * nf.z);
            const Tensor& S = sigmaC[m.owner[f]];
            const Tensor sb = (S + transform(R, S)) / scalar(2);
            sigmaB[bstart + k] = sb;
            if (expB) expB[bstart + k] = sb - twoMuLambda * G[bstart + k];
        });
}

// tractionDisplacement: gradient = ((t - p n)/rho + (2 mu + lambda) snGrad(D)
// - n & sigmaD)/(2 mu + lambda) [+ n 3K alpha T/(2 mu + lambda)]. For the
// correction Dcorr of solidEquilibriumDisplacementFoam (snF 0, sigma2 =
// sigmaExp): ((t - p n)/rho - n & (sigmaD + sigmaExp))/(2 mu + lambda).
void tractionKernel(label n, label start, label bstart, const FvMeshView m, const Vec3* t, const scalar* p,
                    const Vec3* Di, const Vec3* Db, const Tensor* sigmaB, const scalar* Tb, scalar rho,
                    scalar twoMuLambda, scalar threeKalpha, Vec3* grad, scalar snF = 1,
                    const Tensor* sigma2 = nullptr) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 sn = m.deltaCoeffs[f] * (Db[bstart + k] - Di[m.owner[f]]);
            Tensor sb = sigmaB[bstart + k];
            if (sigma2) sb += sigma2[bstart + k];
            Vec3 g = ((t[k] - p[k] * nf) / rho + snF * (twoMuLambda * sn) - dot(nf, sb)) / twoMuLambda;
            if (Tb) g += nf * (threeKalpha * Tb[bstart + k] / twoMuLambda);
            grad[k] = g;
        });
}

// d2dt2 Euler: diag += c V, source += r V (c0 D0 - c00 D00).
void d2dt2Kernel(label n, const scalar* V, scalar diagCoeff, scalar r, scalar c0, scalar c00, const Vec3* D0,
                 const Vec3* D00, scalar* diag, Vec3* src) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            diag[c] += diagCoeff * V[c];
            src[c] += (r * V[c]) * (c0 * D0[c] - c00 * D00[c]);
        });
}

// solidEquilibriumDisplacementFoam: sigmaExp = (lambda - mu) G + mu G^T +
// lambda I tr(G); sigmaD (+)= acc (mu twoSymm(G) + lambda I tr(G)).
void equilibriumKernel(label n, const Tensor* G, scalar mu, scalar lambda, scalar acc, bool assign, Tensor* sigmaD,
                       Tensor* sigmaExp) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor g = G[i];
            const scalar lt = lambda * (g.xx + g.yy + g.zz);
            const scalar lm = lambda - mu;
            Tensor e = lm * g + mu * transpose(g);
            e.xx += lt;
            e.yy += lt;
            e.zz += lt;
            sigmaExp[i] = e;
            const scalar sxy = mu * (g.xy + g.yx), sxz = mu * (g.xz + g.zx), syz = mu * (g.yz + g.zy);
            const Tensor s(mu * (scalar(2) * g.xx) + lt, sxy, sxz, sxy, mu * (scalar(2) * g.yy) + lt, syz, sxz, syz,
                           mu * (scalar(2) * g.zz) + lt);
            sigmaD[i] = assign ? s : sigmaD[i] + acc * s;
        });
}

// OpenFOAM 13 steady acceleration: D += (accFac - 1)*(D - D.oldTime()).
void accelerateKernel(label n, scalar a, const Vec3* D0, Vec3* D) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 d = a * (D[i] - D0[i]);
            D[i] += d;
        });
}

void axpyKernel(label n, scalar a, const Vec3* x, Vec3* y) {
    parallel_for(n, VELA_LAMBDA(label i) { y[i] += a * x[i]; });
}

void addTensorKernel(label n, const Tensor* a, const Tensor* b, Tensor* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i] + b[i]; });
}

void addKernel(label n, const Vec3* a, Vec3* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] += a[i]; });
}

void divideByVKernel(label n, const Vec3* a, const scalar* V, Vec3* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i] / V[i]; });
}

void scaleTensorKernel(label n, const Tensor* a, scalar s, Tensor* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = s * a[i]; });
}

// sigma = rho sigmaD (- I rho 3K alpha T); sigmaEq = sqrt(3/2 |dev(sigma)|^2).
void stressKernel(label n, const Tensor* sigmaD, const scalar* T, scalar rho, scalar threeKalpha, SymmTensor* sigma,
                  scalar* sigmaEq) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor& s = sigmaD[i];
            SymmTensor r(rho * s.xx, rho * s.xy, rho * s.xz, rho * s.yy, rho * s.yz, rho * s.zz);
            if (T) {
                const scalar th = rho * threeKalpha * T[i];
                r.xx -= th;
                r.yy -= th;
                r.zz -= th;
            }
            sigma[i] = r;
            sigmaEq[i] = std::sqrt(scalar(1.5) * magSqr(dev(r)));
        });
}

}  // namespace

SolidDisplacementSolver::SolidDisplacementSolver(const std::string& caseDir, std::ostream& log)
    : SolidDisplacementSolver(caseDir, log, false) {}

SolidDisplacementSolver::SolidDisplacementSolver(const std::string& caseDir, std::ostream& log,
                                                 const std::string& region)
    : SolidDisplacementSolver(caseDir, log, false, region) {}

SolidDisplacementSolver::SolidDisplacementSolver(const std::string& caseDir, std::ostream& log, bool equilibrium,
                                                 const std::string& region)
    : IncompressibleSolver(caseDir, log, "SIMPLE",
                           [&] {
                               Setup s;
                               s.passive = true;
                               s.readU = false;
                               s.region = region;
                               return s;
                           }()),
      region_(!region.empty()),
      equilibrium_(equilibrium) {
    // OpenFOAM 13's solidDisplacement module: constant/physicalProperties
    // (solidDisplacementThermo) and the PIMPLE controls.
    foundation_ = !equilibrium_ && io::foundationDialect();
    if (foundation_) {
        readFoundationProperties();
    } else {
        readV1912Properties();
    }
}

void SolidDisplacementSolver::readFoundationProperties() {
    const fv::FvContext& ctx = *ctx_;
    const io::ParseOptions& po = case_.parseOptions();
    const std::string pfile = case_.constantDir() + "/physicalProperties";
    if (!io::fileExists(pfile)) throw std::runtime_error(pfile + " not found");
    static thread_local io::Dictionary phys;
    phys = io::readDictionary(pfile, po);
    io::notices().watch(phys, pfile, {});
    rho_ = readFoundationProperty(phys, pfile, "rho");
    const scalar Cv = readFoundationProperty(phys, pfile, "Cv");
    const scalar kappa = readFoundationProperty(phys, pfile, "kappa");
    const scalar rhoE = readFoundationProperty(phys, pfile, "E");
    const scalar nu = readFoundationProperty(phys, pfile, "nu");
    const scalar alphav = readFoundationProperty(phys, pfile, "alphav");
    planeStress_ = phys.get<bool>("planeStress");
    thermalStress_ = phys.get<bool>("thermalStress");
    // OpenFOAM 13 keeps E and rho apart (rho d2dt2(D) == ...); the equations
    // here are divided by rho as v1912's (E/rho), which only scales them.
    const scalar E = rhoE / rho_;
    mu_ = E / (scalar(2) * (scalar(1) + nu));
    lambda_ = planeStress_ ? nu * E / ((scalar(1) + nu) * (scalar(1) - nu))
                           : nu * E / ((scalar(1) + nu) * (scalar(1) - scalar(2) * nu));
    threeK_ = planeStress_ ? E / (scalar(1) - nu) : E / (scalar(1) - scalar(2) * nu);
    threeKalpha_ = threeK_ * alphav;
    DT_ = kappa / (rho_ * Cv);
    // The solid thermo reads T always; only thermal stress solves it (the
    // solid module's energy equation, e = Cv (T - Tstd) with constant Cv).
    if (region_) {
        // The region's temperature, copied from the multi-region solver.
        T_ = std::make_unique<fv::volScalarField>(ctx, "T", scalar(0), "calculated");
    } else {
        Tdata_ = case_.readField("T", startTimeName_);
        T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Tdata_));
        ctx_->registry().add(*T_);
    }
    if (thermalStress_ && !region_) DTField_ = std::make_unique<fv::volScalarField>(ctx, "DT", DT_, "calculated");
    const io::Dictionary& sd = stressDict();
    compactNormalStress_ = sd.get<bool>("compactNormalStress");
    accFac_ = static_cast<scalar>(sd.getOrDefault<double>("accelerationFactor", 1));
    nOuter_ = static_cast<int>(sd.getOrDefault<label>("nOuterCorrectors", 1));
    nCorr_ = static_cast<int>(sd.getOrDefault<label>("nCorrectors", 1));
    DTol_ = static_cast<scalar>(sd.getOrDefault<double>("D", 0));
    // fvSchemes::steady(): d2dt2Schemes' default when given, else
    // ddtSchemes'. Unsteady cases solve with the <field>Final solver
    // controls (one outer corrector is the final one).
    const io::Dictionary& fs = case_.fvSchemes();
    std::string def;
    for (const char* sec : {"ddtSchemes", "d2dt2Schemes"})
        if (const io::Dictionary* d = fs.findDict(sec)) d->readIfPresent("default", def);
    finalSuffix_ = def == "steadyState" ? "" : "Final";
    readDisplacement();
}

void SolidDisplacementSolver::readV1912Properties() {
    const fv::FvContext& ctx = *ctx_;
    const io::ParseOptions& po = case_.parseOptions();
    log_ << "Reading mechanical properties\n\n";
    const std::string mfile = case_.constantDir() + "/mechanicalProperties";
    if (!io::fileExists(mfile)) throw std::runtime_error(mfile + " not found");
    static thread_local io::Dictionary mech;
    mech = io::readDictionary(mfile, po);
    io::notices().watch(mech, mfile, {});
    rho_ = readUniformProperty(mech, mfile, "rho");
    const scalar rhoE = readUniformProperty(mech, mfile, "E");
    const scalar nu = readUniformProperty(mech, mfile, "nu");
    log_ << "Normalising E : E/rho\n\n";
    const scalar E = rhoE / rho_;
    log_ << "Calculating Lame's coefficients\n\n";
    mu_ = E / (scalar(2) * (scalar(1) + nu));
    lambda_ = nu * E / ((scalar(1) + nu) * (scalar(1) - scalar(2) * nu));
    threeK_ = E / (scalar(1) - scalar(2) * nu);
    planeStress_ = mech.get<bool>("planeStress");
    if (planeStress_) {
        log_ << "Plane Stress\n\n";
        lambda_ = nu * E / ((scalar(1) + nu) * (scalar(1) - nu));
        threeK_ = E / (scalar(1) - nu);
    } else {
        log_ << "Plane Strain\n\n";
    }

    const std::string tfile = case_.constantDir() + "/thermalProperties";
    static thread_local io::Dictionary therm;
    if (!equilibrium_) log_ << "Reading thermal properties\n\n";
    if (!equilibrium_ && io::fileExists(tfile)) {
        therm = io::readDictionary(tfile, po);
        io::notices().watch(therm, tfile, {});
        thermalStress_ = therm.get<bool>("thermalStress");
    }
    if (thermalStress_) {
        const scalar C = readUniformProperty(therm, tfile, "C");
        const scalar k = readUniformProperty(therm, tfile, "k");
        const scalar alpha = readUniformProperty(therm, tfile, "alpha");
        log_ << "Calculating thermal coefficients\n\n";
        threeKalpha_ = threeK_ * alpha;
        DT_ = k / (rho_ * C);
        log_ << "Reading field T\n\n";
        Tdata_ = case_.readField("T", startTimeName_);
        T_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Tdata_));
        ctx_->registry().add(*T_);
        DTField_ = std::make_unique<fv::volScalarField>(ctx, "DT", DT_, "calculated");
    } else if (!equilibrium_ && io::fileExists(tfile)) {
        // Not used without thermal stress (read all the same, as OpenFOAM).
        for (const char* key : {"C", "k", "alpha"})
            if (therm.findDict(key)) (void)readUniformProperty(therm, tfile, key);
    }

    const io::Dictionary& sd = stressDict();
    if (equilibrium_) accFac_ = static_cast<scalar>(sd.get<double>("accelerationFactor"));
    compactNormalStress_ = equilibrium_ || sd.getOrDefault<bool>("compactNormalStress", true);
    (void)sd.get<double>("D");
    if (const io::Entry* e = sd.findEntry("nCorrectors")) e->markUsed();
    readDisplacement();
}

void SolidDisplacementSolver::readDisplacement() {
    const fv::FvContext& ctx = *ctx_;
    log_ << (equilibrium_ ? "Reading displacement field D\n\n" : "Reading field D\n\n");
    Ddata_ = case_.readField("D", startTimeName_);
    D_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, Ddata_));
    ctx_->registry().add(*D_);
    // A restart's D_0 is D's old level for the first step's d2dt2 (its
    // old-old level then); without it both start as D.
    if (!equilibrium_ && case_.hasField("D_0", startTimeName_)) {
        const fv::volVectorField d0 = makeOldTimeField<Vec3>(ctx, case_.readField("D_0", startTimeName_));
        D0_.assign(d0.internalToHost());
        D0b_.assign(d0.boundaryToHost());
    }
    for (label i = 0; i < D_->nPatches(); ++i) {
        const fv::PatchField<Vec3>& pf = D_->patchField(i);
        if (pf.type() != "tractionDisplacement") continue;
        const io::Dictionary& pd = Ddata_.patches[static_cast<std::size_t>(i)].dict;
        const std::size_t n = static_cast<std::size_t>(pf.size());
        Traction t;
        t.patch = i;
        const std::vector<double> tv = io::readPatchEntry(pd, "traction", 3, n);
        std::vector<double> pv;
        if (io::foundationDialect()) {
            // OpenFOAM 13/14: a Function1 of time (uniform 0, a table, ...).
            t.pressureFn = fv::Function1<scalar>::New("pressure", pd);
            t.pressureNow = t.pressureFn->value(std::stod(startTimeName_));
            pv.assign(n, static_cast<double>(t.pressureNow));
        } else {
            pv = io::readPatchEntry(pd, "pressure", 1, n);
        }
        std::vector<Vec3> tr(n);
        for (std::size_t k = 0; k < n; ++k)
            tr[k] = {static_cast<scalar>(tv[3 * k]), static_cast<scalar>(tv[3 * k + 1]),
                     static_cast<scalar>(tv[3 * k + 2])};
        t.traction.assign(tr);
        t.pressure.assign(std::vector<scalar>(pv.begin(), pv.end()));
        tractions_.push_back(std::move(t));
    }

    if (equilibrium_) {
        // The correction Dcorr: read if present, else a copy of D (values and
        // conditions).
        log_ << "Reading/setting displacement correction field Dcorr\n\n";
        io::FieldData cd = case_.hasField("Dcorr", startTimeName_) ? case_.readField("Dcorr", startTimeName_) : Ddata_;
        cd.name = "Dcorr";
        Dcorr_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, cd));
        // ... then zeroed (OpenFOAM: Dcorr *= 0.0, cells and patch values),
        // so a restart from a displaced D starts with no correction.
        fillArray(Dcorr_->internal(), Dcorr_->internal().size(), Vec3{});
        fillArray(Dcorr_->boundary(), Dcorr_->boundary().size(), Vec3{});
    }

    // The stress divergence is Gauss linear or Gauss cubic (others refused).
    // solidEquilibriumDisplacementFoam names it div((sigmaExp+sigmaD)).
    const std::string divKey = equilibrium_ ? "div((sigmaExp+sigmaD))" : "div(sigmaD)";
    const std::string divS = schemes_.entry("divSchemes", divKey);
    if (divS == "Gauss cubic") {
        cubicDiv_ = true;
    } else if (divS != "Gauss linear") {
        io::refuse("divSchemes", divKey + " " + divS + " (Gauss linear and Gauss cubic are supported)");
    }
    const std::string d2 = schemes_.entry("d2dt2Schemes", "d2dt2(D)");
    if (d2 == "steadyState") {
        steady_ = true;
    } else if (d2 == "Euler") {
        steady_ = false;
    } else {
        io::refuse("d2dt2Schemes", "d2dt2(D) " + d2 + " (steadyState and Euler are supported)");
    }

    log_ << "Calculating stress field sigmaD\n\n";
    sigmaD_ = std::make_unique<fv::volTensorField>(ctx, "sigmaD", Tensor{}, "calculated");
    if (equilibrium_) {
        // sigmaD from D, and the explicit stress sigmaExp of the (zero)
        // correction: zero (it was computed from grad(D), which only agrees
        // at a start from rest: a restart was 3x off).
        const auto gradD = fv::fvc::grad(*D_, schemes_.grad("grad(D)"));
        sigmaExp_ = std::make_unique<fv::volTensorField>(ctx, "sigmaExp", Tensor{}, "calculated");
        equilibriumKernel(gradD.internal().size(), gradD.internal().data(), mu_, lambda_, scalar(1), true,
                          sigmaD_->internal().data(), sigmaExp_->internal().data());
        equilibriumKernel(gradD.boundary().size(), gradD.boundary().data(), mu_, lambda_, scalar(1), true,
                          sigmaD_->boundary().data(), sigmaExp_->boundary().data());
        fillArray(sigmaExp_->internal(), sigmaExp_->internal().size(), Tensor{});
        fillArray(sigmaExp_->boundary(), sigmaExp_->boundary().size(), Tensor{});
        reportNotices(false);
        return;
    }
    divSigmaExp_ = std::make_unique<fv::volVectorField>(ctx, "divSigmaExp", Vec3{}, "calculated");
    log_ << "Calculating explicit part of div(sigma) divSigmaExp\n\n";
    {
        // divSigmaExp = div(sigmaD) - laplacian(2 mu + lambda, D).
        const auto gradD = fv::fvc::grad(*D_, schemes_.grad("grad(D)"));
        sigmaKernel(gradD.internal().size(), gradD.internal().data(), mu_, lambda_, scalar(0),
                    sigmaD_->internal().data(), nullptr);
        sigmaKernel(gradD.boundary().size(), gradD.boundary().data(), mu_, lambda_, scalar(0),
                    sigmaD_->boundary().data(), nullptr);
        // (sigmaD keeps the operator's values on symmetry planes here; the
        // updates in the time loop take the transformed cell values.)
        const auto divS = fv::fvc::div(*sigmaD_, cubicDiv_);
        std::vector<Vec3> a = divS.internalToHost();
        std::vector<Vec3> b;
        if (compactNormalStress_) {
            // - laplacian(2 mu + lambda, D)
            b = fv::fvc::laplacian(scalar(2) * mu_ + lambda_, *D_, schemes_.laplacian("laplacian(DD,D)"),
                                   schemes_.grad("grad(D)"))
                    .internalToHost();
        } else {
            // - div((2 mu + lambda) grad(D))
            fv::volTensorField kG(ctx, "kGradD", Tensor{}, "calculated");
            scaleTensorKernel(gradD.internal().size(), gradD.internal().data(), scalar(2) * mu_ + lambda_,
                              kG.internal().data());
            scaleTensorKernel(gradD.boundary().size(), gradD.boundary().data(), scalar(2) * mu_ + lambda_,
                              kG.boundary().data());
            b = fv::fvc::div(kG, cubicDiv_).internalToHost();
        }
        for (std::size_t c = 0; c < a.size(); ++c) a[c] -= b[c];
        divSigmaExp_->setInternal(a);
    }
    reportNotices(false);
}

SolidDisplacementSolver::~SolidDisplacementSolver() = default;

const io::Dictionary& SolidDisplacementSolver::stressDict() const {
    const char* name = foundation_ ? "PIMPLE" : "stressAnalysis";
    const io::Dictionary* d = case_.fvSolution().findDict(name);
    if (!d) throw std::runtime_error(std::string("fvSolution: ") + name + " not found");
    return *d;
}

const fv::volScalarField* SolidDisplacementSolver::findExtraScalarField(const std::string& name) const {
    if (T_ && name == T_->name()) return T_.get();
    return nullptr;
}

void SolidDisplacementSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*D_, Ddata_));
    // d2dt2 Euler: D_0 (the previous step's D) is written once D has an
    // old-old level, as OpenFOAM does, so that a restart keeps the velocity.
    if (!steady_ && writeD0_ && D0_.size() != 0) data.push_back(toOldTimeFieldData(*D_, Ddata_, D0_, D0b_));
    if (T_ && !region_) data.push_back(toFieldData(*T_, Tdata_));
    // calculateStress.H: sigma and sigmaEq.
    const fv::FvContext& ctx = *ctx_;
    fv::VolField<SymmTensor> sigma(ctx, "sigma", SymmTensor{}, "calculated");
    fv::volScalarField sigmaEq(ctx, "sigmaEq", scalar(0), "calculated");
    const bool th = T_ && thermalStress_;
    stressKernel(sigmaD_->internal().size(), sigmaD_->internal().data(), th ? T_->internal().data() : nullptr, rho_,
                 threeKalpha_, sigma.internal().data(), sigmaEq.internal().data());
    stressKernel(sigmaD_->boundary().size(), sigmaD_->boundary().data(), th ? T_->boundary().data() : nullptr, rho_,
                 threeKalpha_, sigma.boundary().data(), sigmaEq.boundary().data());
    data.push_back(toFieldData(sigma, dimensions(1, -1, -2)));
    data.push_back(toFieldData(sigmaEq, dimensions(1, -1, -2)));
    std::vector<scalar> eq = sigmaEq.internalToHost();
    const std::vector<scalar> eqb = sigmaEq.boundaryToHost();
    scalar mx = eq.empty() ? scalar(-1e300) : *std::max_element(eq.begin(), eq.end());
    const label nInt = ctx.nInternalFaces();
    for (const auto& p : ctx.patches()) {
        if (p.type == "empty") continue;
        for (label k = 0; k < p.size; ++k) mx = std::max(mx, eqb[static_cast<std::size_t>(p.start - nInt + k)]);
    }
    log_ << "Max sigmaEq = " << num(parallel::max(mx)) << "\n";
}

void SolidDisplacementSolver::reloadExtraFields(const std::string& t) {
    const auto f = makeVolField<Vec3>(*ctx_, case_.readField(D_->name(), t));
    D_->setInternal(f.internalToHost());
    D_->boundary().assign(f.boundaryToHost());
}

void SolidDisplacementSolver::updateSigma() {
    const auto gradD = fv::fvc::grad(*D_, schemes_.grad("grad(D)"));
    const scalar twoMuLambda = scalar(2) * mu_ + lambda_;
    fv::volTensorField exp(*ctx_, "sigmaExp", Tensor{}, "calculated");
    sigmaKernel(gradD.internal().size(), gradD.internal().data(), mu_, lambda_, twoMuLambda, sigmaD_->internal().data(),
                exp.internal().data());
    sigmaKernel(gradD.boundary().size(), gradD.boundary().data(), mu_, lambda_, twoMuLambda, sigmaD_->boundary().data(),
                exp.boundary().data());
    symmetrySigma(gradD, &exp);
    if (compactNormalStress_) {
        divSigmaExp_ = std::make_unique<fv::volVectorField>(fv::fvc::div(exp, cubicDiv_));
    } else {
        // divSigmaExp (= div(DEqn.flux()) after the solve) += div(sigmaD)
        const auto d = fv::fvc::div(*sigmaD_, cubicDiv_);
        addKernel(ctx_->nCells(), d.internal().data(), divSigmaExp_->internal().data());
    }
}

void SolidDisplacementSolver::symmetrySigma(const fv::volTensorField& gradD, fv::volTensorField* exp) {
    const FvMeshView m = ctx_->mesh().view();
    const scalar twoMuLambda = scalar(2) * mu_ + lambda_;
    for (label i = 0; i < sigmaD_->nPatches(); ++i) {
        const auto& pf = sigmaD_->patchField(i);
        if (pf.size() == 0 || pf.type() != "symmetryPlane") continue;
        symmetrySigmaKernel(pf.size(), pf.start(), pf.boundaryStart(), m, sigmaD_->internal().data(),
                            gradD.boundary().data(), twoMuLambda, sigmaD_->boundary().data(),
                            exp ? exp->boundary().data() : nullptr);
    }
}

void SolidDisplacementSolver::updateTractions() {
    const FvMeshView m = ctx_->mesh().view();
    const scalar twoMuLambda = scalar(2) * mu_ + lambda_;
    fv::volVectorField& F = equilibrium_ ? *Dcorr_ : *D_;
    for (Traction& t : tractions_) {
        auto& mp = dynamic_cast<fv::MixedPatchField<Vec3>&>(F.patchField(t.patch));
        if (mp.size() == 0) continue;
        if (t.pressureFn && !t.pressureFn->isConstant() && hasRunTime()) {
            const scalar pNow = t.pressureFn->value(runTime().value());
            if (pNow != t.pressureNow) {
                t.pressureNow = pNow;
                t.pressure.assign(std::vector<scalar>(static_cast<std::size_t>(mp.size()), pNow));
            }
        }
        tractionKernel(mp.size(), mp.start(), mp.boundaryStart(), m, t.traction.data(), t.pressure.data(),
                       F.internal().data(), F.boundary().data(), sigmaD_->boundary().data(),
                       thermalStress_ ? T_->boundary().data() : nullptr, rho_, twoMuLambda, threeKalpha_,
                       mp.refGrad().data(), equilibrium_ ? scalar(0) : scalar(1),
                       equilibrium_ ? sigmaExp_->boundary().data() : nullptr);
    }
}

fv::fvVectorMatrix SolidDisplacementSolver::d2dt2() {
    fv::fvVectorMatrix M(*D_);
    if (steady_) return M;
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar dt0 = static_cast<scalar>(time_->deltaT0());
    const scalar coefft = (dt + dt0) / (scalar(2) * dt);
    const scalar coefft00 = (dt + dt0) / (scalar(2) * dt0);
    const scalar coefft0 = coefft + coefft00;
    const scalar rDeltaT2 = scalar(4) / ((dt + dt0) * (dt + dt0));
    d2dt2Kernel(ctx_->nCells(), ctx_->view().m.V, coefft * rDeltaT2, rDeltaT2, coefft0, coefft00, D0_.data(),
                D00_.data(), M.ldu().diag().data(), M.source().data());
    return M;
}

void SolidDisplacementSolver::iterateEquilibrium() {
    const io::Dictionary& sd = stressDict();
    const int nCorr = static_cast<int>(sd.getOrDefault<label>("nCorrectors", 1));
    const double tol = sd.get<double>("D");
    const scalar twoMuLambda = scalar(2) * mu_ + lambda_;
    const label nc = ctx_->nCells();
    int iCorr = 0;
    double initialResidual = 0;
    do {
        updateTractions();
        // d2dt2(Dcorr) == laplacian(2 mu + lambda, Dcorr) + div(sigmaExp + sigmaD)
        fv::fvVectorMatrix DEqn(*Dcorr_);
        DEqn -= fv::fvm::laplacian(twoMuLambda, *Dcorr_, schemes_.laplacian("laplacian(DDcorr,Dcorr)"),
                                   schemes_.grad("grad(Dcorr)"));
        {
            fv::volTensorField s(*ctx_, "sigma", Tensor{}, "calculated");
            addTensorKernel(nc, sigmaExp_->internal().data(), sigmaD_->internal().data(), s.internal().data());
            addTensorKernel(sigmaD_->boundary().size(), sigmaExp_->boundary().data(), sigmaD_->boundary().data(),
                            s.boundary().data());
            DEqn.addSource(fv::fvc::div(s, cubicDiv_).internal(), 1);
        }
        const auto perf = DEqn.solve(linearSolver("Dcorr"));
        logSolve(perf);
        initialResidual = 0;
        for (const auto& p : perf) initialResidual = std::max(initialResidual, static_cast<double>(p.initialResidual));
        // D += accFac Dcorr
        axpyKernel(nc, accFac_, Dcorr_->internal().data(), D_->internal().data());
        axpyKernel(D_->boundary().size(), accFac_, Dcorr_->boundary().data(), D_->boundary().data());
        const auto G = fv::fvc::grad(*Dcorr_, schemes_.grad("grad(Dcorr)"));
        equilibriumKernel(nc, G.internal().data(), mu_, lambda_, accFac_, false, sigmaD_->internal().data(),
                          sigmaExp_->internal().data());
        equilibriumKernel(G.boundary().size(), G.boundary().data(), mu_, lambda_, accFac_, false,
                          sigmaD_->boundary().data(), sigmaExp_->boundary().data());
    } while (initialResidual > tol && ++iCorr < nCorr);
    profileMark("stress analysis");
}

void SolidDisplacementSolver::iterate() {
    clearSolverRecords();
    if (equilibrium_) {
        iterateEquilibrium();
        return;
    }
    if (!steady_) {
        if (D0_.size() == 0) {
            D0_.assign(D_->internalToHost());
            D00_.assign(D_->internalToHost());
        } else {
            D00_.assign(D0_.toHost());
            writeD0_ = true;
        }
        D0_.assign(D_->internalToHost());
        D0b_.assign(D_->boundaryToHost());
        if (++stepsRun_ >= 2) writeD0_ = true;
    }
    if (T_) T_->storeOldTime();
    if (foundation_) {
        iterateFoundation();
        return;
    }
    const io::Dictionary& sd = stressDict();
    const int nCorr = static_cast<int>(sd.getOrDefault<label>("nCorrectors", 1));
    const double tol = sd.get<double>("D");
    const scalar twoMuLambda = scalar(2) * mu_ + lambda_;
    int iCorr = 0;
    double initialResidual = 0;
    do {
        if (thermalStress_) solveTemperature("T");
        updateTractions();
        fv::fvVectorMatrix DEqn = d2dt2();
        DEqn -= fv::fvm::laplacian(twoMuLambda, *D_, schemes_.laplacian("laplacian(DD,D)"), schemes_.grad("grad(D)"));
        DEqn.addSource(divSigmaExp_->internal(), 1);
        if (thermalStress_) addThermalStress(DEqn);
        const auto perf = DEqn.solve(linearSolver("D"));
        logSolve(perf);
        initialResidual = 0;
        for (const auto& p : perf) initialResidual = std::max(initialResidual, static_cast<double>(p.initialResidual));
        if (!compactNormalStress_) {
            // divSigmaExp = div(DEqn.flux())
            const auto fl = DEqn.flux();
            const Array<Vec3> sum = fv::fvc::surfaceIntegrate(fl);
            divideByVKernel(ctx_->nCells(), sum.data(), ctx_->view().m.V, divSigmaExp_->internal().data());
        }
        updateSigma();
    } while (initialResidual > tol && ++iCorr < nCorr);
    profileMark("stress analysis");
}

void SolidDisplacementSolver::solveTemperature(const std::string& solverName) {
    // fvm::ddt(T) == fvm::laplacian(DT, T) + fvOptions(T)
    fv::volScalarField& T = *T_;
    fv::fvScalarMatrix TEqn = fv::fvm::ddt(T, time_->deltaT(), schemes_.ddt("ddt(T)"), time_->deltaT0());
    TEqn -= fv::fvm::laplacian(*DTField_, T, schemes_.laplacian("laplacian(DT,T)"), schemes_.grad("grad(T)"));
    fvOptions_->addSup(TEqn);
    fvOptions_->constrain(TEqn);
    logSolve(TEqn.solve(linearSolver(solverName)));
    fvOptions_->correct(T);
}

void SolidDisplacementSolver::addThermalStress(fv::fvVectorMatrix& DEqn) {
    // DEqn += fvc::grad(threeKalpha*T)
    fv::volScalarField tkT(*ctx_, "(threeKalpha*T)", scalar(0), "calculated");
    const std::vector<scalar> ti = T_->internalToHost(), tb = T_->boundaryToHost();
    std::vector<scalar> a(ti.size()), b(tb.size());
    for (std::size_t i = 0; i < ti.size(); ++i) a[i] = threeKalpha_ * ti[i];
    for (std::size_t i = 0; i < tb.size(); ++i) b[i] = threeKalpha_ * tb[i];
    tkT.setInternal(a);
    tkT.boundary().assign(b);
    const auto g = fv::fvc::grad(tkT, schemes_.grad("grad((threeKalpha*T))"));
    DEqn.addSource(g.internal(), -1);
}

// OpenFOAM 13's solidDisplacement module per time step: the solid energy
// equation (thermal stress), then one D solve per outer corrector (its
// corrector loop lacks the `do`, so nCorrectors and the D tolerance change
// nothing), the steady over-relaxation D += (accFac - 1)(D - D.oldTime())
// (D.oldTime() is first made by that very expression, so not on a run's
// first step), and the stress update.
void SolidDisplacementSolver::iterateFoundation() {
    const bool accelerate = steady_ && accFac_ > 1;
    if (accelerate && haveDStart_) {
        DStart_.assign(D_->internalToHost());
        DStartB_.assign(D_->boundaryToHost());
    }
    for (int outer = 0; outer < nOuter_; ++outer) {
        const std::string suffix = outer + 1 == nOuter_ ? finalSuffix_ : std::string();
        if (thermalStress_) solveTemperature("e" + suffix);
        // OpenFOAM 14 repeats the D solve while its initial residual is
        // above the PIMPLE D tolerance, up to nCorrectors times (as in
        // solveRegionDisplacement); OpenFOAM 13 solves once.
        const int nCorr = io::foundationVersion() >= 14 ? nCorr_ : 1;
        int iCorr = 0;
        scalar r0 = 0;
        do {
            r0 = solveDisplacementOnce(suffix);
        } while (r0 > DTol_ && ++iCorr < nCorr);
    }
    haveDStart_ = true;
    profileMark("stress analysis");
}

scalar SolidDisplacementSolver::solveDisplacementOnce(const std::string& suffix) {
    const scalar twoMuLambda = scalar(2) * mu_ + lambda_;
    const bool accelerate = steady_ && accFac_ > 1;
    updateTractions();
    fv::fvVectorMatrix DEqn = d2dt2();
    DEqn -= fv::fvm::laplacian(twoMuLambda, *D_, schemes_.laplacian("laplacian(DD,D)"), schemes_.grad("grad(D)"));
    DEqn.addSource(divSigmaExp_->internal(), 1);
    if (thermalStress_) addThermalStress(DEqn);
    const std::vector<linalg::SolverPerformance> perf = DEqn.solve(linearSolver("D" + suffix));
    logSolve(perf);
    scalar r0 = 0;
    for (const auto& q : perf) r0 = std::max(r0, q.initialResidual);
    if (accelerate && haveDStart_) {
        accelerateKernel(ctx_->nCells(), accFac_ - scalar(1), DStart_.data(), D_->internal().data());
        accelerateKernel(D_->boundary().size(), accFac_ - scalar(1), DStartB_.data(), D_->boundary().data());
    }
    if (!compactNormalStress_) {
        // divSigmaExp = div(DEqn.flux())
        const auto fl = DEqn.flux();
        const Array<Vec3> sum = fv::fvc::surfaceIntegrate(fl);
        divideByVKernel(ctx_->nCells(), sum.data(), ctx_->view().m.V, divSigmaExp_->internal().data());
    }
    updateSigma();
    return r0;
}

void SolidDisplacementSolver::setTemperature(const std::vector<scalar>& internal, const std::vector<scalar>& boundary) {
    T_->setInternal(internal);
    T_->boundary().assign(boundary);
}

// OpenFOAM 13 and 14 solidDisplacement::pressureCorrector in foamMultiRun.
// OpenFOAM 13's corrector loop lacks its `do` (one solve); OpenFOAM 14
// repeats while the initial residual is above the PIMPLE D tolerance, up
// to nCorrectors times.
void SolidDisplacementSolver::solveRegionDisplacement(bool finalIter) {
    const bool accelerate = steady_ && accFac_ > 1;
    if (accelerate && haveDStart_) {
        DStart_.assign(D_->internalToHost());
        DStartB_.assign(D_->boundaryToHost());
    }
    const std::string suffix = finalIter ? finalSuffix_ : std::string();
    const int nCorr = io::foundationVersion() >= 14 ? nCorr_ : 1;
    int iCorr = 0;
    scalar r0 = 0;
    do {
        r0 = solveDisplacementOnce(suffix);
    } while (r0 > DTol_ && ++iCorr < nCorr);
    haveDStart_ = true;
}

std::vector<scalar> SolidDisplacementSolver::patchNormalGap(label patch) const {
    const Patch& p = ctx_->patches().at(static_cast<std::size_t>(patch));
    const std::vector<Vec3>& Sf = ctx_->mesh().hostGeometry().faceAreas;
    const std::vector<Vec3> Db = D_->boundaryToHost();
    const label b0 = p.start - ctx_->nInternalFaces();
    std::vector<scalar> out(static_cast<std::size_t>(p.size));
    for (label k = 0; k < p.size; ++k) {
        const Vec3& S = Sf[static_cast<std::size_t>(p.start + k)];
        const Vec3 nf = S / std::sqrt(dot(S, S));
        out[static_cast<std::size_t>(k)] = dot(-nf, Db[static_cast<std::size_t>(b0 + k)]);
    }
    return out;
}

void SolidDisplacementSolver::writeRegionFields() {
    std::vector<io::FieldData> data;
    extraWriteData(data);
    std::vector<const io::FieldData*> ptrs;
    for (const auto& d : data) ptrs.push_back(&d);
    case_.setTimePrecision(time_->control().timePrecision);
    case_.writeTime(time_->value(), ptrs, time_->timeIndex(), time_->deltaT(), time_->writtenDeltaT0());
}

int SolidDisplacementSolver::run() {
    log_ << "\nCalculating displacement field\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        if (steady_) {
            log_ << "Iteration: " << time_->timeName() << "\n\n";
        } else {
            log_ << "Time = " << time_->timeName() << "\n\n";
        }
        mem::orderFreeBlocks();
        iterate();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
