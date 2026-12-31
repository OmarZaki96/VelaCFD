// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// yPlus and wallShearStress on wall patches.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <ostream>
#include <string>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::functionObjects {

namespace {

enum YPlusMode : int { kGeneric = 0, kNutk = 1 };

// yPlus on the faces [b0, b0+n) of one patch (boundary-face indices).
// nub (generalised-Newtonian wall viscosity) overrides the constant nu when given.
// yPlusLam > 0 (OpenFOAM v2412's nutkWallFunction::yPlus): below it the
// viscous-sublayer y+ replaces the k-based one.
void yPlusPatch(const fv::FvView v, label b0, label n, int mode, scalar nu0, scalar Cmu25, const scalar* y,
                const Vec3* Ui, const Vec3* Ub, const scalar* nuEffb, const scalar* ki, const scalar* nub, scalar* out,
                scalar yPlusLam = 0) {
    const label nInt = v.m.nInternalFaces;
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
            const label f = nInt + b;
            const label c = v.m.owner[f];
            const scalar nu = nub ? nub[b] : nu0;
            scalar yp;
            if (mode == kNutk) {
                const scalar kc = ki[c] > 0 ? ki[c] : scalar(0);
                yp = Cmu25 * y[b] * std::sqrt(kc) / nu;
                if (yPlusLam > yp) {
                    const scalar magGradU = mag(Ub[b] - Ui[c]) * v.m.deltaCoeffs[f];
                    yp = y[b] * std::sqrt(nuEffb[b] * magGradU) / nu;
                }
            } else {
                const scalar magGradU = mag(Ub[b] - Ui[c]) * v.m.deltaCoeffs[f];
                yp = y[b] * std::sqrt(nuEffb[b] * magGradU) / nu;
            }
            out[b] = yp;
        });
}

// Wall heat flux alphaEff (he_b - he_c) deltaCoeff on one patch.
void wallHeatFluxPatch(const fv::FvView v, label b0, label n, const scalar* heI, const scalar* heB,
                       const scalar* alphaEffB, scalar* out) {
    const label nInt = v.m.nInternalFaces;
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
            const label f = nInt + b;
            out[b] = alphaEffB[b] * (heB[b] - heI[v.m.owner[f]]) * v.m.deltaCoeffs[f];
        });
}

// The same on a mixed patch, with OpenFOAM's mixedFvPatchField::snGrad()
// from the coefficients: vf (refValue - f_c) deltaCoeffs + (1 - vf)
// refGrad (the coefficients may have been updated after the last
// evaluation, as a coupled wall's are by the other region's solve).
void wallHeatFluxMixedPatch(const fv::FvView v, label b0, label n, const scalar* heI, const scalar* vf,
                            const scalar* rv, const scalar* rg, const scalar* alphaEffB, scalar* out) {
    const label nInt = v.m.nInternalFaces;
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
            const label f = nInt + b;
            const scalar sn = vf[k] * (rv[k] - heI[v.m.owner[f]]) * v.m.deltaCoeffs[f] + (1 - vf[k]) * rg[k];
            out[b] = alphaEffB[b] * sn;
        });
}

// wallShearStress = -(Sf/|Sf|) & devReff, devReff = -nuEff dev(twoSymm(grad(U))).
// Validation only: VELA_EMULATE_V1912_ALIASING reproduces the Debian v1912
// build's `tmp<vectorField> & tmp<symmTensorField>`, which writes into the
// vector's storage: on every odd face of the patch y uses the new x, and z
// the new x and y.
void wallShearPatch(const fv::FvView v, label b0, label n, const Tensor* gradUb, const scalar* nuEffb, Vec3* out,
                    bool aliasing) {
    const label nInt = v.m.nInternalFaces;
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label b = b0 + k;
            const label f = nInt + b;
            const Vec3 nf = v.m.Sf[f] / v.m.magSf[f];
            const Tensor G = gradUb[b];
            Tensor T = G + transpose(G);
            const scalar t3 = tr(T) / scalar(3);
            T.xx -= t3;
            T.yy -= t3;
            T.zz -= t3;
            if (aliasing && (k % 2) == 1) {
                // (-nf) & R with R = -nuEff T (symmetric), component by
                // component in place.
                const scalar m = -nuEffb[b];
                const Vec3 a = -nf;
                const scalar x = a.x * m * T.xx + a.y * m * T.xy + a.z * m * T.xz;
                const scalar y = x * m * T.xy + a.y * m * T.yy + a.z * m * T.yz;
                out[b] = Vec3{x, y, x * m * T.xz + y * m * T.yz + a.z * m * T.zz};
                return;
            }
            out[b] = dot(nf, T) * nuEffb[b];
        });
}

constexpr scalar kBig = std::numeric_limits<scalar>::max();

struct MinMax {
    Vec3 mn, mx;
    scalar sum;
};

// Over the whole patch: decomposed runs combine all processors' faces.
void reduceStats(MinMax& r) {
    scalar mx[6] = {-r.mn.x, -r.mn.y, -r.mn.z, r.mx.x, r.mx.y, r.mx.z};
    parallel::max(mx, 6);
    r.mn = {-mx[0], -mx[1], -mx[2]};
    r.mx = {mx[3], mx[4], mx[5]};
    r.sum = parallel::sum(r.sum);
}

MinMax patchStats(const std::vector<scalar>& s, label b0, label n) {
    MinMax r{{kBig, 0, 0}, {-kBig, 0, 0}, 0};
    for (label k = 0; k < n; ++k) {
        const scalar x = s[static_cast<std::size_t>(b0 + k)];
        r.mn.x = std::min(r.mn.x, x);
        r.mx.x = std::max(r.mx.x, x);
        r.sum += x;
    }
    reduceStats(r);
    return r;
}

// q -= qr on the faces of one patch.
void subtractPatch(label start, label n, const scalar* qr, scalar* q) {
    parallel_for(n, VELA_LAMBDA(label k) { q[start + k] -= qr[start + k]; });
}

MinMax patchStats(const std::vector<Vec3>& s, label b0, label n) {
    MinMax r{{kBig, kBig, kBig}, {-kBig, -kBig, -kBig}, 0};
    for (label k = 0; k < n; ++k) {
        const Vec3 x = s[static_cast<std::size_t>(b0 + k)];
        r.mn = {std::min(r.mn.x, x.x), std::min(r.mn.y, x.y), std::min(r.mn.z, x.z)};
        r.mx = {std::max(r.mx.x, x.x), std::max(r.mx.y, x.y), std::max(r.mx.z, x.z)};
    }
    reduceStats(r);
    return r;
}

}  // namespace

WallFunctionObject::WallFunctionObject(Host& host, std::string name, const io::Dictionary& dict, Kind kind)
    : FunctionObject(host, std::move(name), dict), kind_(kind) {
    // OpenFOAM 13's multiphaseEuler wallHeatFlux of one phase (phase <name>:
    // the phase's thermophysical transport, field wallHeatFlux.<name>).
    if (kind_ == Kind::wallHeatFlux && dict.found("phase")) {
        phase_ = dict.get<std::string>("phase");
        const auto& fn = host.context().registry().phaseWallHeatFlux();
        Array<scalar> coef;
        const fv::volScalarField* field = nullptr;
        if (!fn || !fn(phase_, coef, field))
            io::refuse("functionObjects",
                       dict.path() + "/phase: wallHeatFlux of the phase " + phase_ + " (no such phase in this solver)");
    }
    multiphase_ = kind_ == Kind::wallHeatFlux && phase_.empty() && !host.thermo() &&
                  host.context().registry().boundaryKappaEff() && host.findScalarField("T");
    if (kind_ == Kind::yPlus && dict.found("phase")) {
        phase_ = dict.get<std::string>("phase");
        if (!host.phaseYPlus(phase_, -1, nullptr))
            io::refuse("functionObjects",
                       "yPlus(phase=" + phase_ + "): no such phase in an OpenFOAM 13 multiphaseEuler case");
    }
    if (host.compressible() && !host.thermo() && !multiphase_ && phase_.empty()) {
        io::refuse("functionObjects", type() + " in this compressible solver: no thermophysical model");
    }
    if (kind_ == Kind::wallHeatFlux && !host.thermo() && !multiphase_ && phase_.empty()) {
        io::refuse("functionObjects", "wallHeatFlux needs a compressible solver (an energy equation)");
    }
    if (kind_ != Kind::yPlus && dict.found("patches")) {
        patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    } else {
        patches_ = wallPatches();
    }
    makeFields();
    if (kind_ == Kind::yPlus) {
        host.log() << "yPlus " << name_ << ":\n    processing all wall patches\n\n";
        // v2412 yPlus: writeFields (default true, since v2306) and
        // useWallFunction (since v2112).
        if (io::esiSince(2306)) writeFields_ = dict.getOrDefault<bool>("writeFields", true);
        if (io::esiSince(2112) && !dict.getOrDefault<bool>("useWallFunction", true))
            io::refuse("functionObjects", "yPlus " + name_ + ": useWallFunction false is not implemented");
    } else if (kind_ == Kind::wallHeatFlux) {
        host.log() << "wallHeatFlux " << name_ << ":\n";
        if (io::v2412Dialect()) {
            host.log() << "    processing (" << patches_.size() << ") wall patches:\n";
            for (label i : patches_) host.log() << "        " << host.context().patches()[i].name << "\n";
            host.log() << "\n";
        } else {
            host.log() << "    processing " << (dict.found("patches") ? "selected" : "all wall") << " patches\n\n";
        }
        // The radiative flux (written by the radiation model) is subtracted
        // when the solver has one.
        qrName_ = dict.getOrDefault<std::string>("qr", "qr");
    } else {
        host.log() << "wallShearStress " << name_ << ":\n    processing "
                   << (dict.found("patches") ? "selected" : "all wall") << " patches\n\n";
        // (writeFields from v2306; v1912, earlier ESI releases and
        // OpenFOAM 13/14 always write the field)
        if (io::esiSince(2306)) writeFields_ = dict.getOrDefault<bool>("writeFields", true);
    }
}

void WallFunctionObject::makeFields() {
    const fv::FvContext& ctx = host_.context();
    if (kind_ == Kind::yPlus) {
        y_.assign(models::nearWallDistance(host_.polyMesh(), ctx.mesh().hostGeometry().cellCentres));
        yPlus_ = std::make_unique<fv::volScalarField>(ctx, phase_.empty() ? "yPlus" : "yPlus." + phase_, scalar(0),
                                                      "calculated");
        // OpenFOAM stores the field and computes it at every execution: a
        // later function object (DMD of yPlus) reads the current values.
        publish(*yPlus_);
    } else if (kind_ == Kind::wallHeatFlux) {
        q_ = std::make_unique<fv::volScalarField>(ctx, phase_.empty() ? "wallHeatFlux" : "wallHeatFlux." + phase_,
                                                  scalar(0), "calculated");
        // OpenFOAM stores the field: a later function object (a sets or
        // surfaces sample of wallHeatFlux) finds it when it runs.
        const io::DimensionSet d = solvers::dimensions(1, 0, -3);
        publish(*q_, &d);
    } else {
        tau_ = std::make_unique<fv::volVectorField>(ctx, "wallShearStress", Vec3{}, "calculated");
        // Found by later function objects (a coded one's lookupObject), as
        // OpenFOAM's stored result; filled when this one writes.
        publish(*tau_);
    }
}

void WallFunctionObject::releaseMesh() {
    y_ = Array<scalar>();
    yPlus_.reset();
    tau_.reset();
    q_.reset();
}

void WallFunctionObject::execute() {
    if (kind_ == Kind::yPlus) computeYPlus();
    if (kind_ == Kind::wallHeatFlux && io::esiSince(2006)) {
        computeWallHeatFlux();
        reportWallHeatFlux();
    }
}

// The wall heat flux's min, max and integral per patch, in the log and the
// wallHeatFlux file.
void WallFunctionObject::reportWallHeatFlux() {
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    std::ostream& log = host_.log();
    const std::vector<scalar> qb = q_->boundaryToHost();
    const auto geo = host_.context().mesh().hostGeometry();
    DatFile& f = file("wallHeatFlux");
    // OpenFOAM 13/14: min, max, Q = integral and q = Q/area per patch; the
    // time column is a plain number in the file's (scientific) format.
    if (!headerWritten_) {
        f.header("Wall heat-flux");
        // OpenFOAM 13/14 add the patch-mean flux and units to the names.
        if (io::foundationDialect())
            f.columns({"patch", "min [W/m^2]", "max [W/m^2]", "Q [W]", "q [W/m^2]"});
        else
            f.columns({"patch", "min", "max", "integral"});
        headerWritten_ = true;
    }
    for (label i : patches_) {
        if (parallel::sum(static_cast<long long>(pl[i].size)) == 0) continue;
        const label b0 = pl[i].start - nInt;
        MinMax s = patchStats(qb, b0, pl[i].size);
        scalar integral = 0;
        scalar area = 0;
        for (label k = 0; k < pl[i].size; ++k) {
            const scalar a = mag(geo.faceAreas[static_cast<std::size_t>(pl[i].start + k)]);
            integral += qb[static_cast<std::size_t>(b0 + k)] * a;
            area += a;
        }
        integral = parallel::sum(integral);
        if (io::foundationDialect()) {
            const scalar mean = integral / parallel::sum(area);
            if (log_) {
                log << "    min, max, Q [W], q [W/m^2] for patch " << pl[i].name << " = " << host_.num(s.mn.x) << ", "
                    << host_.num(s.mx.x) << ", " << host_.num(integral) << ", " << host_.num(mean) << "\n";
            }
            // The time column is the user time as a number, not the name.
            f.os() << f.fmt(std::strtod(host_.timeName().c_str(), nullptr));
            f.word(pl[i].name) << s.mn.x << s.mx.x << integral << mean;
            f.endRow();
            continue;
        }
        if (log_) {
            log << "    min/max/integ(" << pl[i].name << ") = " << host_.num(s.mn.x) << ", " << host_.num(s.mx.x)
                << ", " << host_.num(integral) << "\n";
        }
        f.time(host_.timeName());
        f.word(pl[i].name) << s.mn.x << s.mx.x << integral;
        f.endRow();
    }
}

void WallFunctionObject::wallViscosities(std::vector<scalar>& nuW, std::vector<scalar>& muEff) const {
    const thermo::FluidThermo& th = *host_.thermo();
    const std::vector<scalar> mu = th.mu().boundaryToHost();
    const fv::volScalarField* rhoF = host_.findScalarField("rho");
    if (!rhoF) throw std::runtime_error("function object " + name_ + ": no density field rho");
    const std::vector<scalar> rho = rhoF->boundaryToHost();
    std::vector<scalar> nut;
    if (const fv::volScalarField* f = host_.findScalarField("nut")) nut = f->boundaryToHost();
    nuW.resize(mu.size());
    muEff.resize(mu.size());
    for (std::size_t b = 0; b < mu.size(); ++b) {
        nuW[b] = rho[b] > 0 ? mu[b] / rho[b] : scalar(0);
        muEff[b] = mu[b] + (nut.empty() ? scalar(0) : rho[b] * nut[b]);
    }
}

void WallFunctionObject::computeYPlus() {
    const fv::FvContext& ctx = host_.context();
    if (!phase_.empty()) {
        for (label i : patches_) host_.phaseYPlus(phase_, i, yPlus_->boundary().data());
        return;
    }
    const auto& pl = ctx.patches();
    const fv::volVectorField& U = host_.U();
    const fv::volScalarField* nut = host_.findScalarField("nut");
    const fv::volScalarField* k = host_.findScalarField("k");
    const fv::volScalarField* nuF = host_.nuIsField() ? host_.findScalarField("nu") : nullptr;
    const scalar nu = host_.nu();
    const scalar* nuEffB = nullptr;
    const scalar* nuB = nuF ? nuF->boundary().data() : nullptr;
    Array<scalar> nuWArr, nuEffArr;
    if (host_.thermo()) {
        // Compressible: nu = mu/rho at the wall, nuEff = nu + nut.
        std::vector<scalar> nuW, muEff, nuEff;
        wallViscosities(nuW, muEff);
        std::vector<scalar> nutB;
        if (nut) nutB = nut->boundaryToHost();
        nuEff = nuW;
        for (std::size_t b = 0; b < nuEff.size(); ++b) nuEff[b] += nutB.empty() ? scalar(0) : nutB[b];
        nuWArr.assign(nuW);
        nuEffArr.assign(nuEff);
        nuB = nuWArr.data();
        nuEffB = nuEffArr.data();
    } else {
        nuEffB = host_.turbulence().nuEff().boundary().data();
    }
    const scalar Cmu25 = std::pow(scalar(0.09), scalar(0.25));
    const label nInt = ctx.nInternalFaces();
    const auto* ev = dynamic_cast<const models::EddyViscosity*>(&host_.turbulence());
    // OpenFOAM 13: the yPlus of the wall functions and of the other walls
    // both take the momentum transport model's near-wall distance (yb(),
    // nearWallDist), which follows the moving and restitched mesh.
    if (ev && ev->wallData().of13 && ev->wallData().y.size() == y_.size())
        mem::copyBackendToBackend(y_.data(), ev->wallData().y.data(), sizeof(scalar) * y_.size());
    for (label i : patches_) {
        int mode = kGeneric;
        if (nut) {
            const std::string& t = nut->patchField(i).type();
            if ((t == "nutkWallFunction" || t == "nutkRoughWallFunction" || t == "nutkAtmRoughWallFunction" ||
                 t == "atmNutkWallFunction") &&
                k)
                mode = kNutk;
            // u_tau iterated from the wall nut (nutWallFunction::yPlus()), or
            // the U-based laws' own y+.
            if ((t == "nutUBlendedWallFunction" || t == "nutUSpaldingWallFunction" || t == "nutUWallFunction" ||
                 t == "nutURoughWallFunction" || t == "nutTabulatedWallFunction") &&
                ev && ev->wallFunctionYPlus(i, yPlus_->boundary().data()))
                continue;
        }
        yPlusPatch(ctx.view(), pl[i].start - nInt, pl[i].size, mode, nu, Cmu25, y_.data(), U.internal().data(),
                   U.boundary().data(), nuEffB, k ? k->internal().data() : nullptr, nuB, yPlus_->boundary().data(),
                   // (the viscous-sublayer branch of nutkWallFunction::yPlus from ESI v2112)
                   io::esiSince(2112) ? models::WallFunctionCoeffs{}.yPlusLam() : scalar(0));
    }
}

void WallFunctionObject::computeWallShearStress() {
    const fv::FvContext& ctx = host_.context();
    const auto& pl = ctx.patches();
    const fv::volVectorField& U = host_.U();
    const auto gradU = fv::fvc::grad(U, host_.schemes().grad("grad(" + U.name() + ")"));
    // Incompressible: kinematic, nuEff; compressible: in Pa, mu + rho nut.
    const scalar* visc = nullptr;
    Array<scalar> muEffArr;
    if (host_.thermo()) {
        std::vector<scalar> nuW, muEff;
        wallViscosities(nuW, muEff);
        muEffArr.assign(muEff);
        visc = muEffArr.data();
    } else {
        visc = host_.turbulence().nuEff().boundary().data();
    }
    const label nInt = ctx.nInternalFaces();
    const char* alias = std::getenv("VELA_EMULATE_V1912_ALIASING");
    const bool aliasing = alias && *alias && std::string(alias) != "0";
    for (label i : patches_) {
        wallShearPatch(ctx.view(), pl[i].start - nInt, pl[i].size, gradU.boundary().data(), visc,
                       tau_->boundary().data(), aliasing);
    }
}

void WallFunctionObject::computeWallHeatFlux() {
    const fv::FvContext& ctx = host_.context();
    const auto& pl = ctx.patches();
    if (!phase_.empty()) {
        // q = coef snGrad(field) of the phase's transport (solid isotropic:
        // alpha kappa and T), less the radiative flux.
        Array<scalar> coef;
        const fv::volScalarField* f = nullptr;
        if (!ctx.registry().phaseWallHeatFlux()(phase_, coef, f) || !f)
            throw std::runtime_error("wallHeatFlux " + name_ + ": no phase " + phase_);
        const label nInt = ctx.nInternalFaces();
        const fv::volScalarField* qr = host_.findScalarField(qrName_);
        for (label i : patches_) {
            const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&f->patchField(i));
            if (mp && pl[i].size > 0 && !mp->coupled())
                wallHeatFluxMixedPatch(ctx.view(), pl[i].start - nInt, pl[i].size, f->internal().data(),
                                       mp->valueFraction().data(), mp->refValue().data(), mp->refGrad().data(),
                                       coef.data(), q_->boundary().data());
            else
                wallHeatFluxPatch(ctx.view(), pl[i].start - nInt, pl[i].size, f->internal().data(),
                                  f->boundary().data(), coef.data(), q_->boundary().data());
            if (qr) subtractPatch(pl[i].start - nInt, pl[i].size, qr->boundary().data(), q_->boundary().data());
        }
        return;
    }
    if (multiphase_) {
        const fv::volScalarField& T = *host_.findScalarField("T");
        const Array<scalar> ke = ctx.registry().boundaryKappaEff()();
        const label nInt = ctx.nInternalFaces();
        const fv::volScalarField* qr = host_.findScalarField(qrName_);
        for (label i : patches_) {
            // OpenFOAM 13 solid regions (q = kappa snGrad(T)): a mixed wall's
            // snGrad from its coefficients, as for a phase above.
            const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&T.patchField(i));
            // At the start (OpenFOAM 13 executeAtStart) the walls are still
            // as read (a mixed wall's refValue its value, valueFraction 1):
            // the solid's temperature before the set-up update.
            if (io::foundationDialect() && host_.time() == host_.startTime()) {
                if (const fv::volScalarField* T0 = host_.findScalarField("T:start")) {
                    wallHeatFluxPatch(ctx.view(), pl[i].start - nInt, pl[i].size, T0->internal().data(),
                                      T0->boundary().data(), ke.data(), q_->boundary().data());
                    if (qr) subtractPatch(pl[i].start - nInt, pl[i].size, qr->boundary().data(), q_->boundary().data());
                    continue;
                }
            }
            if (io::foundationDialect() && mp && pl[i].size > 0 && !mp->coupled()) {
                wallHeatFluxMixedPatch(ctx.view(), pl[i].start - nInt, pl[i].size, T.internal().data(),
                                       mp->valueFraction().data(), mp->refValue().data(), mp->refGrad().data(),
                                       ke.data(), q_->boundary().data());
                if (qr) subtractPatch(pl[i].start - nInt, pl[i].size, qr->boundary().data(), q_->boundary().data());
                continue;
            }
            // q = kappaEff snGrad(T), the mixture's kappaEff (OpenFOAM v2412
            // multiphaseInterSystem).
            wallHeatFluxPatch(ctx.view(), pl[i].start - nInt, pl[i].size, T.internal().data(), T.boundary().data(),
                              ke.data(), q_->boundary().data());
            if (qr) subtractPatch(pl[i].start - nInt, pl[i].size, qr->boundary().data(), q_->boundary().data());
        }
        return;
    }
    const thermo::FluidThermo& th = *host_.thermo();
    // alphaEff of the energy variable: CpByCpv (alpha + alphat).
    const fv::volScalarField* alphat = host_.findScalarField("alphat");
    const fv::volScalarField alphaEff = alphat ? th.alphaEff(*alphat) : th.alphahe();
    const label nInt = ctx.nInternalFaces();
    const fv::volScalarField* qr = host_.findScalarField(qrName_);
    // v1912 sets the field on every patch that is not coupled (the patches
    // entry only selects what is reported); v2412 and OpenFOAM 13 on the
    // selected patches only.
    std::vector<label> fieldPatches = patches_;
    if (!io::foundationDialect() && io::esiVersion() < 2412) {
        fieldPatches.clear();
        for (label i = 0; i < static_cast<label>(pl.size()); ++i)
            if (pl[i].type != "empty" && !th.he().patchField(i).coupled()) fieldPatches.push_back(i);
    }
    for (label i : fieldPatches) {
        // The extra v1912 patches (inlets, outlets): snGrad from a mixed
        // energy condition's coefficients, as OpenFOAM's mixed snGrad (zero
        // on an inletOutlet's outflow faces).
        const auto* mp = dynamic_cast<const fv::MixedPatchField<scalar>*>(&th.he().patchField(i));
        if (mp && pl[i].size > 0 && std::find(patches_.begin(), patches_.end(), i) == patches_.end())
            wallHeatFluxMixedPatch(ctx.view(), pl[i].start - nInt, pl[i].size, th.he().internal().data(),
                                   mp->valueFraction().data(), mp->refValue().data(), mp->refGrad().data(),
                                   alphaEff.boundary().data(), q_->boundary().data());
        else
        wallHeatFluxPatch(ctx.view(), pl[i].start - nInt, pl[i].size, th.he().internal().data(),
                          th.he().boundary().data(), alphaEff.boundary().data(), q_->boundary().data());
        if (qr) subtractPatch(pl[i].start - nInt, pl[i].size, qr->boundary().data(), q_->boundary().data());
    }
}

void WallFunctionObject::write() {
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    std::ostream& log = host_.log();
    if (kind_ == Kind::yPlus) {
        computeYPlus();
        if (writeFields_) writeField(solvers::toFieldData(*yPlus_, solvers::dimensions(0, 0, 0)));
        const std::vector<scalar> yb = yPlus_->boundaryToHost();
        DatFile& f = file(phase_.empty() ? "yPlus" : "yPlus." + phase_);
        if (!headerWritten_) {
            f.header("y+ ()");
            f.columns({"patch", "min", "max", "average"});
            headerWritten_ = true;
        }
        if (log_) log << "yPlus " << name_ << " write:\n" << (writeFields_ ? "    writing field yPlus\n" : "");
        for (label i : patches_) {
            const long long size = parallel::sum(static_cast<long long>(pl[i].size));
            if (size == 0) continue;
            const MinMax s = patchStats(yb, pl[i].start - nInt, pl[i].size);
            const scalar avg = s.sum / static_cast<scalar>(size);
            if (log_) {
                log << "    patch " << pl[i].name << " y+ : min = " << host_.num(s.mn.x)
                    << ", max = " << host_.num(s.mx.x) << ", average = " << host_.num(avg) << "\n";
            }
            f.time(host_.timeName());
            f.word(pl[i].name) << s.mn.x << s.mx.x << avg;
            f.endRow();
        }
    } else if (kind_ == Kind::wallHeatFlux) {
        // OpenFOAM from v2006 computes and reports at every execution and only
        // writes the field here; v1912 does it all at the write.
        if (!io::esiSince(2006)) computeWallHeatFlux();
        writeField(solvers::toFieldData(*q_, solvers::dimensions(1, 0, -3)));
        if (log_) log << "wallHeatFlux " << name_ << " write:\n    writing field " << q_->name() << "\n";
        if (!io::esiSince(2006)) reportWallHeatFlux();
    } else {
        computeWallShearStress();
        // OpenFOAM stores the field: later function objects (coded ones
        // too) look it up.
        {
            const io::DimensionSet d = host_.thermo() ? solvers::dimensions(1, -1, -2) : solvers::dimensions(0, 2, -2);
            publish(*tau_, &d);
        }
        if (writeFields_)
            writeField(solvers::toFieldData(
                *tau_, host_.thermo() ? solvers::dimensions(1, -1, -2) : solvers::dimensions(0, 2, -2)));
        const std::vector<Vec3> tb = tau_->boundaryToHost();
        DatFile& f = file("wallShearStress");
        if (!headerWritten_) {
            f.header("Wall shear stress");
            f.columns({"patch", "min", "max"});
            headerWritten_ = true;
        }
        if (log_) log << "wallShearStress " << name_ << " write:\n    writing field wallShearStress\n";
        for (label i : patches_) {
            if (parallel::sum(static_cast<long long>(pl[i].size)) == 0) continue;
            const MinMax s = patchStats(tb, pl[i].start - nInt, pl[i].size);
            if (log_) {
                log << "    min/max(" << pl[i].name << ") = (" << host_.num(s.mn.x) << " " << host_.num(s.mn.y) << " "
                    << host_.num(s.mn.z) << "), (" << host_.num(s.mx.x) << " " << host_.num(s.mx.y) << " "
                    << host_.num(s.mx.z) << ")\n";
            }
            // OpenFOAM 13 writes the user time value unpadded (v1912: the time name).
            if (io::foundationDialect())
                f.os() << f.fmt(host_.timeToUserTime(host_.time()));
            else
                f.time(host_.timeName());
            f.word(pl[i].name) << s.mn << s.mx;
            f.endRow();
        }
    }
    if (log_) log << "\n";
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== heatTransferCoeff

HeatTransferCoeff::HeatTransferCoeff(Host& host, std::string name, const io::Dictionary& dict, bool multiphase)
    : FunctionObject(host, std::move(name), dict), multiphase_(multiphase) {
    if (multiphase_) {
        if (host.thermo() || !host.context().registry().boundaryKappaEff() || !host.findScalarField("T"))
            io::refuse("functionObjects",
                       "multiphaseInterHtcModel needs icoReactingMultiphaseInterFoam (a multiphaseInterSystem)");
    } else if (!host.thermo()) {
        io::refuse("functionObjects", "heatTransferCoeff needs a compressible solver (an energy equation)");
    }
    const std::string field = dict.getOrDefault<std::string>("field", "T");
    if (field != "T") throw std::runtime_error(dict.path() + ": field " + field + " (only T)");
    // v2412 fieldExpression: <type>(<field>) when the field is not the
    // default argument ("htc:<model>").
    result_ = dict.getOrDefault<std::string>(
        "result", std::string(multiphase_ ? "multiphaseInterHtcModel" : "heatTransferCoeff") + "(" + field + ")");
    patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    const std::string model = dict.get<std::string>("htcModel");
    if (model == "fixedReferenceTemperature") {
        fixedReference_ = true;
        TRef_ = dict.get<double>("TRef");
    } else if (model != "localReferenceTemperature") {
        io::refuse("functionObjects", dict.path() + ": htcModel " + model +
                                          " is not supported (fixedReferenceTemperature, localReferenceTemperature)");
    }
    if (multiphase_) {
        qrName_ = dict.getOrDefault<std::string>("qr", "qr");
        host.log() << "Selecting heat transfer coefficient model " << model << "\n";
    } else {
        io::notices().ignored(dict, "qr", "heatTransferCoeff: no radiation model, so no radiative heat flux");
    }
    const fv::FvContext& ctx = host.context();
    htc_ = std::make_unique<fv::volScalarField>(ctx, result_, scalar(0), "calculated");
    q_ = std::make_unique<fv::volScalarField>(ctx, "wallHeatFlux", scalar(0), "calculated");
    publish(*htc_, &dims_);
}

void HeatTransferCoeff::execute() {
    // htc = q / (Tref - Tw), q the wall heat flux into the fluid (as
    // wallHeatFlux), Tref TRef or the wall cell's T, as OpenFOAM v1912.
    const fv::FvContext& ctx = host_.context();
    const auto& pl = ctx.patches();
    if (multiphase_) {
        // OpenFOAM v2412 multiphaseInterHtcModel: q = kappaEff snGrad(T) + qr,
        // htc = q / (Tref - Tw + ROOTVSMALL).
        const fv::volScalarField& T = *host_.findScalarField("T");
        const Array<scalar> ke = ctx.registry().boundaryKappaEff()();
        const fv::volScalarField* qr = host_.findScalarField(qrName_);
        const label nInt = ctx.nInternalFaces();
        const fv::FvView v = ctx.view();
        const scalar* Ti = T.internal().data();
        const scalar* Tb = T.boundary().data();
        const scalar* qrb = qr ? qr->boundary().data() : nullptr;
        scalar* q = q_->boundary().data();
        scalar* h = htc_->boundary().data();
        const bool fixed = fixedReference_;
        const scalar TRef = static_cast<scalar>(TRef_);
        const scalar eps = sizeof(scalar) == 8 ? scalar(1e-150) : scalar(1e-18);
        for (label i : patches_) {
            const label b0 = pl[i].start - nInt;
            wallHeatFluxPatch(v, b0, pl[i].size, Ti, Tb, ke.data(), q);
            parallel_for(
                pl[i].size, VELA_LAMBDA(label k) {
                    const label b = b0 + k;
                    const scalar qq = qrb ? q[b] + qrb[b] : q[b];
                    h[b] = qq / ((fixed ? TRef : Ti[v.m.owner[nInt + b]]) - Tb[b] + eps);
                });
        }
        return;
    }
    const thermo::FluidThermo& th = *host_.thermo();
    const fv::volScalarField* alphat = host_.findScalarField("alphat");
    const fv::volScalarField alphaEff = alphat ? th.alphaEff(*alphat) : th.alphahe();
    const label nInt = ctx.nInternalFaces();
    const fv::FvView v = ctx.view();
    const scalar* Ti = th.T().internal().data();
    const scalar* Tb = th.T().boundary().data();
    const scalar* q = q_->boundary().data();
    scalar* h = htc_->boundary().data();
    const bool fixed = fixedReference_;
    const scalar TRef = static_cast<scalar>(TRef_);
    for (label i : patches_) {
        const label b0 = pl[i].start - nInt;
        wallHeatFluxPatch(v, b0, pl[i].size, th.he().internal().data(), th.he().boundary().data(),
                          alphaEff.boundary().data(), q_->boundary().data());
        parallel_for(
            pl[i].size, VELA_LAMBDA(label k) {
                const label b = b0 + k;
                scalar d = (fixed ? TRef : Ti[v.m.owner[nInt + b]]) - Tb[b];
                const scalar tiny = std::numeric_limits<scalar>::min();
                if ((d < 0 ? -d : d) < tiny) d = tiny;
                h[b] = q[b] / d;
            });
    }
}

void HeatTransferCoeff::write() {
    if (log_) host_.log() << "    functionObjects::" << type() << " " << name_ << " writing field: " << result_ << "\n";
    writeField(solvers::toFieldData(*htc_, dims_, "calculated"));
}

}  // namespace vela::functionObjects
