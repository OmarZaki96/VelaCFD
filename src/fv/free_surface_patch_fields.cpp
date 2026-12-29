// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Boundary conditions of single-phase free-surface flows
// (potentialFreeSurfaceFoam): waveSurfacePressure,
// pressureInletOutletParSlipVelocity and fixedNormalInletOutletVelocity.
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "vela/io/case.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"

namespace vela::fv {

namespace {

const std::string& patchName(const FvContext& ctx, label patchi) { return ctx.patches()[patchi].name; }

const io::Dictionary* needDict(const FvContext& ctx, label patchi, const std::shared_ptr<const io::Dictionary>& d,
                               const std::string& type) {
    if (!d) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs its dictionary entries");
    return d.get();
}

std::string word(const io::Dictionary& d, const char* key, const char* deflt) {
    return d.found(key) ? d.get<std::string>(key) : std::string(deflt);
}

template <class T>
void toDevice(Array<T>& dst, const std::vector<T>& v, label n) {
    if (v.size() == 1)
        fillArray(dst, n, v[0]);
    else
        dst.assign(v);
}

// --- kernels (free functions: nvcc forbids device lambdas in constructors
// and non-public member functions) -------------------------------------------

// zeta = zeta0 + dZ (Euler) or (c0 zeta0 - c00 zeta00 + dZ)/c (backward),
// dZ = ((dt n) phi)/|Sf| (/rho); p = -g.zeta.
void waveSurfaceKernel(const FvMeshView m, label start, label n, const scalar* phi, const scalar* rho,
                       const scalar* rhoP, scalar dt, bool backward, scalar c, scalar c0, scalar c00, const Vec3* z0,
                       const Vec3* z00, Vec3 g, Vec3* zeta, scalar* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            Vec3 dZ = (nf * dt) * phi[i] / m.magSf[f];
            if (rho) dZ = dZ / rho[i];
            Vec3 z;
            if (backward)
                z = (z0[i] * c0 - z00[i] * c00 + dZ) / c;
            else
                z = z0[i] + dZ;
            zeta[i] = z;
            const Vec3 mg{-g.x, -g.y, -g.z};
            rv[i] = rhoP ? rhoP[i] * dot(mg, z) : dot(mg, z);
        });
}

void copyVec(label n, const Vec3* src, Vec3* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

// refValue = Ut + n phi/|Sf| (phi/(rho |Sf|)), Ut = Up - n (Up.n);
// valueFraction = 1 - pos0(phi).
void parSlipKernel(const FvMeshView m, label start, label n, const Vec3* internal, const scalar* phi, const scalar* rho,
                   Vec3* rv, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 up = internal[m.owner[f]];
            const Vec3 ut = up - nf * dot(up, nf);
            rv[i] = rho ? ut + nf * phi[i] / (rho[i] * m.magSf[f]) : ut + nf * phi[i] / m.magSf[f];
            vf[i] = scalar(1) - (phi[i] >= 0 ? scalar(1) : scalar(0));
        });
}

// directionMixed with valueFraction vf = n n, then vf += w (I - vf)
// (w = neg(phi) with fixTangentialInflow, else 0), and refGrad = 0.
struct Sym {
    scalar xx, xy, xz, yy, yz, zz;
};
VELA_HD inline Sym dmFraction(const Vec3& nf, scalar w) {
    Sym s{nf.x * nf.x, nf.x * nf.y, nf.x * nf.z, nf.y * nf.y, nf.y * nf.z, nf.z * nf.z};
    if (w != 0) {
        s.xx += w * (1 - s.xx);
        s.xy += w * (0 - s.xy);
        s.xz += w * (0 - s.xz);
        s.yy += w * (1 - s.yy);
        s.yz += w * (0 - s.yz);
        s.zz += w * (1 - s.zz);
    }
    return s;
}
VELA_HD inline Vec3 symDot(const Sym& s, const Vec3& v) {
    return {s.xx * v.x + s.xy * v.y + s.xz * v.z, s.xy * v.x + s.yy * v.y + s.yz * v.z,
            s.xz * v.x + s.yz * v.y + s.zz * v.z};
}
// valueFraction . refValue + (I - valueFraction) . (pif + 0)
VELA_HD inline Vec3 dmValue(const Sym& s, const Vec3& rv, const Vec3& pif) {
    const Sym c{1 - s.xx, 0 - s.xy, 0 - s.xz, 1 - s.yy, 0 - s.yz, 1 - s.zz};
    return symDot(s, rv) + symDot(c, pif);
}
VELA_HD inline Vec3 dmDiag(const Sym& s) {
    return {std::sqrt(s.xx < 0 ? -s.xx : s.xx), std::sqrt(s.yy < 0 ? -s.yy : s.yy), std::sqrt(s.zz < 0 ? -s.zz : s.zz)};
}

enum class DmOp { evaluate, snGrad, vic, vbc, gic, gbc, assign };

void directionMixedKernel(const FvMeshView m, label start, label n, DmOp op, const Vec3* rv, const scalar* w,
                          const Vec3* internal, Vec3* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Sym s = dmFraction(nf, w[i]);
            const Vec3 diag = dmDiag(s);
            const scalar dc = m.deltaCoeffs[f];
            if (op == DmOp::vic) {
                out[i] = Vec3{1, 1, 1} - diag;
                return;
            }
            if (op == DmOp::gic) {
                out[i] = -dc * diag;
                return;
            }
            if (op == DmOp::assign) {
                // internal: the assigned boundary-face values
                out[i] = dmValue(s, rv[i], internal[i]);
                return;
            }
            const Vec3 pif = internal[m.owner[f]];
            const Vec3 val = dmValue(s, rv[i], pif);
            switch (op) {
                case DmOp::evaluate:
                    out[i] = val;
                    break;
                case DmOp::snGrad:
                    out[i] = (val - pif) * dc;
                    break;
                case DmOp::vbc:
                    out[i] = val - cmptMultiply(Vec3{1, 1, 1} - diag, pif);
                    break;
                default:  // gbc
                    out[i] = (val - pif) * dc - cmptMultiply(-dc * diag, pif);
                    break;
            }
        });
}

void inflowKernel(label n, const scalar* phi, scalar* w) {
    parallel_for(n, VELA_LAMBDA(label i) { w[i] = phi[i] < 0 ? scalar(1) : scalar(0); });
}

}  // namespace

// ------------------------------------------------------ waveSurfacePressure
WaveSurfacePressurePatchField::WaveSurfacePressurePatchField(const FvContext& ctx, label patchi,
                                                             const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, spec, "waveSurfacePressure") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "waveSurfacePressure");
    if (spec.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": waveSurfacePressure needs a value");
    phiName_ = word(d, "phi", "phi");
    zetaName_ = word(d, "zeta", "zeta");
    rhoName_ = word(d, "rho", "rho");
    fillArray(zeta_, size_, Vec3{0, 0, 0});
}

void WaveSurfacePressurePatchField::setZeta(const std::vector<Vec3>& values) {
    if (values.empty()) return;
    toDevice(zeta_, values, size_);
}

void WaveSurfacePressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const FieldRegistry& reg = ctx_.registry();
    if (!reg.hasGravity() || !reg.schemes())
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": waveSurfacePressure needs a free-surface solver (potentialFreeSurfaceFoam)");
    if (!args.phiBoundary && !reg.surfaceScalar(phiName_)) {
        updated_ = false;
        return;
    }
    // OpenFOAM's zeta.oldTime(): created from the current zeta at the first
    // update. v1912: boundaryFieldRef() stores the old time when zeta's time
    // index differs from the current one, and only that store sets the
    // index: in the first time step the second update already stores the
    // first update's zeta (zeta was made at the start time index).
    if (!haveOld_) {
        zeta0_.resize(size_);
        zeta00_.resize(size_);
        copyVec(size_, zeta_.data(), zeta0_.data());
        copyVec(size_, zeta_.data(), zeta00_.data());
        haveOld_ = true;
        // OpenFOAM 13 creates zeta in the condition's constructor and the
        // first boundaryFieldRef() sets its time index before oldTime()
        // exists: zeta.oldTime() stays the start value for the whole step.
        if (io::foundationDialect()) timeIndex_ = reg.timeIndex();
    } else if (timeIndex_ != reg.timeIndex()) {
        std::swap(zeta0_, zeta00_);
        copyVec(size_, zeta_.data(), zeta0_.data());
        timeIndex_ = reg.timeIndex();
    }
    const DdtScheme ddt = reg.schemes()->ddt(zetaName_);
    bool backward = false;
    switch (ddt.kind) {
        case DdtScheme::Kind::Euler:
        case DdtScheme::Kind::CrankNicolson:
            break;
        case DdtScheme::Kind::backward:
            backward = true;
            break;
        default:
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": waveSurfacePressure supports the Euler, CrankNicolson and backward ddt "
                                     "schemes for " +
                                     zetaName_);
    }
    const double dt = reg.deltaT(), dt0 = reg.deltaT0();
    const double c = 1.0 + dt / (dt + dt0);
    const double c00 = dt * dt / (dt0 * (dt + dt0));
    const double c0 = c + c00;
    const scalar* rho = reg.massFlux(phiName_) ? patchValues(rhoName_) : nullptr;
    // OpenFOAM 13 (isothermalFluid): p_rgh = -rho_b (g & zeta); v1912's
    // kinematic potentialFreeSurfaceFoam: -(g & zeta).
    const scalar* rhoP = io::foundationDialect() ? patchValues(rhoName_) : nullptr;
    waveSurfaceKernel(ctx_.mesh().view(), start_, size_, patchFlux(args, phiName_), rho, rhoP, static_cast<scalar>(dt),
                      backward, static_cast<scalar>(c), static_cast<scalar>(c0), static_cast<scalar>(c00),
                      zeta0_.data(), zeta00_.data(), reg.gravity(), zeta_.data(), refValue().data());
}

// ---------------------------------------- pressureInletOutletParSlipVelocity
namespace {
PatchFieldSpec<Vec3> parSlipSpec(const FvContext& ctx, label patchi, PatchFieldSpec<Vec3> s) {
    if (s.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) +
                                 ": pressureInletOutletParSlipVelocity needs a value");
    s.refValue = s.value;
    s.refGradient = {Vec3{0, 0, 0}};
    s.valueFraction = {scalar(0)};
    return s;
}
}  // namespace

PressureInletOutletParSlipVelocityPatchField::PressureInletOutletParSlipVelocityPatchField(
    const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::mixed, parSlipSpec(ctx, patchi, spec),
                            "pressureInletOutletParSlipVelocity") {
    phiName_ = spec.dict ? word(*spec.dict, "phi", "phi") : std::string("phi");
    rhoName_ = spec.dict ? word(*spec.dict, "rho", "rho") : std::string("rho");
}

void PressureInletOutletParSlipVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    if (!args.phiBoundary && !ctx_.registry().surfaceScalar(phiName_)) {
        updated_ = false;
        return;
    }
    const auto* U = static_cast<const Vec3*>(args.internal);
    if (!U) throw std::logic_error("pressureInletOutletParSlipVelocity: update without the internal field");
    const scalar* rho = ctx_.registry().massFlux(phiName_) ? patchValues(rhoName_) : nullptr;
    parSlipKernel(ctx_.mesh().view(), start_, size_, U, patchFlux(args, phiName_), rho, refValue().data(),
                  valueFraction().data());
}

// ------------------------------------------- fixedNormalInletOutletVelocity
FixedNormalInletOutletVelocityPatchField::FixedNormalInletOutletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                                   const PatchFieldSpec<Vec3>& spec)
    : PatchField<Vec3>(ctx, patchi) {
    const std::string t = "fixedNormalInletOutletVelocity";
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, t);
    if (spec.value.empty() && size_ > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs a value");
    phiName_ = word(d, "phi", "phi");
    if (!d.found("fixTangentialInflow"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs fixTangentialInflow");
    fixTangentialInflow_ = d.get<bool>("fixTangentialInflow");
    const io::Dictionary* nv = d.findDict("normalVelocity");
    if (!nv)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs a normalVelocity dictionary");
    const std::string nt = nv->get<std::string>("type");
    if (nt == "uniformFixedValue" && nv->found("uniformValue")) {
        uniformNormal_ = Function1<Vec3>::New("uniformValue", *nv);
        fillArray(refValue_, size_, uniformNormal_->value(ctx.registry().time()));
        if (const io::Entry* e = nv->findEntry("value")) e->markUsed();
    } else if (nt == "fixedValue") {
        if (!nv->found("value"))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " normalVelocity needs a value");
        toDevice(refValue_, readPatchValues<Vec3>(*nv, "value", size_), size_);
    } else {
        io::refuse("fixedNormalInletOutletVelocityNormal",
                   "patch " + patchName(ctx, patchi) + ": " + t + " with a " + nt +
                       " normalVelocity is not supported (fixedValue, uniformFixedValue)");
    }
    fillArray(inflow_, size_, scalar(0));
}

FixedNormalInletOutletVelocityPatchField::~FixedNormalInletOutletVelocityPatchField() = default;

void FixedNormalInletOutletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    if (uniformNormal_ && !uniformNormal_->isConstant())
        fillArray(refValue_, size_, uniformNormal_->value(ctx_.registry().time()));
    if (fixTangentialInflow_) {
        if (!args.phiBoundary && !ctx_.registry().surfaceScalar(phiName_)) {
            updated_ = false;
            return;
        }
        inflowKernel(size_, patchFlux(args, phiName_), inflow_.data());
    }
}

void FixedNormalInletOutletVelocityPatchField::evaluate(const Vec3* internal, Vec3* boundary) const {
    directionMixedKernel(ctx_.mesh().view(), start_, size_, DmOp::evaluate, refValue_.data(), inflow_.data(), internal,
                         boundary + bstart_);
}
void FixedNormalInletOutletVelocityPatchField::assign(const Vec3* values, Vec3* boundary) const {
    directionMixedKernel(ctx_.mesh().view(), start_, size_, DmOp::assign, refValue_.data(), inflow_.data(),
                         values + bstart_, boundary + bstart_);
}
void FixedNormalInletOutletVelocityPatchField::snGrad(const Vec3* internal, Vec3* out) const {
    directionMixedKernel(ctx_.mesh().view(), start_, size_, DmOp::snGrad, refValue_.data(), inflow_.data(), internal,
                         out + bstart_);
}
void FixedNormalInletOutletVelocityPatchField::valueInternalCoeffs(Vec3* out) const {
    directionMixedKernel(ctx_.mesh().view(), start_, size_, DmOp::vic, refValue_.data(), inflow_.data(), nullptr,
                         out + bstart_);
}
void FixedNormalInletOutletVelocityPatchField::valueBoundaryCoeffs(const Vec3* internal, const Vec3*, Vec3* out) const {
    directionMixedKernel(ctx_.mesh().view(), start_, size_, DmOp::vbc, refValue_.data(), inflow_.data(), internal,
                         out + bstart_);
}
void FixedNormalInletOutletVelocityPatchField::gradientInternalCoeffs(Vec3* out) const {
    directionMixedKernel(ctx_.mesh().view(), start_, size_, DmOp::gic, refValue_.data(), inflow_.data(), nullptr,
                         out + bstart_);
}
void FixedNormalInletOutletVelocityPatchField::gradientBoundaryCoeffs(const Vec3* internal, const Vec3*,
                                                                      Vec3* out) const {
    directionMixedKernel(ctx_.mesh().view(), start_, size_, DmOp::gbc, refValue_.data(), inflow_.data(), internal,
                         out + bstart_);
}

}  // namespace vela::fv
