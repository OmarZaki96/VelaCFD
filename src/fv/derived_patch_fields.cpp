// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/derived_patch_fields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <unordered_set>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <utility>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/core/memory.hpp"
#include "vela/fv/external_wall_coeffs.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/mrf.hpp"
#include "vela/fv/srf.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/mapped.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

// ------------------------------------------------------------- helpers
namespace {
VELA_HD inline void setCmpt(scalar& v, int, scalar x) { v = x; }
VELA_HD inline void setCmpt(Vec3& v, int d, scalar x) { (d == 0 ? v.x : (d == 1 ? v.y : v.z)) = x; }
VELA_HD inline void setCmpt(Tensor& v, int d, scalar x) { v[d] = x; }
VELA_HD inline void setCmpt(SymmTensor& v, int d, scalar x) { v[d] = x; }
VELA_HD inline void setCmpt(SymmTensorGrad& v, int d, scalar x) { FieldTraits<SymmTensorGrad>::setCmpt(v, d, x); }
}  // namespace

template <class T>
std::vector<T> readPatchValues(const io::Dictionary& dict, const std::string& key, label n) {
    constexpr int nc = FieldTraits<T>::nComponents;
    const io::TokenList& all = dict.lookupStream(key);
    // "constant <value>": a PatchFunction1's uniform ConstantField, as
    // OpenFOAM writes it back (read like a plain value).
    const bool constant = all.size() > 1 && all.front().isWord("constant");
    const io::TokenList toks = constant ? io::TokenList(all.begin() + 1, all.end()) : all;
    std::vector<double> d;
    if (!toks.empty() && (toks.front().isNumber() || toks.front().isPunct('('))) {
        // Plain value without "uniform".
        io::TokenStream ts(toks, dict.path() + "/" + key);
        if constexpr (nc == 1) {
            double x = 0;
            io::readValue(ts, x);
            d.push_back(x);
        } else if constexpr (nc == 3) {
            Vec3 v;
            io::readValue(ts, v);
            d = {v.x, v.y, v.z};
        } else {
            ts.error("expected 'uniform' or 'nonuniform'");
        }
        ts.expectEnd();
    } else {
        d = io::readPatchEntry(dict, key, nc, static_cast<std::size_t>(n));
    }
    std::vector<T> out(d.size() / nc);
    for (std::size_t i = 0; i < out.size(); ++i) {
        T v = FieldTraits<T>::uniform(0);
        for (int c = 0; c < nc; ++c) setCmpt(v, c, static_cast<scalar>(d[i * nc + c]));
        out[i] = v;
    }
    // A uniform entry read through readPatchEntry is expanded; keep one value.
    bool same = out.size() > 1;
    for (std::size_t i = 1; same && i < out.size(); ++i) {
        for (int c = 0; c < nc; ++c) same = same && FieldTraits<T>::cmpt(out[i], c) == FieldTraits<T>::cmpt(out[0], c);
    }
    if (same) out.resize(1);
    return out;
}

namespace {

const std::string& patchName(const FvContext& ctx, label patchi) { return ctx.patches()[patchi].name; }

const io::Dictionary* needDict(const FvContext& ctx, label patchi, const std::shared_ptr<const io::Dictionary>& d,
                               const std::string& type) {
    if (!d) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs its dictionary entries");
    return d.get();
}

VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar absS(scalar a) { return a < 0 ? -a : a; }

template <class T>
void toDevice(Array<T>& dst, const std::vector<T>& v, label n) {
    if (v.size() == 1)
        fillArray(dst, n, v[0]);
    else
        dst.assign(v);
}

std::string word(const io::Dictionary& d, const char* key, const char* deflt) {
    return d.found(key) ? d.get<std::string>(key) : std::string(deflt);
}

// --- kernels (free functions: nvcc forbids device lambdas in constructors
// and non-public member functions) -------------------------------------------
// OpenFOAM totalPressure: kinematic p0 - 0.5|U|^2, with density p0 -
// 0.5 rho |U|^2, or with psi p0/(1 + 0.5 psi |U|^2) (gamma 1) and
// p0/(1 + 0.5 psi (gamma-1)/gamma |U|^2)^(gamma/(gamma-1)); |U|^2 only where
// the flux enters.
void totalPressureKernel(label n, const scalar* p0, const scalar* phi, const Vec3* Ub, const scalar* rho,
                         const scalar* psi, scalar gamma, scalar* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar U2 = phi[i] < 0 ? magSqr(Ub[i]) : scalar(0);
            if (psi) {
                if (gamma > 1) {
                    const scalar gM1ByG = (gamma - 1) / gamma;
                    rv[i] = p0[i] / std::pow(1 + scalar(0.5) * psi[i] * gM1ByG * U2, 1 / gM1ByG);
                } else {
                    rv[i] = p0[i] / (1 + scalar(0.5) * psi[i] * U2);
                }
            } else {
                rv[i] = p0[i] - scalar(0.5) * (rho ? rho[i] : scalar(1)) * U2;
            }
        });
}

void inflowIndicatorKernel(label n, const scalar* phi, scalar* w) {
    parallel_for(n, VELA_LAMBDA(label i) { w[i] = phi[i] < 0 ? scalar(1) : scalar(0); });
}

void tangentialKernel(const FvMeshView m, label start, label n, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            rv[i] = rv[i] - nf * dot(nf, rv[i]);
        });
}

void uniformNormalKernel(const FvMeshView m, label start, label n, scalar Un, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            rv[i] = m.Sf[f] * (Un / m.magSf[f]);
        });
}

// totalFlowRateAdvectiveDiffusive coefficients (WithAlphat false: laminar,
// alphat unused).
template <bool WithAlphat>
void totalFlowRateKernel(const FvMeshView m, label start, label n, const scalar* phip, const scalar* alpha,
                         const scalar* alphat, scalar fraction, scalar* rv, scalar* rg, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            // Plain conditional (not if constexpr): nvcc refuses a first
            // capture inside a constexpr-if of an extended device lambda.
            const scalar aEff = WithAlphat ? alpha[i] + alphat[i] : alpha[i];
            const scalar ph = phip[i] < 0 ? -phip[i] : phip[i];
            const scalar small = scalar(1e-15);
            rv[i] = fraction;
            rg[i] = 0;
            vf[i] = scalar(1) / (scalar(1) + aEff * m.deltaCoeffs[f] * m.magSf[f] / (ph > small ? ph : small));
        });
}

// mappedFlowRate: U = nf*(-phi/magSf), divided by the face density for a
// mass flux (Mass).
template <bool Mass>
void mappedFlowRateKernel(const FvMeshView m, label start, label n, const scalar* phiNbr, const scalar* rho, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 v = nf * (-phiNbr[i] / m.magSf[f]);
            rv[i] = Mass ? v / rho[i] : v;
        });
}

void normalScaledKernel(const FvMeshView m, label start, label n, const scalar* val, scalar factor, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            rv[i] = m.Sf[f] * (factor * val[i] / m.magSf[f]);
        });
}

// v1912 calcTangentialVelocity: t = (-omega) x (Cf - a (a.Cf)), a = omega/|omega|.
void rotatingTangentialKernel(const FvMeshView m, label start, label n, Vec3 om, Vec3* rv) {
    const scalar mo = mag(om);
    const Vec3 a = om / mo;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 c = m.Cf[f];
            const Vec3 r = c - a * dot(a, c);
            rv[i] = cross(-om, r);
        });
}
// U + omega x (Cf - a (a.Cf)) (rotatingTotalPressure).
void rotatingVelocityKernel(const FvMeshView m, label start, label n, Vec3 om, const Vec3* U, Vec3* out) {
    const scalar mo = mag(om);
    const Vec3 a = om / mo;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 c = m.Cf[f];
            const Vec3 r = c - a * dot(a, c);
            out[i] = U[i] + cross(om, r);
        });
}

// Sum over the patch of rho*|Sf| (rho per face, or the constant rho0 when
// rhof is null), over all processors.
scalar rhoAreaSum(const FvMeshView m, label start, label n, const scalar* rhof, scalar rho0) {
    const scalar local =
        n == 0 ? scalar(0)
               : parallel_sum<scalar>(n, VELA_LAMBDA(label i) { return (rhof ? rhof[i] : rho0) * m.magSf[start + i]; });
    return parallel::sum(local);
}

void extrapolatedProfile(const FvMeshView m, label start, label n, const Vec3* Ui, scalar flowRate, const scalar* rhof,
                         scalar rho0, scalar rhoArea, Vec3* rv) {
    // Normal component of the adjacent cell velocity, without reverse flow,
    // weighted by the face density for a mass flow rate. Decomposed runs:
    // every processor takes part in the sum, also those without faces of
    // this patch.
    const scalar local = n == 0 ? scalar(0)
                                : parallel_sum<scalar>(
                                      n, VELA_LAMBDA(label i) {
                                          const label f = start + i;
                                          const scalar un = dot(m.Sf[f], Ui[m.owner[f]]) / m.magSf[f];
                                          return (rhof ? rhof[i] : rho0) * m.magSf[f] * minS(un, scalar(0));
                                      });
    const scalar estimated = -parallel::sum(local);
    if (n == 0) return;
    const bool scale = flowRate != 0 && estimated / flowRate > scalar(0.5);
    const scalar a = scale ? absS(flowRate) / absS(estimated) : scalar(1);
    const scalar b = scale ? scalar(0) : -(flowRate - estimated) / rhoArea;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 u = Ui[m.owner[f]];
            const scalar un = dot(nf, u);
            const Vec3 ut = u - nf * un;
            rv[i] = ut + nf * (a * minS(un, scalar(0)) + b);
        });
}

// flowRateOutletVelocity's profile (OpenFOAM updateValues):
// Up = Ui - (n.Ui) n + nUp n with nUp = max(n.Ui, 0) scaled by
// |Q|/|estimated| when estimated/Q > 0.5, else shifted by
// (Q - estimated)/area. A mass flow rate weights both sums by the density
// (rhof: the face values of the density field, else the constant rho0; area
// is then sum(rho |Sf|)). Decomposed runs: every processor takes part in the
// sums, also those without faces of this patch.
void outletProfile(const FvMeshView m, label start, label n, const Vec3* Ui, scalar flowRate, scalar area, Vec3* rv,
                   bool mass = false, const scalar* rhof = nullptr, scalar rho0 = 1) {
    const scalar local = n == 0 ? scalar(0)
                         : mass ? parallel_sum<scalar>(
                                      n,
                                      VELA_LAMBDA(label i) {
                                          const label f = start + i;
                                          const Vec3 nf = m.Sf[f] / m.magSf[f];
                                          const scalar r = rhof ? rhof[i] : rho0;
                                          return r * (m.magSf[f] * maxS(dot(nf, Ui[m.owner[f]]), scalar(0)));
                                      })
                                : parallel_sum<scalar>(
                                      n, VELA_LAMBDA(label i) {
                                          const label f = start + i;
                                          const Vec3 nf = m.Sf[f] / m.magSf[f];
                                          return m.magSf[f] * maxS(dot(nf, Ui[m.owner[f]]), scalar(0));
                                      });
    const scalar estimated = parallel::sum(local);
    if (n == 0) return;
    // estimated/flowRate as IEEE (flowRate 0: +inf when estimated > 0).
    const bool scale = flowRate != 0 ? estimated / flowRate > scalar(0.5) : estimated > 0;
    const scalar a = scale ? absS(flowRate) / absS(estimated) : scalar(1);
    const scalar b = scale ? scalar(0) : (flowRate - estimated) / area;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 u = Ui[m.owner[f]];
            const scalar un = dot(nf, u);
            const Vec3 ut = u - un * nf;
            const scalar nUp = maxS(un, scalar(0));
            rv[i] = ut + (scale ? nUp * a : nUp + b) * nf;
        });
}

template <class T>
void cellValuesKernel(const FvMeshView m, label start, label n, const T* internal, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = internal[m.owner[start + i]]; });
}

template <class T>
void affineKernel(label n, scalar a, const T& b, T* v) {
    parallel_for(n, VELA_LAMBDA(label i) { v[i] = a * v[i] + b; });
}

void turbulentInletKernel(label n, int model, scalar coeff, scalar Cmu, const scalar* src, const Vec3* Usrc,
                          scalar* rv) {
    const scalar Cmu75 = std::pow(Cmu, scalar(0.75)), Cmu25 = std::pow(Cmu, scalar(0.25));
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (model == 0) {
                rv[i] = scalar(1.5) * coeff * coeff * magSqr(Usrc[i]);
            } else {
                const scalar k = maxS(src[i], scalar(0));
                rv[i] = model == 1 ? Cmu75 * k * std::sqrt(k) / coeff : std::sqrt(k) / (Cmu25 * coeff);
            }
        });
}

// Up: face values of U on the patch; their direction sets the blend.
void freestreamFractionKernel(const FvMeshView m, label start, label n, const Vec3* Up, scalar sign, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 u = Up[i];
            const scalar mu = mag(u);
            const scalar c = mu > 0 ? dot(u, m.Sf[f]) / (mu * m.magSf[f]) : scalar(0);
            vf[i] = scalar(0.5) + sign * scalar(0.5) * c;
        });
}

// --- movingWallSlipVelocity (directionMixed, valueFraction n n) -------------
// value = n (n.refValue) + (I - n n).iF; implicit diagonal sqrt(|n_i n_i|).
VELA_HD inline Vec3 mwsDiag(const Vec3& nf) { return {absS(nf.x), absS(nf.y), absS(nf.z)}; }
VELA_HD inline Vec3 mwsValue(const Vec3& nf, const Vec3& rv, const Vec3& iF) {
    return nf * dot(nf, rv) + iF - nf * dot(nf, iF);
}
// refValue = n n . value (the constructor's).
void normalPartKernel(const FvMeshView m, label start, label n, Vec3* v) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 nf = m.Sf[start + i] / m.magSf[start + i];
            v[i] = nf * dot(nf, v[i]);
        });
}

// --- pressureInletOutletVelocity (directionMixed) --------------------------
// valueFraction = w (I - n n). Explicit/implicit split as OpenFOAM's
// directionMixed: implicit diagonal sqrt(|valueFraction_ii|).
VELA_HD inline Vec3 pioDiag(scalar w, const Vec3& nf) {
    return {std::sqrt(absS(w * (1 - nf.x * nf.x))), std::sqrt(absS(w * (1 - nf.y * nf.y))),
            std::sqrt(absS(w * (1 - nf.z * nf.z)))};
}
VELA_HD inline Vec3 pioValue(scalar w, const Vec3& nf, const Vec3& rv, const Vec3& iF) {
    // valueFraction . refValue + (I - valueFraction) . iF  (refGrad = 0)
    const Vec3 vfRef = (rv - nf * dot(nf, rv)) * w;
    const Vec3 vfIF = (iF - nf * dot(nf, iF)) * w;
    return vfRef + iF - vfIF;
}

}  // namespace

// -------------------------------------------------------- totalPressure
namespace {
PatchFieldSpec<scalar> totalPressureSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s, bool uniform) {
    const std::string t = uniform ? "uniformTotalPressure" : "totalPressure";
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, t);
    if (!d.found("p0")) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs p0");
    // rho, psi and gamma are read by the condition itself. Without a value
    // entry the condition starts at p0 (at the start time when uniform).
    if (s.value.empty()) {
        s.value = uniform ? std::vector<scalar>{Function1<scalar>::New("p0", d)->value(ctx.registry().time())}
                          : readPatchValues<scalar>(d, "p0", ctx.patches()[patchi].size);
    }
    return s;
}
}  // namespace

TotalPressurePatchField::TotalPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec,
                                                 bool uniform, const char* typeName, bool rotating)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, totalPressureSpec(ctx, patchi, spec, uniform),
                              typeName  ? typeName
                              : uniform ? "uniformTotalPressure"
                                        : "totalPressure") {
    if (uniform) {
        // uniformTotalPressure: p0 is a Function1 of time.
        p0Fn_ = Function1<scalar>::New("p0", *spec.dict);
        fillArray(p0_, size_, p0Fn_->value(ctx.registry().time()));
    } else {
        toDevice(p0_, readPatchValues<scalar>(*spec.dict, "p0", size_), size_);
    }
    UName_ = word(*spec.dict, "U", "U");
    phiName_ = word(*spec.dict, "phi", "phi");
    rhoName_ = word(*spec.dict, "rho", "rho");
    psiName_ = word(*spec.dict, "psi", "none");
    // gamma is needed with psi only; OpenFOAM writes it (1) in any case.
    gamma_ = psiName_ != "none" ? static_cast<scalar>(spec.dict->get<double>("gamma"))
                                : static_cast<scalar>(spec.dict->getOrDefault<double>("gamma", 1));
    if (rotating) omega_ = Function1<Vec3>::New("omega", *spec.dict);
}

void TotalPressurePatchField::useDensity() { density_ = true; }

namespace {
// OpenFOAM 13 totalPressure family: with a pressureInletOutletVelocity U
// that has a tangentialVelocity, inflow faces also add 0.5 |tv(t)|^2
// (times the density for a pressure in Pa).
void addTangentialK(label n, const scalar* phi, const scalar* rho, scalar k2, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar in = phi[i] < 0 ? scalar(1) : scalar(0);
            out[i] += (rho ? rho[i] : scalar(1)) * ((scalar(0.5) * in) * k2);
        });
}

const Function1<Vec3>* piovTangential(const FvContext& ctx, label patchi, const std::string& UName) {
    if (!io::foundationDialect()) return nullptr;
    const VolField<Vec3>* U = ctx.registry().vectorField(UName);
    if (!U) return nullptr;
    const auto* piov = dynamic_cast<const PressureInletOutletVelocityPatchField*>(&U->patchField(patchi));
    return piov ? piov->tangentialFunction() : nullptr;
}

}  // namespace

void TotalPressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    if (p0Fn_) fillArray(p0_, size_, p0Fn_->value(ctx_.registry().time()));
    // A pressure in Pa (compressible solvers, which register the density):
    // the density or psi forms; a kinematic pressure: p0 - 0.5|U|^2.
    const bool dimPressure = density_ || ctx_.registry().scalarField(rhoName_) != nullptr ||
                             (psiName_ != "none" && ctx_.registry().scalarField(psiName_) != nullptr);
    const scalar* psi = dimPressure && psiName_ != "none" ? patchValues(psiName_) : nullptr;
    const scalar* rho = dimPressure && !psi ? patchValues(rhoName_) : nullptr;
    const Vec3* Up = patchVectorValues(UName_);
    if (omega_) {
        if (Urot_.size() != size_) Urot_ = Array<Vec3>(size_);
        rotatingVelocityKernel(ctx_.mesh().view(), start_, size_, omega_->value(ctx_.registry().time()), Up,
                               Urot_.data());
        Up = Urot_.data();
    }
    totalPressureKernel(size_, p0_.data(), patchFlux(args, phiName_), Up, rho, psi, gamma_, refValue().data());
    if (const Function1<Vec3>* tv = piovTangential(ctx_, patchi_, UName_)) {
        if (psi)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": totalPressure with psi and a tangentialVelocity is not implemented yet");
        addTangentialK(size_, patchFlux(args, phiName_), rho, magSqr(tv->value(ctx_.registry().time())),
                       refValue().data());
    }
}

// ---------------------------------------------------------- fanPressure
namespace {
// interpolationTable file with the openFoam reader: ((x y) ...), an
// optional FoamFile header and list size.
std::vector<std::pair<double, double>> readTableFile(const std::string& file, const std::string& where) {
    std::ifstream in(file);
    if (!in) throw std::runtime_error(where + ": cannot read the table file " + file);
    std::stringstream ss;
    ss << in.rdbuf();
    const io::TokenList ts = io::tokenize(ss.str(), file);
    using TT = io::Token::Type;
    std::size_t i = 0;
    // Skip a FoamFile header dictionary.
    if (i < ts.size() && ts[i].type == TT::Word && ts[i].text == "FoamFile") {
        int depth = 0;
        for (++i; i < ts.size(); ++i) {
            if (ts[i].type == TT::Punctuation && ts[i].punct == '{') ++depth;
            if (ts[i].type == TT::Punctuation && ts[i].punct == '}' && --depth == 0) {
                ++i;
                break;
            }
        }
    }
    const auto bad = [&](const std::string& what) {
        return std::runtime_error(file + ": " + what + " (expected ( (x y) ... ))");
    };
    const auto punct = [&](char c) { return i < ts.size() && ts[i].type == TT::Punctuation && ts[i].punct == c; };
    const auto number = [&]() {
        if (i >= ts.size() || (ts[i].type != TT::Scalar && ts[i].type != TT::Label)) throw bad("expected a number");
        const double v = ts[i].type == TT::Scalar ? ts[i].scalarValue : static_cast<double>(ts[i].labelValue);
        ++i;
        return v;
    };
    if (i < ts.size() && ts[i].type == TT::Label) ++i;
    if (!punct('(')) throw bad("missing (");
    ++i;
    std::vector<std::pair<double, double>> rows;
    while (!punct(')')) {
        if (!punct('(')) throw bad("missing (");
        ++i;
        const double x = number();
        const double y = number();
        if (!punct(')')) throw bad("expected ) after (x y)");
        ++i;
        rows.emplace_back(x, y);
    }
    if (rows.empty()) throw bad("empty table");
    return rows;
}

// OpenFOAM interpolationTable::interpolateValue (clamp or warn outside).
double interpolateTable(const std::vector<std::pair<double, double>>& list, double v) {
    const std::size_t n = list.size();
    if (n <= 1) return list.front().second;
    if (v <= list.front().first) return list.front().second;
    if (v >= list.back().first) return list.back().second;
    std::size_t hi = 1;
    while (hi < n && v > list[hi].first) ++hi;
    const std::size_t lo = hi - 1;
    if (v == list[hi].first) return list[hi].second;
    return list[lo].second +
           (list[hi].second - list[lo].second) * (v - list[lo].first) / (list[hi].first - list[lo].first);
}
}  // namespace

FanPressurePatchField::FanPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec)
    : TotalPressurePatchField(ctx, patchi, spec, false, "fanPressure") {
    const io::Dictionary& d = *spec.dict;
    const std::string where = "patch " + patchName(ctx, patchi) + " (fanPressure)";
    p0File_.resize(static_cast<std::size_t>(size_));
    {
        const std::vector<scalar> p0 = readPatchValues<scalar>(d, "p0", size_);
        for (std::size_t i = 0; i < p0File_.size(); ++i)
            p0File_[i] = static_cast<double>(p0.size() == 1 ? p0[0] : p0[i]);
    }
    // v2412 also takes the curve as a Function1 `fanCurve` when there is no
    // `file`; the v1912 file/readerType/outOfBounds form is read below.
    if (!d.found("file") && d.found("fanCurve")) {
        const Function1ArgumentUnit si(1);  // (of the flow rate)
        fanCurve_ = Function1<scalar>::New("fanCurve", d);
    }
    const std::string reader = d.getOrDefault<std::string>("readerType", "openFoam");
    if (reader != "openFoam") io::refuse("fanPressure", where + ": readerType " + reader + " (openFoam is supported)");
    if (d.found("hasHeaderLine")) d.lookupStream("hasHeaderLine");  // csv reader only
    const std::string ob = d.getOrDefault<std::string>("outOfBounds", "clamp");
    if (ob != "clamp" && ob != "warn")
        io::refuse("fanPressure", where + ": outOfBounds " + ob + " (clamp and warn are supported)");
    std::string file = fanCurve_ ? std::string() : d.get<std::string>("file");
    const std::string caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
    bool expanded = false;
    for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
        const std::size_t at = file.find(var);
        if (at != std::string::npos) {
            file.replace(at, std::strlen(var), caseDir);
            expanded = true;
        }
    }
    for (const char* var : {"<constant>", "<system>"}) {
        const std::size_t at = file.find(var);
        if (at != std::string::npos) {
            file.replace(at, std::strlen(var), caseDir + "/" + std::string(var + 1, std::strlen(var) - 2));
            expanded = true;
        }
    }
    if (!expanded && !file.empty() && file[0] != '/') file = caseDir + "/" + file;
    if (!fanCurve_) curve_ = readTableFile(file, where);
    const std::string dir = d.get<std::string>("direction");
    if (dir != "in" && dir != "out") throw std::runtime_error(where + ": direction " + dir + " (in or out)");
    dir_ = dir == "in" ? -1 : 1;
    nonDimensional_ = d.getOrDefault<bool>("nonDimensional", false);
    if (nonDimensional_) {
        rpm_ = d.get<double>("rpm");
        dm_ = d.get<double>("dm");
    }
}

void FanPressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const double pi = 3.14159265358979323846;
    std::vector<scalar> phi(static_cast<std::size_t>(size_));
    mem::copyBackendToHost(phi.data(), patchFlux(args, phiName()), sizeof(scalar) * phi.size());
    double q = 0;
    if (ctx_.registry().massFlux(phiName())) {
        std::vector<scalar> rho(phi.size());
        mem::copyBackendToHost(rho.data(), patchValues(rhoName()), sizeof(scalar) * rho.size());
        for (std::size_t i = 0; i < phi.size(); ++i) q += phi[i] / rho[i];
    } else {
        for (scalar f : phi) q += f;
    }
    double flowRate = dir_ * q;
    if (nonDimensional_) flowRate = 120.0 * flowRate / (pi * pi * pi) / (dm_ * dm_ * dm_) / rpm_;
    double pdFan = fanCurve_ ? static_cast<double>(fanCurve_->value(std::max(flowRate, 0.0)))
                             : interpolateTable(curve_, std::max(flowRate, 0.0));
    if (nonDimensional_) pdFan = pdFan * (pi * pi * pi * pi) * (dm_ * rpm_) * (dm_ * rpm_) / 1800;
    std::vector<scalar> p0(p0File_.size());
    for (std::size_t i = 0; i < p0.size(); ++i) p0[i] = static_cast<scalar>(p0File_[i] - dir_ * pdFan);
    p0Ref().assign(p0);
    TotalPressurePatchField::updateCoeffs(args);
}

// ------------------------------------------- prghTotalHydrostaticPressure
namespace {
void prghTotalHydrostaticKernel(label n, const scalar* ph, const scalar* rho, const scalar* phi, const Vec3* U,
                                scalar* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar inflow = scalar(1) - (phi[i] >= 0 ? scalar(1) : scalar(0));
            rv[i] = ph[i] - scalar(0.5) * rho[i] * inflow * magSqr(U[i]);
        });
}
}  // namespace

PrghTotalHydrostaticPressurePatchField::PrghTotalHydrostaticPressurePatchField(const FvContext& ctx, label patchi,
                                                                               const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, spec, "prghTotalHydrostaticPressure") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "prghTotalHydrostaticPressure");
    UName_ = word(d, "U", "U");
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "rho");
    phRghName_ = word(d, "ph_rgh", "ph_rgh");
    if (d.found("p0")) d.findEntry("p0")->markUsed();  // read by v1912's parent class, unused
}

void PrghTotalHydrostaticPressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    if (!ctx_.registry().scalarField(phRghName_))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": prghTotalHydrostaticPressure needs the field " + phRghName_ +
                                 " (fireFoam's PIMPLE hydrostaticInitialization)");
    prghTotalHydrostaticKernel(size_, patchValues(phRghName_), patchValues(rhoName_), patchFlux(args, phiName_),
                               patchVectorValues(UName_), refValue().data());
}

// --------------------------------------------------------- prghPressure
namespace {
PatchFieldSpec<scalar> prghPressureSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s, bool total,
                                        bool entrainment) {
    const char* type = entrainment ? "prghEntrainmentPressure" : total ? "prghTotalPressure" : "prghPressure";
    const char* key = total ? "p0" : "p";
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, type);
    if (!d.found(key)) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs " + key);
    // Without a value entry the condition starts at p (p0).
    if (s.value.empty()) s.value = readPatchValues<scalar>(d, key, ctx.patches()[patchi].size);
    return s;
}

void prghPressureKernel(const FvMeshView m, label start, label n, const scalar* p, const scalar* rho, Vec3 g,
                        scalar ghRef, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = p[i] - rho[i] * (dot(g, m.Cf[start + i]) - ghRef); });
}

void prghTotalPressureKernel(const FvMeshView m, label start, label n, const scalar* p0, const scalar* rho,
                             const scalar* phi, const Vec3* U, Vec3 g, scalar ghRef, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar in = scalar(1) - (phi[i] >= 0 ? scalar(1) : scalar(0));
            out[i] =
                (p0[i] - ((scalar(0.5) * rho[i]) * in) * magSqr(U[i])) - rho[i] * (dot(g, m.Cf[start + i]) - ghRef);
        });
}

// OpenFOAM 13 entrainmentPressure under PrghPressure: p0 + rho K with
// K = 0.5 negPart(Un) |Un|, then - rho (g.Cf - ghRef).
void prghEntrainmentPressureKernel(const FvMeshView m, label start, label n, const scalar* p0, const scalar* rho,
                                   const scalar* phi, Vec3 g, scalar ghRef, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar un = phi[i] / m.magSf[start + i];
            const scalar k = scalar(0.5) * (un < 0 ? un : scalar(0)) * (un < 0 ? -un : un);
            const scalar pd = p0[i] + rho[i] * k;
            out[i] = pd - rho[i] * (dot(g, m.Cf[start + i]) - ghRef);
        });
}
}  // namespace

PrghPressurePatchField::PrghPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec,
                                               bool total, bool entrainment)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue,
                              prghPressureSpec(ctx, patchi, spec, total || entrainment, entrainment),
                              entrainment ? "prghEntrainmentPressure"
                              : total     ? "prghTotalPressure"
                                          : "prghPressure"),
      total_(total),
      entrainment_(entrainment) {
    toDevice(p_, readPatchValues<scalar>(*spec.dict, total || entrainment ? "p0" : "p", size_), size_);
    // (OpenFOAM 13's prghTotalPressure ignores a "p" entry, as some of its
    // tutorials give one.)
    if (total && io::foundationDialect())
        if (const io::Entry* e = spec.dict->findEntry("p")) e->markUsed();
    rhoName_ = word(*spec.dict, "rho", "rho");
    if (entrainment) {
        phiName_ = word(*spec.dict, "phi", "phi");
        if (spec.dict->found("psi") && word(*spec.dict, "psi", "none") != "none")
            throw std::runtime_error("patch " + patchName(ctx, patchi) +
                                     ": prghEntrainmentPressure with psi (high-speed form) is not implemented yet");
        // (OpenFOAM 13 writes its dynamicPressure parent's gamma too: with
        // psi none it is not read.)
        if (spec.dict->found("gamma")) spec.dict->findEntry("gamma")->markUsed();
    }
    if (total) {
        UName_ = word(*spec.dict, "U", "U");
        phiName_ = word(*spec.dict, "phi", "phi");
        // OpenFOAM 13 writes totalPressure's psi and gamma here (psi none,
        // gamma 1: the incompressible form, which gamma does not enter).
        if (spec.dict->found("psi") && word(*spec.dict, "psi", "none") != "none")
            throw std::runtime_error("patch " + patchName(ctx, patchi) +
                                     ": prghTotalPressure with psi (compressible form) is not implemented yet");
        (void)spec.dict->getOrDefault<scalar>("gamma", 1);
    }
}

void PrghPressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const FieldRegistry& r = ctx_.registry();
    if (!r.hasGravity())
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": " + type() +
                                 " needs a solver with gravity (p_rgh)");
    // Until the solver registers the density the condition keeps its value.
    if (!r.scalarField(rhoName_)) return;
    if (entrainment_) {
        prghEntrainmentPressureKernel(ctx_.mesh().view(), start_, size_, p_.data(), patchValues(rhoName_),
                                      patchFlux(args, phiName_), r.gravity(), static_cast<scalar>(r.ghRef()),
                                      refValue().data());
        return;
    }
    if (total_) {
        prghTotalPressureKernel(ctx_.mesh().view(), start_, size_, p_.data(), patchValues(rhoName_),
                                patchFlux(args, phiName_), patchVectorValues(UName_), r.gravity(),
                                static_cast<scalar>(r.ghRef()), refValue().data());
        if (const Function1<Vec3>* tv = piovTangential(ctx_, patchi_, UName_))
            addTangentialK(size_, patchFlux(args, phiName_), patchValues(rhoName_), magSqr(tv->value(r.time())),
                           refValue().data());
        return;
    }
    prghPressureKernel(ctx_.mesh().view(), start_, size_, p_.data(), patchValues(rhoName_), r.gravity(),
                       static_cast<scalar>(r.ghRef()), refValue().data());
}

// ------------------------------------- prghPermeableAlphaTotalPressure
namespace {
PatchFieldSpec<scalar> permeablePressureSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const char* type = "prghPermeableAlphaTotalPressure";
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, type);
    const label n = ctx.patches()[patchi].size;
    if (!d.found("p")) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs p");
    // The dictionary constructor's coefficients: refValue 1, refGrad 0,
    // valueFraction 0; the value is the file's, else refValue.
    s.refValue.assign(n, scalar(1));
    s.refGradient.assign(n, scalar(0));
    s.valueFraction.assign(n, scalar(0));
    if (s.value.empty()) s.value.assign(n, scalar(1));
    return s;
}

// valueFraction = 1 - pos(alpha - alphaMin) (OpenFOAM pos: x >= 0).
void permeableAlphaFractionKernel(label n, const scalar* alpha, scalar alphaMin, scalar* vf) {
    parallel_for(n, VELA_LAMBDA(label i) { vf[i] = scalar(1) - (alpha[i] - alphaMin >= 0 ? scalar(1) : scalar(0)); });
}
}  // namespace

PrghPermeableAlphaTotalPressurePatchField::PrghPermeableAlphaTotalPressurePatchField(const FvContext& ctx, label patchi,
                                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, permeablePressureSpec(ctx, patchi, spec),
                              "prghPermeableAlphaTotalPressure") {
    const io::Dictionary& d = *spec.dict;
    // p is a PatchFunction1: a field (uniform/nonuniform, as written in
    // the case), or a Function1 of time (v2412 writes the processor files'
    // "uniform 0" as "constant 0").
    const io::Entry* pe = d.findEntry("p");
    const bool field = pe && pe->isStream() && !pe->stream().empty() &&
                       (pe->stream().front().isWord("uniform") || pe->stream().front().isWord("nonuniform"));
    if (field) {
        toDevice(p0_, readPatchValues<scalar>(d, "p", size_), size_);
    } else {
        p0Fn_ = Function1<scalar>::New("p", d);
        fillArray(p0_, size_, p0Fn_->value(ctx.registry().time()));
    }
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "rho");
    UName_ = word(d, "U", "U");
    alphaName_ = word(d, "alpha", "none");
    alphaMin_ = d.getOrDefault<double>("alphaMin", 1.0);
    // (the file's mixed coefficients, which decomposePar writes, are not read)
    for (const char* k : {"refValue", "refGradient", "valueFraction", "source"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
}

void PrghPermeableAlphaTotalPressurePatchField::updateSnGrad() {
    if (size_ == 0) return;
    const FieldRegistry& r = ctx_.registry();
    if (!r.hasGravity())
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": " + type() +
                                 " needs a solver with gravity (p_rgh)");
    if (p0Fn_) fillArray(p0_, size_, p0Fn_->value(r.time()));
    const PatchUpdateArgs none{};
    prghTotalPressureKernel(ctx_.mesh().view(), start_, size_, p0_.data(), patchValues(rhoName_),
                            patchFlux(none, phiName_), patchVectorValues(UName_), r.gravity(),
                            static_cast<scalar>(r.ghRef()), refValue().data());
    if (alphaName_ != "none")
        permeableAlphaFractionKernel(size_, patchValues(alphaName_), static_cast<scalar>(alphaMin_),
                                     valueFraction().data());
}

// ------------------------------ permeableAlphaPressureInletOutletVelocity
namespace {
PatchFieldSpec<Vec3> permeableVelocitySpec(const FvContext& ctx, label patchi, PatchFieldSpec<Vec3> s) {
    const char* type = "permeableAlphaPressureInletOutletVelocity";
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, type);
    const label n = ctx.patches()[patchi].size;
    if (s.value.empty() && n > 0 && !d.found("value"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs value");
    s.refValue.assign(n, Vec3{0, 0, 0});
    s.refGradient.assign(n, Vec3{0, 0, 0});
    s.valueFraction.assign(n, scalar(1));
    return s;
}
}  // namespace

PermeableAlphaPressureInletOutletVelocityPatchField::PermeableAlphaPressureInletOutletVelocityPatchField(
    const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::mixed, permeableVelocitySpec(ctx, patchi, spec),
                            "permeableAlphaPressureInletOutletVelocity") {
    const io::Dictionary& d = *spec.dict;
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "rho");
    alphaName_ = word(d, "alpha", "none");
    alphaMin_ = d.getOrDefault<double>("alphaMin", 1.0);
    // (the file's mixed coefficients, which decomposePar writes, are not read)
    for (const char* k : {"refValue", "refGradient", "valueFraction", "source"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
}

void PermeableAlphaPressureInletOutletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const FieldRegistry& r = ctx_.registry();
    if (!args.phiBoundary && !r.surfaceScalar(phiName_)) return;  // no flux yet: keeps its coefficients
    const bool mass = r.massFlux(phiName_);
    const scalar* rho = mass ? patchValues(rhoName_) : nullptr;
    const scalar* alpha = alphaName_ != "none" ? patchValues(alphaName_) : nullptr;
    const scalar* phi = patchFlux(args, phiName_);
    const FvMeshView m = ctx_.mesh().view();
    const label s0 = start_;
    const scalar aMin = static_cast<scalar>(alphaMin_);
    Vec3* rv = refValue().data();
    scalar* vf = valueFraction().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = s0 + i;
            const Vec3 n = m.Sf[f] / m.magSf[f];
            const scalar un = rho ? phi[i] / (rho[i] * m.magSf[f]) : phi[i] / m.magSf[f];
            Vec3 ref = un * n;
            scalar w = phi[i] < 0 ? scalar(1) : scalar(0);
            if (alpha) {
                const scalar cut = alpha[i] - aMin >= 0 ? scalar(1) : scalar(0);
                w = cut > w ? cut : w;
                if (w == scalar(1)) ref = Vec3{0, 0, 0};
            }
            rv[i] = ref;
            vf[i] = w;
        });
}

void PermeableAlphaPressureInletOutletVelocityPatchField::assign(const Vec3* values, Vec3* boundary) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_, b0 = bstart_;
    const scalar* vf = valueFraction().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 n = m.Sf[f] / m.magSf[f];
            const Vec3 a = values[b0 + i];
            const Vec3 b = n * dot(n, a);
            // lerp(a, b, t) = (1 - t) a + t b (OpenFOAM's MathFunctions lerp).
            boundary[b0 + i] = (scalar(1) - vf[i]) * a + vf[i] * b;
        });
}

// --------------------------------------------------------- copiedFixedValue
namespace {
PatchFieldSpec<scalar> needValueSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s, const char* type) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, type);
    if (s.value.empty() && ctx.patches()[patchi].size > 0) {
        if (!d.found("value"))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs value");
        s.value = readPatchValues<scalar>(d, "value", ctx.patches()[patchi].size);
    }
    return s;
}

// OpenFOAM 13 dynamicPressure: without a value the patch starts at p0.
PatchFieldSpec<scalar> valueOrP0Spec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s, const char* type) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, type);
    if (s.value.empty() && ctx.patches()[patchi].size > 0 && !d.found("value") && d.found("p0"))
        s.value = readPatchValues<scalar>(d, "p0", ctx.patches()[patchi].size);
    return needValueSpec(ctx, patchi, std::move(s), type);
}
}  // namespace

EntrainmentPressurePatchField::EntrainmentPressurePatchField(const FvContext& ctx, label patchi,
                                                             const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, valueOrP0Spec(ctx, patchi, spec, "entrainmentPressure"),
                              "entrainmentPressure") {
    const io::Dictionary& d = *spec.dict;
    toDevice(p0_, readPatchValues<scalar>(d, "p0", size_), size_);
    rhoName_ = word(d, "rho", "rho");
    phiName_ = word(d, "phi", "phi");
    if (d.found("psi") && word(d, "psi", "none") != "none")
        throw std::runtime_error("patch " + patchName(ctx, patchi) +
                                 ": entrainmentPressure with psi (high-speed form) is not implemented yet");
    if (const io::Entry* e = d.findEntry("gamma")) e->markUsed();
}

void EntrainmentPressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const FieldRegistry& r = ctx_.registry();
    const bool mass = r.massFlux(phiName_);
    const scalar* rho = r.scalarField(rhoName_) ? patchValues(rhoName_) : nullptr;
    if (mass && !rho) return;  // keeps its value until the density is registered
    const scalar* phi = patchFlux(args, phiName_);
    const FvMeshView m = ctx_.mesh().view();
    const label s0 = start_;
    const scalar* p0 = p0_.data();
    scalar* out = refValue().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            scalar un = phi[i] / m.magSf[s0 + i];
            if (mass) un /= rho[i];
            const scalar k = scalar(0.5) * (un < 0 ? un : scalar(0)) * (un < 0 ? -un : un);
            out[i] = p0[i] + (rho ? rho[i] : scalar(1)) * k;
        });
}

CopiedFixedValuePatchField::CopiedFixedValuePatchField(const FvContext& ctx, label patchi,
                                                       const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, needValueSpec(ctx, patchi, spec, "copiedFixedValue"),
                              "copiedFixedValue") {
    if (!spec.dict->found("sourceFieldName"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": copiedFixedValue needs sourceFieldName");
    source_ = spec.dict->get<std::string>("sourceFieldName");
}

void CopiedFixedValuePatchField::updateCoeffs(const PatchUpdateArgs& /*args*/) {
    if (size_ == 0) return;
    const scalar* src = patchValues(source_);
    scalar* dst = refValue().data();
    parallel_for(size_, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

// ------------------------------------------------- fixedMultiPhaseHeatFlux
FixedMultiPhaseHeatFluxPatchField::FixedMultiPhaseHeatFluxPatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue,
                              needValueSpec(ctx, patchi, spec, "fixedMultiPhaseHeatFlux"), "fixedMultiPhaseHeatFlux") {
    const io::Dictionary& d = *spec.dict;
    if (!d.found("q"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": fixedMultiPhaseHeatFlux needs q");
    toDevice(q_, readPatchValues<scalar>(d, "q", size_), size_);
    relax_ = static_cast<scalar>(d.getOrDefault<double>("relax", 1.0));
    Tmin_ = static_cast<scalar>(d.getOrDefault<double>("Tmin", 273.0));
}

void FixedMultiPhaseHeatFluxPatchField::updateCoeffs(const PatchUpdateArgs& /*args*/) {
    if (!update)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": fixedMultiPhaseHeatFlux needs a multiphase Euler solver "
                                 "(reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam)");
    if (size_ == 0) return;
    update(*this);
}

// ---------------------------------------------------------- totalTemperature
namespace {
PatchFieldSpec<scalar> totalTemperatureSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "totalTemperature");
    if (!d.found("T0")) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": totalTemperature needs T0");
    if (!d.found("gamma"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": totalTemperature needs gamma");
    if (s.value.empty()) s.value = readPatchValues<scalar>(d, "T0", ctx.patches()[patchi].size);
    return s;
}

void totalTemperatureKernel(label n, const scalar* T0, const scalar* phi, const Vec3* U, const scalar* psi,
                            scalar gM1ByG, scalar* T) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar U2 = phi[i] < 0 ? magSqr(U[i]) : scalar(0);
            T[i] = T0[i] / (scalar(1) + scalar(0.5) * psi[i] * gM1ByG * U2);
        });
}
}  // namespace

TotalTemperaturePatchField::TotalTemperaturePatchField(const FvContext& ctx, label patchi,
                                                       const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, totalTemperatureSpec(ctx, patchi, spec),
                              "totalTemperature") {
    const io::Dictionary& d = *spec.dict;
    toDevice(T0_, readPatchValues<scalar>(d, "T0", size_), size_);
    UName_ = word(d, "U", "U");
    phiName_ = word(d, "phi", "phi");
    psiName_ = word(d, "psi", "thermo:psi");
    gamma_ = static_cast<scalar>(d.get<double>("gamma"));
    // Cases often copy totalPressure's rho entry; OpenFOAM ignores it.
    if (const io::Entry* e = d.findEntry("rho")) e->markUsed();
}

void TotalTemperaturePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    totalTemperatureKernel(size_, T0_.data(), patchFlux(args, phiName_), patchVectorValues(UName_),
                           patchValues(psiName_), (gamma_ - 1) / gamma_, refValue().data());
}

// ---------------------------------------------- variableHeightFlowRate
namespace {
PatchFieldSpec<scalar> variableHeightSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    needDict(ctx, patchi, s.dict, s.type.c_str());
    // OpenFOAM's constructor: refValue 0, refGradient 0, valueFraction 0
    // (zero gradient until the first update), value from the file.
    s.refValue = {scalar(0)};
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(0)};
    return s;
}

void variableHeightKernel(const FvMeshView m, label n, label start, const scalar* phi, const scalar* internal,
                          scalar lower, scalar upper, scalar* rv, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (phi[i] < -scalar(1e-15)) {
                const scalar a = internal[m.owner[start + i]];
                rv[i] = a < lower ? scalar(0) : (a > upper ? scalar(1) : a);
                vf[i] = 1;
            } else {
                rv[i] = 0;
                vf[i] = 0;
            }
        });
}
}  // namespace

VariableHeightFlowRatePatchField::VariableHeightFlowRatePatchField(const FvContext& ctx, label patchi,
                                                                   const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, variableHeightSpec(ctx, patchi, spec), spec.type) {
    const io::Dictionary& d = *spec.dict;
    for (const char* key : {"lowerBound", "upperBound"}) {
        if (!d.found(key))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": variableHeightFlowRate needs " + key);
    }
    lower_ = d.get<scalar>("lowerBound");
    upper_ = d.get<scalar>("upperBound");
    fluxName_ = word(d, "phi", "phi");
}

void VariableHeightFlowRatePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 || !args.internal) return;
    if (!args.phiBoundary && !ctx_.registry().surfaceScalar(fluxName_)) return;
    variableHeightKernel(ctx_.mesh().view(), size_, start_, patchFlux(args, fluxName_),
                         static_cast<const scalar*>(args.internal), lower_, upper_, refValue().data(),
                         valueFraction().data());
    markCoeffsSet();
}

// ------------------------------------ interfaceCompression (OpenFOAM 13)
namespace {
PatchFieldSpec<scalar> interfaceCompressionSpec(PatchFieldSpec<scalar> s) {
    // fixedValue; the value is set from the cells on construction.
    s.refValue = s.value.empty() ? std::vector<scalar>{scalar(0)} : s.value;
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(1)};
    return s;
}

void interfaceCompressionKernel(const FvMeshView m, label n, label start, const scalar* internal, scalar* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) { rv[i] = internal[m.owner[start + i]] - scalar(0.5) >= 0 ? scalar(1) : scalar(0); });
}
}  // namespace

InterfaceCompressionPatchField::InterfaceCompressionPatchField(const FvContext& ctx, label patchi,
                                                               const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, interfaceCompressionSpec(spec), spec.type) {}

void InterfaceCompressionPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 || !args.internal) return;
    interfaceCompressionKernel(ctx_.mesh().view(), size_, start_, static_cast<const scalar*>(args.internal),
                               refValue().data());
    markCoeffsSet();
}

// ------------------------------------ outletMappedUniformInletHeatAddition
OutletMappedUniformInletHeatAdditionPatchField::OutletMappedUniformInletHeatAdditionPatchField(
    const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, spec, "outletMappedUniformInletHeatAddition") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "outletMappedUniformInletHeatAddition");
    const std::string outlet = d.get<std::string>("outletPatch");
    outlet_ = ctx.patchIndex(outlet);
    if (outlet_ < 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": unable to find outlet patch " + outlet);
    Q_ = d.get<double>("Q");
    TMin_ = d.getOrDefault<double>("TMin", 0.0);
    TMax_ = d.getOrDefault<double>("TMax", 5000.0);
    phiName_ = word(d, "phi", "phi");
}

void OutletMappedUniformInletHeatAdditionPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    // Host sums over the outlet faces (one small patch per update).
    const Patch& op = ctx_.patches()[outlet_];
    const label ob = op.start - ctx_.nInternalFaces();
    const label n = op.size;
    const SurfaceField<scalar>* phiF = ctx_.registry().surfaceScalar(phiName_);
    if (!phiF)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": flux field '" + phiName_ +
                                 "' is not available");
    if (!args.boundary) throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": no boundary values");
    std::vector<scalar> phiB(static_cast<std::size_t>(n)), Tb(static_cast<std::size_t>(n));
    if (n > 0) {
        mem::copyBackendToHost(phiB.data(), phiF->boundaryData() + ob, sizeof(scalar) * static_cast<std::size_t>(n));
        mem::copyBackendToHost(Tb.data(), static_cast<const scalar*>(args.boundary) + ob,
                               sizeof(scalar) * static_cast<std::size_t>(n));
    }
    scalar sumPhi = 0;
    for (label i = 0; i < n; ++i) sumPhi += phiB[i];
    sumPhi = parallel::sum(sumPhi);
    double value = 0;
    if (sumPhi > 1e-15) {
        scalar sumPhiT = 0, sumCp = 0, count = static_cast<scalar>(n);
        const auto& cpFn = ctx_.registry().boundaryCp();
        if (!cpFn)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": outletMappedUniformInletHeatAddition needs a thermophysical model");
        const std::vector<scalar> Cp = cpFn().toHost();
        for (label i = 0; i < n; ++i) {
            sumPhiT += phiB[i] * Tb[i];
            sumCp += Cp[ob + i];
        }
        sumPhiT = parallel::sum(sumPhiT);
        sumCp = parallel::sum(sumCp);
        count = parallel::sum(count);
        const double average = sumPhiT / sumPhi;
        const double totalPhiCp = sumPhi * (sumCp / count);
        value = std::min(std::max(average + Q_ / totalPhiCp, TMin_), TMax_);
    } else {
        const MeshGeometry& g = ctx_.mesh().hostGeometry();
        scalar sA = 0, sAT = 0;
        for (label i = 0; i < n; ++i) {
            const scalar a = mag(g.faceAreas[static_cast<std::size_t>(op.start + i)]);
            sAT += a * Tb[i];
            sA += a;
        }
        value = parallel::sum(sAT) / parallel::sum(sA);
    }
    fillArray(refValue(), size_, static_cast<scalar>(value));
}

// ------------------------------------------------------- meanInletOutlet
namespace {
PatchFieldSpec<scalar> meanInletOutletSpec(PatchFieldSpec<scalar> s) {
    // With a value entry the face starts at that value (refValue = value);
    // without one it starts from the cells (startFromCells below).
    s.inletValue = s.value.empty() ? std::vector<scalar>(1, scalar(0)) : s.value;
    return s;
}

scalar meanInletOutletSum(const FvMeshView m, label n, label start, const scalar* cells) {
    return parallel_sum<scalar>(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            return m.magSf[f] * (cells ? cells[m.owner[f]] : scalar(1));
        });
}
}  // namespace

MeanInletOutletPatchField::MeanInletOutletPatchField(const FvContext& ctx, label patchi,
                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::inletOutlet, meanInletOutletSpec(spec), "meanInletOutlet") {
    // OpenFOAM evaluates it without a value entry, at read time, before the
    // flux it looks up exists, and stops.
    if (spec.value.empty())
        io::refuse("meanInletOutlet", "patch " + patchName(ctx, patchi) +
                                          ": no value entry (OpenFOAM needs one: it evaluates the condition "
                                          "before the flux exists)");
}

void MeanInletOutletPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (!args.internal) throw std::logic_error("meanInletOutlet: updateCoeffs without the cell values");
    // As OpenFOAM: gSum(magSf psi_P)/gSum(magSf) on the current geometry,
    // clamped to [0, 1].
    const FvMeshView m = ctx_.mesh().view();
    const scalar* cells = static_cast<const scalar*>(args.internal);
    const scalar sum = parallel::sum(size_ > 0 ? meanInletOutletSum(m, size_, start_, cells) : scalar(0));
    const scalar area = parallel::sum(size_ > 0 ? meanInletOutletSum(m, size_, start_, nullptr) : scalar(0));
    if (size_ > 0) fillArray(refValue(), size_, std::min(std::max(sum / area, scalar(0)), scalar(1)));
    MixedPatchField<scalar>::updateCoeffs(args);
}

// ------------------------------------------------------- wallHeatTransfer
namespace {
PatchFieldSpec<scalar> wallHeatTransferSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "wallHeatTransfer");
    // As OpenFOAM's constructor: refValue = Tinf, refGrad 0, valueFraction
    // 0 (so without a value entry the face takes the cell value).
    s.refValue = readPatchValues<scalar>(d, "Tinf", ctx.patches()[patchi].size);
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(0)};
    for (const char* key : {"refValue", "refGradient", "valueFraction"})
        if (const io::Entry* e = d.findEntry(key)) e->markUsed();
    return s;
}

void wallHeatTransferKernel(const FvMeshView m, label n, label start, label bstart, const scalar* kappaEff,
                            const scalar* alphaWall, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            vf[i] = scalar(1) / (scalar(1) + kappaEff[bstart + i] * m.deltaCoeffs[start + i] / alphaWall[i]);
        });
}
}  // namespace

WallHeatTransferPatchField::WallHeatTransferPatchField(const FvContext& ctx, label patchi,
                                                       const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, wallHeatTransferSpec(ctx, patchi, spec), "wallHeatTransfer") {
    valueGiven_ = !spec.value.empty();
    toDevice(alphaWall_, readPatchValues<scalar>(*spec.dict, "alphaWall", size_), size_);
}

void WallHeatTransferPatchField::updateCoeffs(const PatchUpdateArgs&) {
    const auto& fn = ctx_.registry().boundaryKappaEff();
    if (!fn)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": wallHeatTransfer needs a compressible thermophysical model");
    if (size_ == 0) return;
    const Array<scalar> ke = fn();
    wallHeatTransferKernel(ctx_.mesh().view(), size_, start_, bstart_, ke.data(), alphaWall_.data(),
                           valueFraction().data());
}

// ---------------------------------------------- lumpedMassWallTemperature
namespace {

// Q = sum over the faces of kappaEff (refValue - T_P) deltaCoeffs magSf
// (snGrad of the mixed condition with value fraction 1).
scalar lumpedMassHeatKernel(const FvMeshView m, label n, label start, label bstart, const scalar* kappaEff,
                            const scalar* cells, const scalar* refValue) {
    return parallel_sum<scalar>(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            return (kappaEff[bstart + i] * ((refValue[i] - cells[m.owner[f]]) * m.deltaCoeffs[f])) * m.magSf[f];
        });
}

void lumpedMassUpdateKernel(label n, scalar dT, const scalar* Tp, scalar* refValue, scalar* refGrad, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            refValue[i] = Tp[i] + dT;
            refGrad[i] = 0;
            vf[i] = 1;
        });
}

}  // namespace

LumpedMassWallTemperaturePatchField::LumpedMassWallTemperaturePatchField(const FvContext& ctx, label patchi,
                                                                         const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, spec, lumpedMassWallTemperatureType()) {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, lumpedMassWallTemperatureType());
    Cp_ = static_cast<scalar>(d.get<double>("Cp"));
    mass_ = static_cast<scalar>(d.get<double>("mass"));
    const std::string km = d.getOrDefault<std::string>("kappaMethod", "fluidThermo");
    if (km != "fluidThermo")
        io::refuse("lumpedMassWallTemperature", "patch " + patchName(ctx, patchi) + ": kappaMethod " + km +
                                                    " outside multi-region cases (fluidThermo is supported)");
    // Not at the setup: the first update is in the first time step.
    timeIndex_ = ctx.registry().timeIndex();
}

void LumpedMassWallTemperaturePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (timeIndex_ == reg.timeIndex()) return;
    timeIndex_ = reg.timeIndex();
    const auto& fn = reg.boundaryKappaEff();
    if (!fn)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": lumpedMassWallTemperature needs a compressible thermophysical model");
    if (!args.internal || !args.boundary)
        throw std::logic_error("lumpedMassWallTemperature: updateCoeffs without the field values");
    const Array<scalar> ke = fn();
    const scalar* cells = static_cast<const scalar*>(args.internal);
    const scalar* Tb = static_cast<const scalar*>(args.boundary) + bstart_;
    const scalar Q = parallel::sum(size_ > 0 ? lumpedMassHeatKernel(ctx_.mesh().view(), size_, start_, bstart_,
                                                                    ke.data(), cells, refValue().data())
                                             : scalar(0));
    const scalar dT = -(Q / mass_ / Cp_) * static_cast<scalar>(reg.deltaT());
    if (size_ > 0) lumpedMassUpdateKernel(size_, dT, Tb, refValue().data(), refGrad().data(), valueFraction().data());
}

// ---------------------------------------- externalWallHeatFluxTemperature
namespace {

std::string coefficientText(const std::vector<scalar>& v);

// qr = r*qr + (1 - r)*qrPrevious on each face (OpenFOAM v1912's form;
// v2412's lerp(qrPrevious, qr, r) is the same sum), then qrPrevious = qr.
void qrRelaxKernel(label n, label bstart, const scalar* qrB, scalar r, scalar* qrPrev) {
    parallel_for(n, VELA_LAMBDA(label i) { qrPrev[i] = r * qrB[bstart + i] + (1 - r) * qrPrev[i]; });
}

// Each face's mixed coefficients (fv::externalWallFace: v1912 or v2412
// form), from the current wall temperatures Tb.
void externalWallKernel(const FvMeshView m, label n, label start, label bstart, int esi, int mode,
                        const scalar* kappaEff, const scalar* Tb, scalar Qflux, const scalar* q, const scalar* h,
                        scalar Ta, scalar solidRes, scalar emissivity, scalar sigma, const scalar* qr,
                        scalar relaxation, scalar hSmall, scalar* refValue, scalar* refGrad, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar kap = kappaEff[bstart + i];
            const ExternalWallFace c =
                externalWallFace(esi, mode, Tb[bstart + i], kap, kap * m.deltaCoeffs[start + i], Qflux,
                                 q ? q[i] : scalar(0), h ? h[i] : scalar(0), Ta, solidRes, emissivity, sigma,
                                 qr ? qr[i] : scalar(0), relaxation, refValue[i], vf[i], hSmall);
            refValue[i] = c.refValue;
            refGrad[i] = c.refGrad;
            vf[i] = c.valueFraction;
        });
}

// OpenFOAM 13/14 externalTemperature: sumq = Q/area + q + qr (qr relaxed
// before), hEff = h with radiation to Ta (emissivity sigma (Ta^2 + Tp^2)
// (Ta + Tp)) and the layers in series (OpenFOAM 13: layers on h + hrad;
// OpenFOAM 14: on h alone, radiation added after); valueFraction = hEff/(kd
// + hEff), refValue = max(hEff Ta, small kd Tc)/max(hEff, small kd) +
// sumq/(kd + hEff), refGradient = sumq deltaCoeff/(kd + hEff) (kd = kappa
// deltaCoeff; without h or emissivity: valueFraction 0 and kd alone); then
// the under-relaxation towards the current wall value Tp.
void foundationExternalWallKernel(const FvMeshView m, label n, label start, label bstart, const scalar* kappaEff,
                                  const scalar* Tc, const scalar* Tb, bool hasQ, scalar Qflux, const scalar* q,
                                  const scalar* qr, const scalar* h, scalar emissivity, scalar sigma, scalar Ta,
                                  scalar layerRes, bool radAfterLayers, scalar relaxation, scalar* refValue,
                                  scalar* refGrad, scalar* vf) {
    const scalar tiny = std::numeric_limits<scalar>::epsilon() > scalar(1e-10) ? scalar(1e-6) : scalar(1e-15);
    const bool hasH = h != nullptr || emissivity > 0;
    const bool anyQ = hasQ || qr != nullptr;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar Tp = Tb[bstart + i];
            const scalar kd = kappaEff[bstart + i] * m.deltaCoeffs[f];
            const scalar sumq = Qflux + (q ? q[i] : scalar(0)) + (qr ? qr[i] : scalar(0));
            const scalar hRad = emissivity > 0 ? emissivity * sigma * (Ta * Ta + Tp * Tp) * (Ta + Tp) : scalar(0);
            scalar hEff = h ? h[i] : scalar(0);
            if (radAfterLayers) {
                if (h && layerRes > 0) hEff = 1 / (1 / hEff + layerRes);
                hEff += hRad;
            } else {
                hEff += hRad;
                if (hasH && layerRes > 0) hEff = 1 / (1 / hEff + layerRes);
            }
            const scalar kps = hasH ? kd + hEff : kd;
            scalar rv = 0;
            if (hasH) {
                const scalar a = hEff * Ta, c = Tc ? tiny * kd * Tc[m.owner[f]] : scalar(0), dd = tiny * kd;
                rv = (a > c ? a : c) / (hEff > dd ? hEff : dd);
            }
            if (anyQ) rv += sumq / kps;
            scalar w = hasH ? hEff / kps : scalar(0);
            if (relaxation != 1) {
                const scalar f0 = w;
                w = 1 - relaxation * (1 - f0);
                rv = (f0 * relaxation * rv + (1 - relaxation) * Tp) / w;
            }
            refValue[i] = rv;
            refGrad[i] = anyQ ? sumq * m.deltaCoeffs[f] / kps : scalar(0);
            vf[i] = w;
        });
}

}  // namespace

ExternalWallHeatFluxTemperaturePatchField::ExternalWallHeatFluxTemperaturePatchField(const FvContext& ctx, label patchi,
                                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, spec, "externalWallHeatFluxTemperature") {
    const std::string t = "externalWallHeatFluxTemperature";
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, t.c_str());
    const std::string where = "patch " + patchName(ctx, patchi) + ": ";
    const std::string km = d.getOrDefault<std::string>("kappaMethod", "fluidThermo");
    if (km != "fluidThermo")
        io::refuse(t, where + "kappaMethod " + km + " outside multi-region cases (fluidThermo is supported)");
    qrName_ = d.getOrDefault<std::string>("qr", d.getOrDefault<std::string>("Qr", "none"));
    if (qrName_ != "none") {
        // The radiation model's field is looked up at the first update.
        qrRelaxation_ = static_cast<scalar>(d.getOrDefault<double>("qrRelaxation", 1));
        if (d.found("qrPrevious"))
            toDevice(qrPrevious_, readPatchValues<scalar>(d, "qrPrevious", size_), size_);
        else
            toDevice(qrPrevious_, std::vector<scalar>(static_cast<std::size_t>(size_), scalar(0)), size_);
    }
    emissivity_ = static_cast<scalar>(d.getOrDefault<double>("emissivity", 0));
    relaxation_ = static_cast<scalar>(d.getOrDefault<double>("relaxation", 1));
    // thicknessLayers/kappaLayers: hp = 1/(1/h + sum t/k).
    auto readLayers = [&](const io::Dictionary& ld) {
        const std::vector<double> th = ld.get<std::vector<double>>("thicknessLayers");
        const std::vector<double> k = ld.get<std::vector<double>>("kappaLayers");
        if (th.size() != k.size()) throw std::runtime_error(where + "thicknessLayers and kappaLayers differ in length");
        double res = 0;
        for (std::size_t j = 0; j < th.size(); ++j)
            if (k[j] > 0) res += th[j] / k[j];
        solidRes_ = static_cast<scalar>(res);
    };
    // OpenFOAM 13/14 (externalTemperature) have no mode: the entries
    // present select it.
    // Any of Q, q and h may be given together: OpenFOAM 13/14 add Q/area
    // and q to the heat flux and h to the transfer coefficient.
    std::string mode;
    foundation_ = io::foundationLibraries() && !d.found("mode");
    if (foundation_)
        mode = d.found("h") || (!d.found("Q") && !d.found("q")) ? "coefficient" : d.found("Q") ? "power" : "flux";
    else
        mode = d.get<std::string>("mode");
    if (mode == "power") {
        mode_ = 0;
        Q_ = Function1<scalar>::New("Q", d);
        const auto& Sf = ctx.mesh().hostGeometry().faceAreas;
        const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
        scalar area = 0;
        for (label k = 0; k < p.size; ++k) area += mag(Sf[static_cast<std::size_t>(p.start + k)]);
        area_ = parallel::sum(area);
    } else if (mode == "flux") {
        mode_ = 1;
        // q and h are PatchFunction1s from v2006 (written as "constant 10").
        if (io::esiSince(2006)) {
            const std::vector<double> q = io::readPatchFunction1Constant(d, "q", 1, static_cast<std::size_t>(size_));
            toDevice(q_, std::vector<scalar>(q.begin(), q.end()), size_);
        } else if (foundation_) {
            // OpenFOAM 13/14: q is a Function1 of time (written as a
            // dictionary {type uniform; value ...;}).
            qF1_ = Function1<scalar>::New("q", d);
            q_ = Array<scalar>(size_);
        } else {
            toDevice(q_, readPatchValues<scalar>(d, "q", size_), size_);
        }
    } else if (mode == "coefficient") {
        mode_ = 2;
        if (foundation_ && !d.found("h")) {
            // OpenFOAM 13/14: radiation to Ta alone (emissivity, no h).
        } else if (!io::foundationDialect() && isCodedFunction1Entry(d, "h")) {
            const MeshGeometry& g = ctx.mesh().hostGeometry();
            std::vector<double> Cf(3 * size_), Sf(3 * size_);
            for (label i = 0; i < size_; ++i)
                for (int k = 0; k < 3; ++k) {
                    Cf[3 * i + k] = FieldTraits<Vec3>::cmpt(g.faceCentres[start_ + i], k);
                    Sf[3 * i + k] = FieldTraits<Vec3>::cmpt(g.faceAreas[start_ + i], k);
                }
            hCoded_ = std::make_unique<CodedPatchFunction1<scalar>>(
                spec.dict, "h", patchName(ctx, patchi), static_cast<int>(patchi), std::move(Cf), std::move(Sf));
            std::vector<std::string> names, types;
            for (const Patch& p : ctx.patches()) {
                names.push_back(p.name);
                types.push_back(p.type);
            }
            hCoded_->setBoundary(std::move(names), std::move(types));
            fieldName_ = spec.fieldName.empty() ? std::string("T") : spec.fieldName;
            h_ = Array<scalar>(size_);
        } else if (io::foundation14Case() && d.findEntry("h") && d.findEntry("h")->isDict()) {
            // OpenFOAM 14: h {type externalWallLayersHeatTransferCoefficient;
            // h; thicknessLayers; kappaLayers} (or {type uniform; value}).
            const io::Dictionary& hd = d.subDict("h");
            const std::string ht = hd.getOrDefault<std::string>("type", "uniform");
            if (ht == "externalWallLayersHeatTransferCoefficient") {
                toDevice(h_, readPatchValues<scalar>(hd, "h", size_), size_);
                readLayers(hd);
            } else if (ht == "uniform") {
                toDevice(h_, std::vector<scalar>(static_cast<std::size_t>(size_), hd.get<double>("value")), size_);
            } else {
                io::refuse(t, where + "h of type " + ht);
            }
        } else if (io::esiSince(2006)) {
            const std::vector<double> h = io::readPatchFunction1Constant(d, "h", 1, static_cast<std::size_t>(size_));
            toDevice(h_, std::vector<scalar>(h.begin(), h.end()), size_);
        } else if (foundation_ && !io::foundation14Case()) {
            // OpenFOAM 13: h is a Function1 of time too.
            hF1_ = Function1<scalar>::New("h", d);
            h_ = Array<scalar>(size_);
        } else {
            toDevice(h_, readPatchValues<scalar>(d, "h", size_), size_);
        }
        Ta_ = Function1<scalar>::New("Ta", d);
        // OpenFOAM 14 reads layers only inside h (bare ones are ignored).
        if (!io::foundation14Case() && (d.found("thicknessLayers") || d.found("kappaLayers"))) readLayers(d);
    } else {
        throw std::runtime_error(where + t + " mode " + mode + " (power, flux or coefficient expected)");
    }
    if (foundation_) {
        // Radiation to Ta needs Ta in every mode.
        if (emissivity_ > 0 && !Ta_) Ta_ = Function1<scalar>::New("Ta", d);
        if (emissivity_ > 0 && solidRes_ > 0 && !io::foundation14Case())
            throw std::runtime_error(where + "emissivity and thicknessLayers/kappaLayers are incompatible");
        // The fluxes the selected mode does not read itself.
        if (mode_ != 0 && d.found("Q")) {
            Q_ = Function1<scalar>::New("Q", d);
            const auto& Sf = ctx.mesh().hostGeometry().faceAreas;
            const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
            scalar area = 0;
            for (label k = 0; k < p.size; ++k) area += mag(Sf[static_cast<std::size_t>(p.start + k)]);
            area_ = parallel::sum(area);
        }
        if (mode_ != 1 && d.found("q")) {
            qF1_ = Function1<scalar>::New("q", d);
            q_ = Array<scalar>(size_);
        }
    }
    for (const char* k : {"kappa", "qrRelaxation", "qrPrevious", "thermalInertia", "emissivity", "relaxation"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
    // A restart: the face values start as written (OpenFOAM's mixed
    // condition reads `value` and evaluates only when the field is next
    // corrected; a case that never solves its energy keeps them), and the
    // written coefficients take over at the first update.
    if (d.found("refValue") && !spec.value.empty() && size_ > 0) {
        const auto n = static_cast<std::size_t>(size_);
        pendRefValue_.resize(n);
        pendRefGrad_.resize(n);
        pendValueFraction_.resize(n);
        mem::copyBackendToHost(pendRefValue_.data(), refValue().data(), sizeof(scalar) * n);
        mem::copyBackendToHost(pendRefGrad_.data(), refGrad().data(), sizeof(scalar) * n);
        mem::copyBackendToHost(pendValueFraction_.data(), valueFraction().data(), sizeof(scalar) * n);
        std::vector<scalar> v(n, spec.value[0]);
        if (spec.value.size() == n) v.assign(spec.value.begin(), spec.value.end());
        mem::copyHostToBackend(refValue().data(), v.data(), sizeof(scalar) * n);
        std::vector<scalar> z(n, scalar(0)), one(n, scalar(1));
        mem::copyHostToBackend(refGrad().data(), z.data(), sizeof(scalar) * n);
        mem::copyHostToBackend(valueFraction().data(), one.data(), sizeof(scalar) * n);
        pendingCoeffs_ = true;
    }
}

void ExternalWallHeatFluxTemperaturePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (hCoded_ && size_ > 0) {
        // h(t) from the code, which sees the current temperatures of the
        // patch (OpenFOAM: the condition's own values).
        std::vector<scalar> Tp(static_cast<std::size_t>(size_));
        if (args.boundary)
            mem::copyBackendToHost(Tp.data(), static_cast<const scalar*>(args.boundary) + bstart_,
                                   sizeof(scalar) * Tp.size());
        hCoded_->setOwnField(fieldName_, std::vector<double>(Tp.begin(), Tp.end()), {0, 0, 0, 1, 0, 0, 0});
        const std::vector<scalar> h =
            hCoded_->value(reg.time(), reg.time(), reg.deltaT(), reg.deltaT0(), reg.timeIndex(), reg.timeName());
        mem::copyHostToBackend(h_.data(), h.data(), sizeof(scalar) * h.size());
    }
    const auto& fn = reg.boundaryKappaEff();
    if (!fn)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": externalWallHeatFluxTemperature needs a compressible thermophysical model");
    if (size_ == 0) return;
    if (pendingCoeffs_) {
        const std::size_t n = pendRefValue_.size();
        mem::copyHostToBackend(refValue().data(), pendRefValue_.data(), sizeof(scalar) * n);
        mem::copyHostToBackend(refGrad().data(), pendRefGrad_.data(), sizeof(scalar) * n);
        mem::copyHostToBackend(valueFraction().data(), pendValueFraction_.data(), sizeof(scalar) * n);
        pendingCoeffs_ = false;
    }
    const Array<scalar> ke = fn();
    const scalar time = static_cast<scalar>(reg.time());
    // externalWallHeatFluxTemperature rules by the release that changed them
    // (fv::externalWallFace).
    const int esi = io::esiSince(2406) ? 2406 : io::esiSince(2212) ? 2212 : io::esiSince(2006) ? 2006 : 0;
    // Stefan-Boltzmann from the fundamental constants, as OpenFOAM derives it.
    const double pi = 3.14159265358979323846, kB = 1.38065e-23, hP = 6.62607e-34, c0 = 2.99792e+08;
    const double hr = hP / (2 * pi);
    const auto sigma = static_cast<scalar>(pi * pi * (kB * kB * kB * kB) / (60 * (hr * hr * hr) * (c0 * c0)));
    // OpenFOAM adds VSMALL to h from v2006 (v1912 does not).
    const scalar hSmall = esi >= 2006 ? (sizeof(scalar) == 8 ? scalar(1e-300) : scalar(1e-37)) : scalar(0);
    if (!args.boundary)
        throw std::logic_error("externalWallHeatFluxTemperature: updateCoeffs without the field values");
    const scalar* qr = nullptr;
    if (qrName_ != "none") {
        const VolField<scalar>* qrField = reg.scalarField(qrName_);
        if (!qrField)
            io::refuse("externalWallHeatFluxTemperature", "patch " + patchName(ctx_, patchi_) + ": qr " + qrName_ +
                                                              " (no such field; a radiation model provides qr)");
        qrRelaxKernel(size_, bstart_, qrField->boundary().data(), qrRelaxation_, qrPrevious_.data());
        qr = qrPrevious_.data();
    }
    if (qF1_ || hF1_) {
        // OpenFOAM 13/14 Function1s of time: one value on every face.
        if (qF1_) fillArray(q_, size_, qF1_->value(time));
        if (hF1_) fillArray(h_, size_, hF1_->value(time));
    }
    if (foundation_) {
        const bool hasQ = Q_ || !q_.empty();
        const bool hasH = mode_ == 2 && !h_.empty();
        foundationExternalWallKernel(
            ctx_.mesh().view(), size_, start_, bstart_, ke.data(), static_cast<const scalar*>(args.internal),
            static_cast<const scalar*>(args.boundary), hasQ, Q_ ? Q_->value(time) / area_ : scalar(0),
            q_.empty() ? nullptr : q_.data(), qr, hasH ? h_.data() : nullptr, emissivity_, sigma,
            Ta_ ? Ta_->value(time) : scalar(0), solidRes_, io::foundation14Case(), relaxation_, refValue().data(),
            refGrad().data(), valueFraction().data());
        return;
    }
    externalWallKernel(ctx_.mesh().view(), size_, start_, bstart_, esi, mode_, ke.data(),
                       static_cast<const scalar*>(args.boundary), mode_ == 0 ? Q_->value(time) / area_ : scalar(0),
                       mode_ == 1 ? q_.data() : nullptr, mode_ == 2 ? h_.data() : nullptr,
                       mode_ == 2 ? Ta_->value(time) : scalar(0), solidRes_, emissivity_, sigma, qr, relaxation_,
                       hSmall, refValue().data(), refGrad().data(), valueFraction().data());
}

std::vector<std::pair<std::string, std::string>> ExternalWallHeatFluxTemperaturePatchField::stateEntries() const {
    if (qrName_ == "none") return {};
    return {{"qrPrevious", coefficientText(qrPrevious_.toHost())}};
}

// ---------------------------------------------- constantAlphaContactAngle
namespace {

PatchFieldSpec<scalar> contactAngleSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    needDict(ctx, patchi, s.dict, s.type.c_str());
    // Without a stored gradient the condition starts as zero gradient (the
    // face value is the cell value), whatever the value entry says.
    if (s.gradient.empty()) s.gradient = {scalar(0)};
    return s;
}

void contactAngleLimitKernel(const FvMeshView m, label n, label start, const scalar* b, scalar* g, bool zero) {
    // gradient: the gradient that keeps the current face value plus its
    // increment inside [0, 1] (OpenFOAM measures from the face value).
    parallel_for(
        n, VELA_LAMBDA(label i) {
            if (zero) {
                g[i] = 0;
                return;
            }
            const scalar dc = m.deltaCoeffs[start + i];
            g[i] = dc * (maxS(minS(b[i] + g[i] / dc, scalar(1)), scalar(0)) - b[i]);
        });
}

void clipKernel(label n, scalar* b) {
    parallel_for(n, VELA_LAMBDA(label i) { b[i] = maxS(minS(b[i], scalar(1)), scalar(0)); });
}
}  // namespace

AlphaContactAnglePatchField::AlphaContactAnglePatchField(const FvContext& ctx, label patchi,
                                                         const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedGradient, contactAngleSpec(ctx, patchi, spec), spec.type) {
    const io::Dictionary& d = *spec.dict;
    const auto need = [&](const char* key) {
        if (!d.found(key))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + spec.type + " needs " + key);
        return d.get<scalar>(key);
    };
    if (spec.type == "timeVaryingAlphaContactAngle") {
        model_ = Model::timeVarying;
        t0_ = need("t0");
        thetaT0_ = need("thetaT0");
        te_ = need("te");
        thetaTe_ = need("thetaTe");
    } else {
        theta0_ = need("theta0");
        if (spec.type == "dynamicAlphaContactAngle") {
            model_ = Model::dynamic;
            uTheta_ = need("uTheta");
            thetaA_ = need("thetaA");
            thetaR_ = need("thetaR");
        }
    }
    const std::string l = word(d, "limit", "none");
    if (l == "none")
        limit_ = Limit::none;
    else if (l == "gradient")
        limit_ = Limit::gradient;
    else if (l == "zeroGradient")
        limit_ = Limit::zeroGradient;
    else if (l == "alpha")
        limit_ = Limit::alpha;
    else
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": unknown contact-angle limit '" + l +
                                 "' (none, gradient, zeroGradient, alpha)");
}

scalar AlphaContactAnglePatchField::theta0(double t) const {
    if (model_ != Model::timeVarying) return theta0_;
    const scalar ts = static_cast<scalar>(t);
    if (ts < t0_) return thetaT0_;
    if (ts > te_) return thetaTe_;
    return thetaT0_ + (ts - t0_) * (thetaTe_ - thetaT0_) / (te_ - t0_);
}

void AlphaContactAnglePatchField::evaluate(const scalar* internal, scalar* boundary) const {
    // The first evaluation is the field's construction. OpenFOAM's
    // constructor sets the plain fixed-gradient value of the gradient it
    // read (zero gradient without one), with no limit; a restart's stored
    // gradient so sets the face value that the first limited evaluation
    // measures from.
    if (!faceValueSet_) {
        MixedPatchField<scalar>::evaluate(internal, boundary);
        faceValueSet_ = true;
        return;
    }
    // As OpenFOAM, the gradient and zeroGradient limits act on the stored
    // gradient itself each time the condition is evaluated, the gradient
    // limit measuring from the current face value.
    if (size_ > 0 && (limit_ == Limit::gradient || limit_ == Limit::zeroGradient)) {
        auto& self = const_cast<AlphaContactAnglePatchField&>(*this);
        contactAngleLimitKernel(ctx_.mesh().view(), size_, start_, boundary + bstart_, self.refGrad().data(),
                                limit_ == Limit::zeroGradient);
    }
    MixedPatchField<scalar>::evaluate(internal, boundary);
    if (size_ > 0 && limit_ == Limit::alpha) clipKernel(size_, boundary + bstart_);
}

// ------------------------------------------ pressureInletOutletVelocity
PressureInletOutletVelocityPatchField::PressureInletOutletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                             const PatchFieldSpec<Vec3>& spec)
    : PatchField<Vec3>(ctx, patchi) {
    std::vector<Vec3> tv{Vec3{0, 0, 0}};
    if (spec.dict) {
        if (spec.dict->found("tangentialVelocity")) {
            // OpenFOAM 13: a Function1 of time (uniform over the patch);
            // OpenFOAM 14 also writes per-face values (`nonuniform List`,
            // as its decomposePar does).
            const io::Entry* te = spec.dict->findEntry("tangentialVelocity");
            const bool faceValues = !te->isDict() && !te->stream().empty() && te->stream().front().isWord("nonuniform");
            if (!faceValues && (io::foundationDialect() || te->isDict())) {
                tangentialFn_ = Function1<Vec3>::New("tangentialVelocity", *spec.dict);
                tv.assign(static_cast<std::size_t>(size_), tangentialFn_->value(ctx_.registry().time()));
            } else {
                tv = readPatchValues<Vec3>(*spec.dict, "tangentialVelocity", size_);
            }
        }
        phiName_ = word(*spec.dict, "phi", "phi");
    } else {
        phiName_ = "phi";
    }
    toDevice(refValue_, tv, size_);
    fillArray(inflow_, size_, scalar(0));
    if (size_ > 0) tangentialKernel(ctx.mesh().view(), start_, size_, refValue_.data());
}

void PressureInletOutletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    if (tangentialFn_) {
        fillArray(refValue_, size_, tangentialFn_->value(ctx_.registry().time()));
        tangentialKernel(ctx_.mesh().view(), start_, size_, refValue_.data());
    }
    if (!args.phiBoundary && !ctx_.registry().surfaceScalar(phiName_)) {
        updated_ = false;
        return;
    }
    inflowIndicatorKernel(size_, patchFlux(args, phiName_), inflow_.data());
}

void PressureInletOutletVelocityPatchField::evaluate(const Vec3* internal, Vec3* boundary) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* b = boundary + bstart_;
    const Vec3* rv = refValue_.data();
    const scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            b[i] = pioValue(w[i], m.Sf[f] / m.magSf[f], rv[i], internal[m.owner[f]]);
        });
}

void PressureInletOutletVelocityPatchField::evaluateWithoutValue(const Vec3* internal, Vec3* boundary) {
    if (size_ == 0) return;
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            w[i] = dot(internal[m.owner[f]], m.Sf[f] / m.magSf[f]) < 0 ? scalar(1) : scalar(0);
        });
    evaluate(internal, boundary);
}

void PressureInletOutletVelocityPatchField::snGrad(const Vec3* internal, Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const Vec3* rv = refValue_.data();
    const scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 pif = internal[m.owner[f]];
            o[i] = (pioValue(w[i], m.Sf[f] / m.magSf[f], rv[i], pif) - pif) * m.deltaCoeffs[f];
        });
}

void PressureInletOutletVelocityPatchField::assign(const Vec3* values, Vec3* boundary) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_, b0 = bstart_;
    const Vec3* rv = refValue_.data();
    const scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            boundary[b0 + i] = pioValue(w[i], m.Sf[f] / m.magSf[f], rv[i], values[b0 + i]);
        });
}

void PressureInletOutletVelocityPatchField::valueInternalCoeffs(Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            o[i] = Vec3{1, 1, 1} - pioDiag(w[i], m.Sf[f] / m.magSf[f]);
        });
}

void PressureInletOutletVelocityPatchField::valueBoundaryCoeffs(const Vec3* internal, const Vec3*, Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const Vec3* rv = refValue_.data();
    const scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 iF = internal[m.owner[f]];
            const Vec3 vic = Vec3{1, 1, 1} - pioDiag(w[i], nf);
            o[i] = pioValue(w[i], nf, rv[i], iF) - cmptMultiply(vic, iF);
        });
}

void PressureInletOutletVelocityPatchField::gradientInternalCoeffs(Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            o[i] = -m.deltaCoeffs[f] * pioDiag(w[i], m.Sf[f] / m.magSf[f]);
        });
}

void PressureInletOutletVelocityPatchField::gradientBoundaryCoeffs(const Vec3* internal, const Vec3*, Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const Vec3* rv = refValue_.data();
    const scalar* w = inflow_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 iF = internal[m.owner[f]];
            const scalar dc = m.deltaCoeffs[f];
            const Vec3 snGrad = (pioValue(w[i], nf, rv[i], iF) - iF) * dc;
            const Vec3 gic = -dc * pioDiag(w[i], nf);
            o[i] = snGrad - cmptMultiply(gic, iF);
        });
}

// ---------------------------------------------------- flowRateInletVelocity
namespace {
PatchFieldSpec<Vec3> needValueOrZero(PatchFieldSpec<Vec3> s) {
    if (s.value.empty()) s.value = {Vec3{0, 0, 0}};
    return s;
}
// OpenFOAM 13 patchPatchDist: the distance of each face centre of the patch
// from the nearest centre of the patch's edges on a wall patch, carried
// face to edge to face as PatchEdgeFaceWave does (patchEdgeFacePoint:
// propagation tolerance 0.01 on the squared distance).
// The patch's faces (point ids), centres and point coordinates, and the
// faces of every wall patch, for edgeFaceWaveDistance.
struct DistanceTopology {
    std::vector<std::vector<label>> faces;
    std::vector<Vec3> centres;
    std::unordered_map<label, Vec3> points;
    std::vector<std::vector<std::vector<label>>> walls;
};
std::vector<scalar> edgeFaceWaveDistance(const DistanceTopology& t, const std::string& pn) {
    const label nFaces = static_cast<label>(t.faces.size());
    using E = std::pair<label, label>;
    const auto key = [](label a, label b) { return a < b ? E{a, b} : E{b, a}; };
    // Boundary edges of the wall patches.
    std::set<E> wallEdges;
    for (const auto& w : t.walls) {
        std::map<E, int> count;
        for (const std::vector<label>& v : w) {
            const label n = static_cast<label>(v.size());
            for (label k = 0; k < n; ++k) ++count[key(v[k], v[(k + 1) % n])];
        }
        for (const auto& [e, c] : count)
            if (c == 1) wallEdges.insert(e);
    }
    // The patch's edges: internal ones first, then boundary ones, each in
    // order of first appearance; faceEdges in face order.
    std::map<E, label> first;
    std::vector<E> order;
    std::map<E, std::vector<label>> facesOf;
    for (label i = 0; i < nFaces; ++i) {
        const std::vector<label>& v = t.faces[static_cast<std::size_t>(i)];
        const label n = static_cast<label>(v.size());
        for (label k = 0; k < n; ++k) {
            const E e = key(v[k], v[(k + 1) % n]);
            if (!first.count(e)) {
                first[e] = static_cast<label>(order.size());
                order.push_back(e);
            }
            facesOf[e].push_back(i);
        }
    }
    std::vector<E> edges;
    for (const E& e : order)
        if (facesOf[e].size() > 1) edges.push_back(e);
    const std::size_t nInternalEdges = edges.size();
    for (const E& e : order)
        if (facesOf[e].size() == 1) edges.push_back(e);
    std::map<E, label> index;
    for (std::size_t k = 0; k < edges.size(); ++k) index[edges[k]] = static_cast<label>(k);
    std::vector<std::vector<label>> faceEdges(static_cast<std::size_t>(nFaces)), edgeFaces(edges.size());
    for (label i = 0; i < nFaces; ++i) {
        const std::vector<label>& v = t.faces[static_cast<std::size_t>(i)];
        const label n = static_cast<label>(v.size());
        for (label k = 0; k < n; ++k)
            faceEdges[static_cast<std::size_t>(i)].push_back(index[key(v[k], v[(k + 1) % n])]);
    }
    for (std::size_t k = 0; k < edges.size(); ++k) edgeFaces[k] = facesOf[edges[k]];
    struct Info {
        bool valid = false;
        Vec3 origin{0, 0, 0};
        scalar d2 = 0;
        bool operator==(const Info& o) const {
            return valid == o.valid && origin.x == o.origin.x && origin.y == o.origin.y && origin.z == o.origin.z &&
                   d2 == o.d2;
        }
    };
    const scalar tol = scalar(0.01), small = std::numeric_limits<scalar>::epsilon();
    const auto update = [&](Info& cur, const Vec3& pt, const Info& w) {
        const Vec3 d = pt - w.origin;
        const scalar dist2 = dot(d, d);
        if (!cur.valid) {
            cur = Info{true, w.origin, dist2};
            return true;
        }
        const scalar diff = cur.d2 - dist2;
        if (diff < 0) return false;
        if (diff < small || (cur.d2 > small && diff / cur.d2 < tol)) return false;
        cur.d2 = dist2;
        cur.origin = w.origin;
        return true;
    };
    const auto pt = [&](label id) { return t.points.at(id); };
    std::vector<Info> edgeInfo(edges.size()), faceInfo(static_cast<std::size_t>(nFaces));
    std::vector<label> changedEdges;
    std::vector<char> edgeChanged(edges.size(), 0), faceChanged(static_cast<std::size_t>(nFaces), 0);
    for (std::size_t k = nInternalEdges; k < edges.size(); ++k) {
        if (!wallEdges.count(edges[k])) continue;
        const Vec3 c = scalar(0.5) * (pt(edges[k].first) + pt(edges[k].second));
        edgeInfo[k] = Info{true, c, 0};
        edgeChanged[k] = 1;
        changedEdges.push_back(static_cast<label>(k));
    }
    for (std::size_t iter = 0; iter < edges.size(); ++iter) {
        std::vector<label> changedFaces;
        std::fill(faceChanged.begin(), faceChanged.end(), 0);
        for (label e : changedEdges) {
            const Info& w = edgeInfo[static_cast<std::size_t>(e)];
            for (label fi : edgeFaces[static_cast<std::size_t>(e)]) {
                Info& cur = faceInfo[static_cast<std::size_t>(fi)];
                if (cur == w) continue;
                if (update(cur, t.centres[static_cast<std::size_t>(fi)], w) &&
                    !faceChanged[static_cast<std::size_t>(fi)]) {
                    faceChanged[static_cast<std::size_t>(fi)] = 1;
                    changedFaces.push_back(fi);
                }
            }
        }
        if (changedFaces.empty()) break;
        changedEdges.clear();
        std::fill(edgeChanged.begin(), edgeChanged.end(), 0);
        for (label fi : changedFaces) {
            const Info& w = faceInfo[static_cast<std::size_t>(fi)];
            for (label e : faceEdges[static_cast<std::size_t>(fi)]) {
                Info& cur = edgeInfo[static_cast<std::size_t>(e)];
                if (cur == w) continue;
                const E& ed = edges[static_cast<std::size_t>(e)];
                const Vec3 mid = scalar(0.5) * (pt(ed.first) + pt(ed.second));
                if (update(cur, mid, w) && !edgeChanged[static_cast<std::size_t>(e)]) {
                    edgeChanged[static_cast<std::size_t>(e)] = 1;
                    changedEdges.push_back(e);
                }
            }
        }
        if (changedEdges.empty()) break;
    }
    std::vector<scalar> y(static_cast<std::size_t>(nFaces), 0);
    for (std::size_t i = 0; i < y.size(); ++i) {
        if (!faceInfo[i].valid)
            io::refuse("flowRateInletVelocity",
                       "patch " + pn + ": profile: a face of the patch is not connected to a wall");
        y[i] = std::sqrt(faceInfo[i].d2);
    }
    return y;
}

std::vector<scalar> patchWallDistance(const FvContext& ctx, label patchi) {
    const PolyMesh* pm = ctx.registry().polyMesh();
    const std::string pn = patchName(ctx, patchi);
    if (!pm) io::refuse("flowRateInletVelocity", "patch " + pn + ": profile needs the mesh topology");
    const Patch& p = pm->patches[static_cast<std::size_t>(patchi)];
    // Face centres in the solver mesh's numbering (in decomposed runs its
    // processor faces come before the boundary patches).
    const auto& Cf0 = ctx.mesh().hostGeometry().faceCentres;
    const label fvStart = ctx.patches()[static_cast<std::size_t>(patchi)].start;
    const auto centre = [&](label f) { return Cf0[static_cast<std::size_t>(fvStart + (f - p.start))]; };
    const auto facePoints = [&](label f) {
        const label* v = pm->face(f);
        return std::vector<label>(v, v + pm->faceSize(f));
    };
    DistanceTopology t;
    if (!parallel::active()) {
        for (label f = p.start; f < p.start + p.size; ++f) {
            t.faces.push_back(facePoints(f));
            t.centres.push_back(centre(f));
            for (label id : t.faces.back()) t.points[id] = pm->points[static_cast<std::size_t>(id)];
        }
        for (const Patch& w : pm->patches) {
            if (!isWallPatchType(w.type)) continue;
            t.walls.emplace_back();
            for (label f = w.start; f < w.start + w.size; ++f) t.walls.back().push_back(facePoints(f));
        }
        return edgeFaceWaveDistance(t, pn);
    }
    // Decomposed: OpenFOAM's patchPatchDist waves across the processors and
    // gives the undecomposed result, so the whole patch (and the wall
    // patches' faces) is gathered in global face and point numbering from
    // decomposePar's addressing, the distance computed on it, and each
    // processor keeps its own faces' values.
    const std::string ldir = ctx.registry().dataDir() + "/constant/polyMesh";
    const bool have = !ctx.registry().dataDir().empty() && io::fileExists(ldir + "/faceProcAddressing") &&
                      io::fileExists(ldir + "/pointProcAddressing");
    if (parallel::any(!have))
        io::refuse("flowRateInletVelocity",
                   "patch " + pn +
                       ": profile in a decomposed run needs decomposePar's face and point "
                       "addressing (constant/polyMesh/faceProcAddressing, pointProcAddressing)");
    const std::vector<label> pointAddr = io::readSetLabels(ldir + "/pointProcAddressing");
    std::vector<label> faceAddr;
    for (label v : io::readSetLabels(ldir + "/faceProcAddressing")) faceAddr.push_back((v < 0 ? -v : v) - 1);
    // Patch faces: [global face, n, global points...]; centres and points.
    std::vector<long long> pl;
    std::vector<scalar> ps;
    for (label f = p.start; f < p.start + p.size; ++f) {
        const std::vector<label> v = facePoints(f);
        pl.push_back(faceAddr[static_cast<std::size_t>(f)]);
        pl.push_back(static_cast<long long>(v.size()));
        const Vec3 c = centre(f);
        ps.insert(ps.end(), {c.x, c.y, c.z});
        for (label id : v) {
            pl.push_back(pointAddr[static_cast<std::size_t>(id)]);
            const Vec3& x = pm->points[static_cast<std::size_t>(id)];
            ps.insert(ps.end(), {x.x, x.y, x.z});
        }
    }
    const std::vector<long long> apl = parallel::allGathervOf(pl);
    const std::vector<scalar> aps = parallel::allGathervOf(ps);
    // The patch's points (undecomposed numbering).
    std::unordered_set<long long> patchPoints;
    for (std::size_t i = 0; i < apl.size();) {
        ++i;
        const auto n = static_cast<std::size_t>(apl[i++]);
        for (std::size_t k = 0; k < n; ++k) patchPoints.insert(apl[i++]);
    }
    // Wall faces with a point of the patch: [wall patch, n, global
    // points...] (the processor's patches start with the undecomposed
    // mesh's, in its order). Only edges of the patch are looked up among
    // the walls' boundary edges, and every wall face with such an edge has
    // a patch point, so the other wall faces are not needed.
    std::vector<long long> wl;
    for (std::size_t wi = 0; wi < pm->patches.size(); ++wi) {
        const Patch& w = pm->patches[wi];
        if (w.type == "processor" || w.type == "processorCyclic") continue;
        if (!isWallPatchType(w.type)) continue;
        for (label f = w.start; f < w.start + w.size; ++f) {
            const std::vector<label> v = facePoints(f);
            bool touches = false;
            for (label id : v) touches = touches || patchPoints.count(pointAddr[static_cast<std::size_t>(id)]) > 0;
            if (!touches) continue;
            wl.push_back(static_cast<long long>(wi));
            wl.push_back(static_cast<long long>(v.size()));
            for (label id : v) wl.push_back(pointAddr[static_cast<std::size_t>(id)]);
        }
    }
    const std::vector<long long> awl = parallel::allGathervOf(wl);
    struct GFace {
        long long id;
        std::vector<label> pts;
        Vec3 centre;
    };
    std::vector<GFace> gf;
    for (std::size_t i = 0, j = 0; i < apl.size();) {
        GFace g;
        g.id = apl[i++];
        const auto n = static_cast<std::size_t>(apl[i++]);
        g.centre = Vec3{aps[j], aps[j + 1], aps[j + 2]};
        j += 3;
        for (std::size_t k = 0; k < n; ++k) {
            const auto id = static_cast<label>(apl[i++]);
            g.pts.push_back(id);
            t.points[id] = Vec3{aps[j], aps[j + 1], aps[j + 2]};
            j += 3;
        }
        gf.push_back(std::move(g));
    }
    std::sort(gf.begin(), gf.end(), [](const GFace& a, const GFace& b) { return a.id < b.id; });
    std::map<long long, std::size_t> position;
    for (std::size_t i = 0; i < gf.size(); ++i) {
        position[gf[i].id] = i;
        t.faces.push_back(gf[i].pts);
        t.centres.push_back(gf[i].centre);
    }
    std::map<long long, std::vector<std::vector<label>>> walls;
    for (std::size_t i = 0; i < awl.size();) {
        const long long wi = awl[i++];
        const auto n = static_cast<std::size_t>(awl[i++]);
        std::vector<label> v;
        for (std::size_t k = 0; k < n; ++k) v.push_back(static_cast<label>(awl[i++]));
        walls[wi].push_back(std::move(v));
    }
    for (auto& [wi, faces] : walls) t.walls.push_back(std::move(faces));
    const std::vector<scalar> yAll = edgeFaceWaveDistance(t, pn);
    std::vector<scalar> y(static_cast<std::size_t>(p.size));
    for (label i = 0; i < p.size; ++i)
        y[static_cast<std::size_t>(i)] = yAll[position.at(faceAddr[static_cast<std::size_t>(p.start + i)])];
    return y;
}

// The profile of the faces: y = distance/max(distance), then laminarBL,
// turbulentBL or any Function1 of y.
// Distances y (already divided by their largest value) -> the profile.
std::vector<scalar> profileShape(std::vector<scalar> y, const io::Dictionary& d);
std::vector<scalar> inletProfile(const FvContext& ctx, label patchi, const io::Dictionary& d) {
    std::vector<scalar> y = patchWallDistance(ctx, patchi);
    scalar mx = 0;
    for (scalar v : y) mx = std::max(mx, v);
    mx = parallel::max(mx);  // gMax: the whole patch in decomposed runs
    for (scalar& v : y) v /= mx;
    return profileShape(std::move(y), d);
}
std::vector<scalar> profileShape(std::vector<scalar> y, const io::Dictionary& d) {
    std::string type;
    const io::Dictionary* coeffs = &d;
    if (const io::Dictionary* pd = d.findDict("profile")) {
        type = pd->get<std::string>("type");
        coeffs = pd;
    } else {
        type = io::toString(d.lookupStream("profile"));
        if (const io::Dictionary* c = d.findDict("profileCoeffs")) coeffs = c;
    }
    if (type == "laminarBL") {
        for (scalar& v : y) v = v * (2 - v);
    } else if (type == "turbulentBL") {
        const scalar ex = static_cast<scalar>(coeffs->getOrDefault<double>("exponent", 1.0 / 7.0));
        for (scalar& v : y) v = std::pow(v, ex);
    } else {
        const Function1ArgumentUnit si(1);  // (of the wall distance)
        const auto fn = Function1<scalar>::New("profile", d);
        for (scalar& v : y) v = fn->value(v);
    }
    return y;
}

scalar patchArea(const FvContext& ctx, label patchi) {
    const Patch& p = ctx.patches()[patchi];
    const auto& g = ctx.mesh().hostGeometry().faceAreas;
    double a = 0;
    for (label i = 0; i < p.size; ++i) a += mag(g[p.start + i]);
    return parallel::sum(static_cast<scalar>(a));  // whole patch in decomposed runs
}
}  // namespace

std::vector<scalar> flowRateInletProfile(const PolyMesh& pm, const std::vector<Vec3>& faceCentres, label patchi,
                                         const io::Dictionary& d) {
    const Patch& p = pm.patches[static_cast<std::size_t>(patchi)];
    const auto facePoints = [&](label f) {
        const label* v = pm.face(f);
        return std::vector<label>(v, v + pm.faceSize(f));
    };
    DistanceTopology t;
    for (label f = p.start; f < p.start + p.size; ++f) {
        t.faces.push_back(facePoints(f));
        t.centres.push_back(faceCentres[static_cast<std::size_t>(f)]);
        for (label id : t.faces.back()) t.points[id] = pm.points[static_cast<std::size_t>(id)];
    }
    for (const Patch& w : pm.patches) {
        if (!isWallPatchType(w.type)) continue;
        t.walls.emplace_back();
        for (label f = w.start; f < w.start + w.size; ++f) t.walls.back().push_back(facePoints(f));
    }
    std::vector<scalar> y = edgeFaceWaveDistance(t, p.name);
    scalar mx = 0;
    for (scalar v : y) mx = std::max(mx, v);
    for (scalar& v : y) v /= mx;
    return profileShape(std::move(y), d);
}

FlowRateInletVelocityPatchField::FlowRateInletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "flowRateInletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "flowRateInletVelocity");
    const std::string& pn = patchName(ctx, patchi);
    // The Foundation releases shape the inlet profile (OpenFOAM 13
    // laminarBL / turbulentBL) and take meanVelocity; v1912, v2412 and
    // v2606 have neither (and never read these entries).
    const bool fdn = io::foundationLibraries();
    if (fdn && d.found("profile")) {
        profile_ = inletProfile(ctx, patchi, d);
        profiled_ = true;
    }
    if (fdn && d.found("meanVelocity")) {
        flowRate_ = Function1<scalar>::New("meanVelocity", d);
        meanVelocity_ = true;
        profiled_ = true;
    } else if (d.found("volumetricFlowRate")) {
        flowRate_ = Function1<scalar>::New("volumetricFlowRate", d);
    } else if (d.found("massFlowRate")) {
        flowRate_ = Function1<scalar>::New("massFlowRate", d);
        // The density: the registered field named by `rho` (default rho; the
        // compressible solvers), else the constant rhoInlet; `rho none`
        // means a flow rate without density.
        rhoName_ = word(d, "rho", "rho");
        mass_ = rhoName_ != "none";
        rhoInlet_ = static_cast<scalar>(d.getOrDefault<double>("rhoInlet", -1));
        // A density field registered after the velocity (the compressible
        // solvers): the solver evaluates the condition again once it is.
        deferred_ = mass_ && ctx.registry().scalarField(rhoName_) == nullptr && rhoInlet_ < 0;
    } else {
        throw std::runtime_error("patch " + pn + ": flowRateInletVelocity needs volumetricFlowRate or massFlowRate");
    }
    d.found("rhoInlet");  // only used with massFlowRate
    // extrapolateProfile is OpenFOAM.com's (v1912, v2412, v2606); the
    // Foundation releases never read it.
    extrapolate_ = !fdn && d.getOrDefault<bool>("extrapolateProfile", false);
    area_ = patchArea(ctx, patchi);
    // (Decided from the dictionary, not from the face count: a processor
    // without faces of the patch still joins the profile's sums.)
    if (profiled_) {
        profileDev_.assign(profile_.empty() ? std::vector<scalar>(static_cast<std::size_t>(size_), scalar(1))
                                            : profile_);
        if (profile_.empty()) profile_.assign(static_cast<std::size_t>(size_), scalar(1));
        if (!deferred_) profileUpdate(flowRate_->value(ctx.registry().time()));
        return;
    }
    // OpenFOAM evaluates the condition at construction, whatever the file's
    // "value" says: the uniform profile here, the extrapolated one through
    // updateOnConstruction().
    // Every processor joins the density sum, also one without faces of the
    // patch (a decomposed restart builds U_0 after rho exists: the
    // processors with inlet faces waited for the others).
    if (!deferred_) {
        const scalar* rhof = size_ > 0 ? densityField() : nullptr;
        const scalar rhoArea =
            hasDensityField() ? rhoAreaSum(ctx.mesh().view(), start_, size_, rhof, 1) : rho0() * area_;
        const scalar Un = -flowRate_->value(ctx.registry().time()) / rhoArea;
        if (size_ > 0) uniformNormalKernel(ctx.mesh().view(), start_, size_, Un, refValue().data());
    }
}

bool FlowRateInletVelocityPatchField::hasDensityField() const {
    return mass_ && ctx_.registry().scalarField(rhoName_) != nullptr;
}

const scalar* FlowRateInletVelocityPatchField::densityField() const {
    return hasDensityField() ? patchValues(rhoName_) : nullptr;
}

scalar FlowRateInletVelocityPatchField::rho0() const {
    if (!mass_) return 1;
    if (rhoInlet_ < 0) {
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": flowRateInletVelocity did not find the density field " + rhoName_ +
                                 " and has no rhoInlet");
    }
    return rhoInlet_;
}

void FlowRateInletVelocityPatchField::profileUpdate(scalar Q) {
    // U = -scale Q/sum(rho profile magSf) profile nf, scale = the patch area
    // for meanVelocity (OpenFOAM 13 updateValues).
    const auto& g = ctx_.mesh().hostGeometry().faceAreas;
    const bool field = !meanVelocity_ && hasDensityField();
    std::vector<scalar> rho;
    if (field) {
        Array<scalar> tmp;
        tmp.assign(std::vector<scalar>(static_cast<std::size_t>(size_), 0));
        const scalar* src = densityField();
        scalar* dst = tmp.data();
        parallel_for(size_, VELA_LAMBDA(label i) { dst[i] = src[i]; });
        rho = tmp.toHost();
    }
    const scalar r0 = meanVelocity_ || field ? scalar(1) : rho0();
    double sum = 0;
    for (label i = 0; i < size_; ++i) {
        const auto k = static_cast<std::size_t>(i);
        sum += (field ? rho[k] : r0) * profile_[k] * mag(g[static_cast<std::size_t>(start_ + i)]);
    }
    const scalar total = parallel::sum(static_cast<scalar>(sum));
    const scalar avgU = (meanVelocity_ ? area_ : scalar(1)) * Q / total;
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    const scalar* pr = profileDev_.data();
    Vec3* rv = refValue().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            rv[i] = m.Sf[f] * (-avgU * pr[i] / m.magSf[f]);
        });
}

void FlowRateInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (profiled_) {
        if (size_ == 0 && !parallel::active()) return;
        profileUpdate(flowRate_->value(ctx_.registry().time()));
        return;
    }
    // The extrapolated profile needs a sum over the whole patch, so every
    // processor computes it, also those without faces of the patch.
    if (size_ == 0 && !parallel::active()) return;
    const scalar Q = flowRate_->value(ctx_.registry().time());
    const FvMeshView m = ctx_.mesh().view();
    const bool field = hasDensityField();
    const scalar* rhof = field ? densityField() : nullptr;
    const scalar r0 = field ? scalar(1) : rho0();
    // Every processor takes part in the sums of a decomposed run.
    const scalar rhoArea = field ? rhoAreaSum(m, start_, size_, rhof, r0) : r0 * area_;
    if (extrapolate_) {
        if (!args.internal) return;
        extrapolatedProfile(m, start_, size_, static_cast<const Vec3*>(args.internal), Q, rhof, r0, rhoArea,
                            refValue().data());
    } else {
        if (size_ == 0) return;
        uniformNormalKernel(m, start_, size_, -Q / rhoArea, refValue().data());
    }
}

// ------------------------------------------------- flowRateOutletVelocity
FlowRateOutletVelocityPatchField::FlowRateOutletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                   const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "flowRateOutletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "flowRateOutletVelocity");
    const std::string& pn = patchName(ctx, patchi);
    if (d.found("volumetricFlowRate")) {
        flowRate_ = Function1<scalar>::New("volumetricFlowRate", d);
    } else if (d.found("massFlowRate")) {
        flowRate_ = Function1<scalar>::New("massFlowRate", d);
        // The density: the registered field named by `rho` (default rho),
        // else the constant rhoOutlet; `rho none`: no density.
        rhoName_ = word(d, "rho", "rho");
        mass_ = rhoName_ != "none";
        rhoOutlet_ = static_cast<scalar>(d.getOrDefault<double>("rhoOutlet", -1));
        deferred_ = mass_ && rhoOutlet_ < 0 && !ctx.registry().scalarField(rhoName_);
    } else {
        throw std::runtime_error("patch " + pn + ": flowRateOutletVelocity needs volumetricFlowRate or massFlowRate");
    }
    d.found("rhoOutlet");  // only used with massFlowRate
    // The file's value entry, also an empty list (a processor without faces of
    // the patch): every processor must agree, the update takes part in sums.
    fileValue_ = d.found("value");
    area_ = patchArea(ctx, patchi);
}

void FlowRateOutletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 && !parallel::active()) return;
    if (!args.internal) return;
    const FvMeshView m = ctx_.mesh().view();
    const Vec3* Ui = static_cast<const Vec3*>(args.internal);
    const scalar Q = flowRate_->value(ctx_.registry().time());
    if (!mass_) {
        outletProfile(m, start_, size_, Ui, Q, area_, refValue().data());
        return;
    }
    const bool field = ctx_.registry().scalarField(rhoName_) != nullptr;
    if (!field && rhoOutlet_ < 0) {
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": flowRateOutletVelocity did not find the density field " + rhoName_ +
                                 " and has no rhoOutlet");
    }
    const scalar* rhof = field && size_ > 0 ? patchValues(rhoName_) : nullptr;
    const scalar r0 = field ? scalar(1) : rhoOutlet_;
    const scalar rhoArea = rhoAreaSum(m, start_, size_, rhof, r0);
    outletProfile(m, start_, size_, Ui, Q, rhoArea, refValue().data(), true, rhof, r0);
}

// ----------------------------------------------- interstitialInletVelocity
InterstitialInletVelocityPatchField::InterstitialInletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                         const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "interstitialInletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "interstitialInletVelocity");
    if (!d.found("inletVelocity")) {
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": interstitialInletVelocity needs inletVelocity");
    }
    const std::vector<Vec3> v = readPatchValues<Vec3>(d, "inletVelocity", size_);
    uniformInlet_ = v.size() == 1;
    inlet_.assign(v);
    alphaName_ = word(d, "alpha", "alpha");
    (void)word(d, "phi", "phi");  // the flux name is not used by the condition
}

void InterstitialInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& /*args*/) {
    if (size_ == 0 || !ctx_.registry().scalarField(alphaName_)) return;
    const scalar* a = patchValues(alphaName_);
    const Vec3* in = inlet_.data();
    const bool uni = uniformInlet_;
    Vec3* r = refValue().data();
    parallel_for(size_, VELA_LAMBDA(label k) { r[k] = (uni ? in[0] : in[k]) / a[k]; });
}

// ------------------------------------ variableHeightFlowRateInletVelocity
namespace {
PatchFieldSpec<Vec3> mixedStart(PatchFieldSpec<Vec3> s) {
    // mixedFvPatchField dictionary constructors: refValue 0, refGradient 0,
    // valueFraction 0.
    s.refValue = {Vec3{0, 0, 0}};
    s.refGradient = {Vec3{0, 0, 0}};
    s.valueFraction = {scalar(0)};
    return s;
}
VELA_HD inline scalar clamp01(scalar a, scalar lo, scalar hi) { return a < lo ? lo : (a > hi ? hi : a); }
}  // namespace

VariableHeightFlowRateInletVelocityPatchField::VariableHeightFlowRateInletVelocityPatchField(
    const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec),
                            "variableHeightFlowRateInletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "variableHeightFlowRateInletVelocity");
    const std::string& pn = patchName(ctx, patchi);
    if (!d.found("flowRate"))
        throw std::runtime_error("patch " + pn + ": variableHeightFlowRateInletVelocity needs flowRate");
    if (!d.found("alpha"))
        throw std::runtime_error("patch " + pn + ": variableHeightFlowRateInletVelocity needs alpha");
    flowRate_ = Function1<scalar>::New("flowRate", d);
    alphaName_ = d.get<std::string>("alpha");
}

void VariableHeightFlowRateInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (!ctx_.registry().scalarField(alphaName_)) {
        if (size_ == 0 && parallel::active()) {
            // Still take part in the sum below on every processor.
        } else {
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": variableHeightFlowRateInletVelocity: no field " + alphaName_);
        }
    }
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    const scalar* a = size_ > 0 ? patchValues(alphaName_) : nullptr;
    const scalar local =
        size_ == 0
            ? scalar(0)
            : parallel_sum<scalar>(size_, VELA_LAMBDA(label i) { return m.magSf[start + i] * clamp01(a[i], 0, 1); });
    const scalar wetted = parallel::sum(local);
    if (size_ == 0) return;
    const scalar avgU = -flowRate_->value(ctx_.registry().time()) / wetted;
    Vec3* rv = refValue().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            rv[i] = (m.Sf[f] / m.magSf[f]) * avgU * clamp01(a[i], 0, 1);
        });
}

// ------------------------------------------------ outletPhaseMeanVelocity
OutletPhaseMeanVelocityPatchField::OutletPhaseMeanVelocityPatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::mixed, mixedStart(spec), "outletPhaseMeanVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "outletPhaseMeanVelocity");
    const std::string& pn = patchName(ctx, patchi);
    // OpenFOAM Foundation (v10+) names it UnMean, a Function1 of time.
    if (!d.found("Umean") && !d.found("UnMean"))
        throw std::runtime_error("patch " + pn + ": outletPhaseMeanVelocity needs Umean (or UnMean)");
    if (!d.found("alpha")) throw std::runtime_error("patch " + pn + ": outletPhaseMeanVelocity needs alpha");
    if (d.found("Umean"))
        Umean_ = static_cast<scalar>(d.get<double>("Umean"));
    else
        UnMeanFn_ = Function1<scalar>::New("UnMean", d);
    alphaName_ = d.get<std::string>("alpha");
}

void OutletPhaseMeanVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (!args.internal) {
        updated_ = false;
        return;
    }
    if (!ctx_.registry().scalarField(alphaName_))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": outletPhaseMeanVelocity: no field " +
                                 alphaName_);
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    const scalar* a = size_ > 0 ? patchValues(alphaName_) : nullptr;
    const Vec3* Ui = static_cast<const Vec3*>(args.internal);
    scalar s[2] = {0, 0};
    if (size_ > 0) {
        s[0] = parallel_sum<scalar>(
            size_, VELA_LAMBDA(label i) {
                const label f = start + i;
                return clamp01(a[i], 0, 1) * dot(m.Sf[f], Ui[m.owner[f]]);
            });
        s[1] = parallel_sum<scalar>(size_, VELA_LAMBDA(label i) { return clamp01(a[i], 0, 1) * m.magSf[start + i]; });
    }
    parallel::sum(s, 2);
    if (size_ == 0) return;
    const scalar Uzg = s[0] / s[1];
    const scalar Um = UnMeanFn_ ? UnMeanFn_->value(ctx_.registry().time()) : Umean_;
    const bool above = Uzg >= Um;
    const scalar w = above ? scalar(1) - Um / Uzg : scalar(1) - Uzg / Um;
    const scalar r = above ? scalar(0) : Um + Uzg;
    Vec3* rv = refValue().data();
    scalar* vf = valueFraction().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            rv[i] = r * (m.Sf[f] / m.magSf[f]);
            vf[i] = w;
        });
}

// ------------------------------------------------- surfaceNormalFixedValue
SurfaceNormalFixedValuePatchField::SurfaceNormalFixedValuePatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "surfaceNormalFixedValue") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "surfaceNormalFixedValue");
    if (!d.found("refValue")) {
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": surfaceNormalFixedValue needs refValue");
    }
    toDevice(normalValue_, readPatchValues<scalar>(d, "refValue", size_), size_);
    // ramp is OpenFOAM.com's; the Foundation releases never read it.
    if (!io::foundationLibraries() && d.found("ramp")) ramp_ = Function1<scalar>::New("ramp", d);
    const scalar r = ramp_ ? ramp_->value(ctx.registry().time()) : scalar(1);
    if (size_ > 0) normalScaledKernel(ctx.mesh().view(), start_, size_, normalValue_.data(), r, refValue().data());
}

void SurfaceNormalFixedValuePatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (!ramp_ || size_ == 0) return;
    normalScaledKernel(ctx_.mesh().view(), start_, size_, normalValue_.data(), ramp_->value(ctx_.registry().time()),
                       refValue().data());
}

// -------------------------------------------------------- fixedShearStress
FixedShearStressPatchField::FixedShearStressPatchField(const FvContext& ctx, label patchi,
                                                       const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "fixedShearStress") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "fixedShearStress");
    if (d.found("tau")) tau0_ = d.get<Vec3>("tau");
}

// ---------------------------------------------- host copies of patch data
namespace {
template <class V>
std::vector<V> hostRange(const V* p, label n) {
    std::vector<V> h(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(h.data(), p, sizeof(V) * static_cast<std::size_t>(n));
    return h;
}
}  // namespace

// ------------------------------------------------ phaseHydrostaticPressure
namespace {
PatchFieldSpec<scalar> phaseHydrostaticSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "phaseHydrostaticPressure");
    const scalar pRef = static_cast<scalar>(d.get<double>("pRefValue"));
    s.refValue = {pRef};
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(0)};
    if (s.value.empty()) s.value = {pRef};
    return s;
}
}  // namespace

namespace {
PatchFieldSpec<scalar> totalFlowRateSpec(const PatchFieldSpec<scalar>& spec) {
    PatchFieldSpec<scalar> s = spec;
    s.refValue = {scalar(1)};
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(0)};
    return s;
}
}  // namespace

TotalFlowRateAdvectiveDiffusivePatchField::TotalFlowRateAdvectiveDiffusivePatchField(const FvContext& ctx, label patchi,
                                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, totalFlowRateSpec(spec), "totalFlowRateAdvectiveDiffusive") {
    if (spec.dict) {
        phiName_ = word(*spec.dict, "phi", "phi");
        (void)word(*spec.dict, "rho", "none");  // read, not used by the condition
        massFluxFraction_ = static_cast<scalar>(spec.dict->getOrDefault<double>("massFluxFraction", 1.0));
    }
}

void TotalFlowRateAdvectiveDiffusivePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    const VolField<scalar>* alpha = reg.scalarField("thermo:alpha");
    const VolField<scalar>* alphat = reg.scalarField("alphat");
    if (!alpha)
        io::refuse("totalFlowRateAdvectiveDiffusive",
                   "patch " + patchName(ctx_, patchi_) +
                       ": totalFlowRateAdvectiveDiffusive needs a compressible solver with a turbulence model");
    if (size_ == 0) return;
    const scalar* phip = nullptr;
    if (args.phiBoundary && (!args.phiName || phiName_ == args.phiName)) {
        phip = args.phiBoundary + bstart_;
    } else {
        const SurfaceField<scalar>* phi = reg.surfaceScalar(phiName_);
        if (!phi)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": totalFlowRateAdvectiveDiffusive did not find the flux " + phiName_);
        phip = phi->values().data() + start_;
    }
    const scalar* a = alpha->boundary().data() + bstart_;
    const scalar* at = alphat ? alphat->boundary().data() + bstart_ : nullptr;
    if (at) {
        totalFlowRateKernel<true>(ctx_.mesh().view(), start_, size_, phip, a, at, massFluxFraction_, refValue().data(),
                                  refGrad().data(), valueFraction().data());
    } else {
        totalFlowRateKernel<false>(ctx_.mesh().view(), start_, size_, phip, a, a, massFluxFraction_, refValue().data(),
                                   refGrad().data(), valueFraction().data());
    }
}

// ------------------------------------------------- semiPermeableBaffle*
namespace {
PatchFieldSpec<scalar> semiPermeableSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    if (s.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) +
                                 ": semiPermeableBaffleMassFraction needs a value entry");
    s.refValue = {scalar(0)};
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(0)};
    return s;
}

void semiPermeablePhiYKernel(const FvMeshView m, label start, label n, scalar c, const label* nbrFaces, const scalar* Y,
                             scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            out[i] = c * m.magSf[f] * (Y[m.owner[f]] - Y[m.owner[nbrFaces[i]]]);
        });
}

void semiPermeableCoeffKernel(const FvMeshView m, label start, label bstart, label n, const scalar* phip,
                              const scalar* muEff, const scalar* phiY, scalar* rv, scalar* rg, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar AMuEff = m.magSf[f] * muEff[bstart + i];
            rv[i] = 0;
            vf[i] = phip[i] / (phip[i] - m.deltaCoeffs[f] * AMuEff);
            rg[i] = -phiY[i] / AMuEff;
        });
}

void semiPermeableVelocityKernel(const FvMeshView m, label start, label n, const scalar* sum, const scalar* rho,
                                 Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            rv[i] = nf * (sum[i] / (rho[i] * m.magSf[f]));
        });
}

void addInto(label n, const scalar* a, scalar* sum) {
    parallel_for(n, VELA_LAMBDA(label i) { sum[i] += a[i]; });
}
}  // namespace

SemiPermeableBaffleMassFractionPatchField::SemiPermeableBaffleMassFractionPatchField(const FvContext& ctx, label patchi,
                                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, semiPermeableSpec(ctx, patchi, spec),
                              "semiPermeableBaffleMassFraction") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "semiPermeableBaffleMassFraction");
    const std::string where = "patch " + patchName(ctx, patchi) + ": semiPermeableBaffleMassFraction";
    c_ = static_cast<scalar>(d.getOrDefault<double>("c", 0.0));
    phiName_ = word(d, "phi", "phi");
    // mappedPatchBase(p, NEARESTPATCHFACE, dict): the sample region and
    // patch, and an offset.
    const std::string mode = word(d, "sampleMode", "nearestPatchFace");
    if (mode != "nearestPatchFace")
        io::refuse("semiPermeableBaffleMassFraction", where + " with sampleMode " + mode + " (OpenFOAM ignores it)");
    const std::string region = word(d, "sampleRegion", "");
    if (!region.empty() && region != "region0")
        io::refuse("semiPermeableBaffleMassFraction", where + " sampling another region (" + region + ")");
    for (const char* k : {"offset", "offsets", "distance", "offsetMode"}) {
        if (d.found(k)) io::refuse("semiPermeableBaffleMassFraction", where + " with a sample offset");
    }
    if (d.found("coupleGroup"))
        io::refuse("semiPermeableBaffleMassFraction", where + " with a coupleGroup (samplePatch is supported)");
    samplePatch_ = word(d, "samplePatch", "");
    phiY_.resize(size_);
    // OpenFOAM looks the sample patch up only when c is not zero.
    if (c_ == scalar(0)) return;
    if (samplePatch_.empty()) throw std::runtime_error(where + " with c != 0 needs samplePatch");
    buildSampling();
}

void SemiPermeableBaffleMassFractionPatchField::buildSampling() {
    // The nearest face of the sample patch to each face centre (the patch
    // pairs of createBaffles coincide).
    const auto& patches = ctx_.patches();
    const Patch* sp = nullptr;
    for (const Patch& q : patches)
        if (q.name == samplePatch_) sp = &q;
    if (!sp)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": samplePatch " + samplePatch_ + " not found");
    const auto& Cf = ctx_.mesh().hostGeometry().faceCentres;
    const Patch& p = patches[patchi_];
    bool remote = false;
    std::vector<label> nbr(static_cast<std::size_t>(p.size), -1);
    for (label i = 0; i < p.size; ++i) {
        const Vec3 x = Cf[p.start + i];
        scalar best = std::numeric_limits<scalar>::max();
        for (label j = 0; j < sp->size; ++j) {
            const scalar d = magSqr(Cf[sp->start + j] - x);
            if (d < best) {
                best = d;
                nbr[static_cast<std::size_t>(i)] = sp->start + j;
            }
        }
        // Decomposed runs: the sampled face must be on this process. A
        // coincident face here (the other side of the same baffle) is the
        // nearest one anywhere, as OpenFOAM's global search would find.
        if (parallel::active()) {
            const scalar tol = scalar(1e-6) * mag(ctx_.mesh().hostGeometry().faceAreas[p.start + i]);
            if (nbr[static_cast<std::size_t>(i)] < 0 || best > tol) remote = true;
        }
    }
    if (parallel::active() && parallel::any(remote))
        io::refuse("semiPermeableBaffleMassFraction",
                   "patch " + patchName(ctx_, patchi_) +
                       ": semiPermeableBaffleMassFraction in a decomposed run with baffle sides on different "
                       "processors (keep each baffle on one processor or run the case serially)");
    nbrFaces_.assign(nbr);
}

void SemiPermeableBaffleMassFractionPatchField::phiY(const scalar* Y, scalar* out) const {
    if (size_ == 0) return;
    if (c_ == scalar(0)) {
        parallel_for(size_, VELA_LAMBDA(label i) { out[i] = 0; });
        return;
    }
    semiPermeablePhiYKernel(ctx_.mesh().view(), start_, size_, c_, nbrFaces_.data(), Y, out);
}

void SemiPermeableBaffleMassFractionPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (!reg.boundaryMuEff())
        io::refuse("semiPermeableBaffleMassFraction",
                   "patch " + patchName(ctx_, patchi_) +
                       ": semiPermeableBaffleMassFraction needs a compressible solver with a turbulence model");
    if (size_ == 0 || !args.internal) return;
    const scalar* phip = nullptr;
    if (args.phiBoundary && (!args.phiName || phiName_ == args.phiName)) {
        phip = args.phiBoundary + bstart_;
    } else {
        const SurfaceField<scalar>* phi = reg.surfaceScalar(phiName_);
        if (!phi)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": semiPermeableBaffleMassFraction did not find the flux " + phiName_);
        phip = phi->values().data() + start_;
    }
    const Array<scalar> muEff = reg.boundaryMuEff()();
    phiY(static_cast<const scalar*>(args.internal), phiY_.data());
    semiPermeableCoeffKernel(ctx_.mesh().view(), start_, bstart_, size_, phip, muEff.data(), phiY_.data(),
                             refValue().data(), refGrad().data(), valueFraction().data());
}

SemiPermeableBaffleVelocityPatchField::SemiPermeableBaffleVelocityPatchField(const FvContext& ctx, label patchi,
                                                                             const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, spec, "semiPermeableBaffleVelocity") {
    if (spec.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) +
                                 ": semiPermeableBaffleVelocity needs a value entry");
    if (spec.dict) rhoName_ = word(*spec.dict, "rho", "rho");
    sum_.resize(size_);
    part_.resize(size_);
}

void SemiPermeableBaffleVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    const FieldRegistry& reg = ctx_.registry();
    const std::string where = "patch " + patchName(ctx_, patchi_) + ": semiPermeableBaffleVelocity";
    if (!reg.speciesFields())
        io::refuse("semiPermeableBaffleVelocity", where + " needs a multi-component thermodynamic model");
    const VolField<scalar>* rho = reg.scalarField(rhoName_);
    if (!rho) throw std::runtime_error(where + " did not find the density " + rhoName_);
    const std::vector<const VolField<scalar>*> Y = reg.speciesFields()();
    if (size_ > 0) fillArray(sum_, size_, scalar(0));
    for (const VolField<scalar>* y : Y) {
        const auto* bc = dynamic_cast<const SemiPermeableBaffleMassFractionPatchField*>(&y->patchField(patchi_));
        if (!bc)
            throw std::runtime_error("The mass-fraction condition on patch " + patchName(ctx_, patchi_) +
                                     " is not of type semiPermeableBaffleMassFraction.");
        if (size_ == 0) continue;
        bc->phiY(y->internal().data(), part_.data());
        addInto(size_, part_.data(), sum_.data());
    }
    if (size_ == 0) return;
    semiPermeableVelocityKernel(ctx_.mesh().view(), start_, size_, sum_.data(), rho->boundary().data() + bstart_,
                                refValue().data());
}

// ---------------------------------------- OpenFOAM 13 specieTransfer*
namespace {
// The snGrad of field f on patch patchi, into out (patch size): from the
// face values where the condition's snGrad is (value - cell) deltaCoeffs,
// otherwise the condition's own.
void patchSnGrad(const FvContext& ctx, const VolField<scalar>& f, label patchi, scalar* out) {
    const PatchField<scalar>& pf = f.patchField(patchi);
    const label n = pf.size(), s0 = pf.start(), b0 = pf.boundaryStart();
    if (n == 0) return;
    const FvMeshView m = ctx.mesh().view();
    if (pf.snGradFromValue()) {
        const scalar* c = f.internal().data();
        const scalar* b = f.boundary().data();
        parallel_for(
            n, VELA_LAMBDA(label k) {
                const label fi = s0 + k;
                out[k] = (b[b0 + k] - c[m.owner[fi]]) * m.deltaCoeffs[fi];
            });
        return;
    }
    Array<scalar> full(static_cast<std::size_t>(ctx.nBoundaryFaces()));
    pf.snGrad(f.internal().data(), full.data());
    const scalar* g = full.data();
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = g[b0 + k]; });
}

void specieTransferPhiYpKernel(const FvMeshView m, label start, label bstart, label nInt, label n, scalar c,
                               const label* nbrFaces, const scalar* D, const scalar* Y, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i, g = nbrFaces[i];
            const scalar DDelta = D[bstart + i] * m.deltaCoeffs[f];
            const scalar nbrDDelta = D[g - nInt] * m.deltaCoeffs[g];
            out[i] = m.magSf[f] / (1 / c + 1 / DDelta + 1 / nbrDDelta) * (Y[m.owner[f]] - Y[m.owner[g]]);
        });
}

void specieTransferYCoeffKernel(const FvMeshView m, label start, label bstart, label n, const scalar* phip,
                                const scalar* uPhip, const scalar* D, const scalar* phiYp, const scalar* sg,
                                const scalar* Yb, scalar* rv, scalar* rg, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i;
            const scalar ADEff = m.magSf[f] * D[b];
            const scalar j = -(D[b] * sg[i]);
            const scalar phiY = phiYp[i] - ADEff * sg[i] - m.magSf[f] * j;
            vf[i] = phip[i] / (phip[i] - m.deltaCoeffs[f] * ADEff);
            rv[i] = Yb[b];
            rg[i] = phip[i] * (Yb[b] - phiY / uPhip[i]) / ADEff;
        });
}

void specieTransferUKernel(const FvMeshView m, label start, label bstart, label n, const scalar* phip,
                           const scalar* rho, const Vec3* Ub, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 U = Ub[b];
            // (I - sqr(nf)) & U + nf*phip/(rho magSf)
            const scalar xx = 1 - nf.x * nf.x, xy = -(nf.x * nf.y), xz = -(nf.x * nf.z);
            const scalar yy = 1 - nf.y * nf.y, yz = -(nf.y * nf.z), zz = 1 - nf.z * nf.z;
            const Vec3 t{xx * U.x + xy * U.y + xz * U.z, xy * U.x + yy * U.y + yz * U.z,
                         xz * U.x + yz * U.y + zz * U.z};
            const scalar d = rho[b] * m.magSf[f];
            rv[i] = Vec3{t.x + nf.x * phip[i] / d, t.y + nf.y * phip[i] / d, t.z + nf.z * phip[i] / d};
        });
}

void specieTransferHeKernel(const FvMeshView m, label start, label bstart, label n, const scalar* phip,
                            const scalar* uPhip, const scalar* alphaEff, const scalar* hb, const scalar* hsg,
                            const scalar* q, const scalar* phiHe, scalar* vf, scalar* rv, scalar* rg) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i, b = bstart + i;
            const scalar A = m.magSf[f] * alphaEff[b];
            const scalar phiH = phiHe[i] - A * hsg[i] - m.magSf[f] * q[i];
            vf[i] = phip[i] / (phip[i] - m.deltaCoeffs[f] * A);
            rv[i] = hb[b];
            rg[i] = phip[i] * (hb[b] - phiH / uPhip[i]) / A;
        });
}

const scalar* specieTransferFlux(const FvContext& ctx, label patchi, const PatchUpdateArgs* args,
                                 const std::string& phiName, const char* type) {
    const label s0 = ctx.patches()[patchi].start, b0 = s0 - ctx.nInternalFaces();
    if (args && args->phiBoundary && (!args->phiName || phiName == args->phiName)) return args->phiBoundary + b0;
    const SurfaceField<scalar>* phi = ctx.registry().surfaceScalar(phiName);
    if (!phi)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " did not find the flux " + phiName);
    return phi->values().data() + s0;
}

const FieldRegistry::BoundaryArrayFn& needBoundaryArray(const FvContext& ctx, label patchi, const char* name,
                                                        const char* type) {
    const FieldRegistry::BoundaryArrayFn* f = ctx.registry().boundaryArray(name);
    if (!f)
        io::refuse(type, "patch " + patchName(ctx, patchi) + ": " + type +
                             " needs a multicomponent fluid with a thermophysical transport model");
    return *f;
}

// sum_i phiYp_i on patch patchi, over all species (their conditions must
// all be specieTransfer mass fractions), into sum (patch size).
void specieTransferSum(const FvContext& ctx, label patchi, Array<scalar>& sum) {
    const FieldRegistry& reg = ctx.registry();
    const label n = ctx.patches()[patchi].size;
    fillArray(sum, n, scalar(0));
    if (!reg.speciesFields())
        io::refuse("specieTransferVelocity",
                   "patch " + patchName(ctx, patchi) + " needs a multi-component thermodynamic model");
    for (const VolField<scalar>* y : reg.speciesFields()()) {
        const auto* bc = dynamic_cast<const SpecieTransferMassFraction13PatchField*>(&y->patchField(patchi));
        if (!bc)
            throw std::runtime_error("The mass-fraction condition on patch " + patchName(ctx, patchi) +
                                     " is not of type semiPermeableBaffleMassFraction.");
        if (n == 0) continue;
        addInto(n, bc->phiYp(y->internal().data()).data(), sum.data());
    }
}
}  // namespace

SpecieTransferMassFraction13PatchField::SpecieTransferMassFraction13PatchField(const FvContext& ctx, label patchi,
                                                                               const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, semiPermeableSpec(ctx, patchi, spec),
                              "semiPermeableBaffleMassFraction") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "semiPermeableBaffleMassFraction");
    const std::string where = "patch " + patchName(ctx, patchi) + ": semiPermeableBaffleMassFraction";
    c_ = static_cast<scalar>(d.getOrDefault<double>("c", 0.0));
    phiName_ = word(d, "phi", "phi");
    UName_ = word(d, "U", "U");
    // OpenFOAM 14 tutorials keep a neighbourPatch entry here; OpenFOAM maps
    // through the mapped patch of the mesh and does not read it.
    if (io::foundationVersion() >= 14)
        if (const io::Entry* e = d.findEntry("neighbourPatch")) e->markUsed();
    const std::string property = word(d, "property", "massFraction");
    if (property != "massFraction") io::refuse("semiPermeableBaffleMassFraction", where + " with property " + property);
    phiYp_.resize(size_);
    if (c_ == scalar(0)) return;
    const auto& patches = ctx.patches();
    const Patch& p = patches[patchi];
    if (p.type != "mappedWall" && p.type != "mappedPatch") throw std::runtime_error(where + " needs a mapped patch");
    const PatchMapping& mp = p.mapping;
    if (!mp.sampleRegion.empty() && mp.sampleRegion != "region0")
        io::refuse("semiPermeableBaffleMassFraction", where + " sampling another region (" + mp.sampleRegion + ")");
    const Patch* sp = nullptr;
    for (const Patch& q : patches)
        if (q.name == mp.samplePatch) sp = &q;
    if (!sp) throw std::runtime_error(where + ": neighbour patch " + mp.samplePatch + " not found");
    // The patches of createBaffles coincide: the nearest neighbour face.
    const auto& Cf = ctx.mesh().hostGeometry().faceCentres;
    std::vector<label> nbr(static_cast<std::size_t>(p.size), -1);
    bool remote = false;
    for (label i = 0; i < p.size; ++i) {
        const Vec3 x = Cf[p.start + i];
        scalar best = std::numeric_limits<scalar>::max();
        for (label j = 0; j < sp->size; ++j) {
            const scalar dd = magSqr(Cf[sp->start + j] - x);
            if (dd < best) {
                best = dd;
                nbr[static_cast<std::size_t>(i)] = sp->start + j;
            }
        }
        // Decomposed runs: only a coincident face on this process (the
        // other side of the same baffle), which a global search would find.
        if (parallel::active() && (nbr[static_cast<std::size_t>(i)] < 0 ||
                                   best > scalar(1e-6) * mag(ctx.mesh().hostGeometry().faceAreas[p.start + i])))
            remote = true;
    }
    if (parallel::active() && parallel::any(remote))
        io::refuse("semiPermeableBaffleMassFraction",
                   where +
                       " in a decomposed run with baffle sides on different processors (keep each baffle on "
                       "one processor or run the case serially)");
    nbrFaces_.assign(nbr);
}

const Array<scalar>& SpecieTransferMassFraction13PatchField::phiYp(const scalar* Y) const {
    const double t = ctx_.registry().time();
    if (phiYpSet_ && phiYpTime_ == t) return phiYp_;
    phiYpSet_ = true;
    phiYpTime_ = t;
    if (size_ == 0) return phiYp_;
    if (c_ == scalar(0)) {
        fillArray(phiYp_, size_, scalar(0));
        return phiYp_;
    }
    const Array<scalar> D = needBoundaryArray(ctx_, patchi_, "DEff", "semiPermeableBaffleMassFraction")(0);
    specieTransferPhiYpKernel(ctx_.mesh().view(), start_, bstart_, ctx_.nInternalFaces(), size_, c_, nbrFaces_.data(),
                              D.data(), Y, phiYp_.data());
    return phiYp_;
}

void SpecieTransferMassFraction13PatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 || !args.internal || !args.boundary) return;
    const FieldRegistry& reg = ctx_.registry();
    const scalar* phip = specieTransferFlux(ctx_, patchi_, &args, phiName_, "semiPermeableBaffleMassFraction");
    const VolField<Vec3>* U = reg.vectorField(UName_);
    if (!U || !dynamic_cast<const SpecieTransferVelocity13PatchField*>(&U->patchField(patchi_)))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": semiPermeableBaffleMassFraction needs a specieTransferVelocity condition on " +
                                 UName_);
    Array<scalar> uPhip(static_cast<std::size_t>(size_));
    specieTransferSum(ctx_, patchi_, uPhip);
    // This field: the species field whose condition this is.
    const VolField<scalar>* Y = nullptr;
    for (const VolField<scalar>* y : reg.speciesFields()())
        if (&y->patchField(patchi_) == this) Y = y;
    if (!Y) throw std::logic_error("semiPermeableBaffleMassFraction: field not among the species");
    Array<scalar> sg(static_cast<std::size_t>(size_));
    patchSnGrad(ctx_, *Y, patchi_, sg.data());
    const Array<scalar> D = needBoundaryArray(ctx_, patchi_, "DEff", "semiPermeableBaffleMassFraction")(0);
    const Array<scalar>& phiY = phiYp(static_cast<const scalar*>(args.internal));
    specieTransferYCoeffKernel(ctx_.mesh().view(), start_, bstart_, size_, phip, uPhip.data(), D.data(), phiY.data(),
                               sg.data(), static_cast<const scalar*>(args.boundary), refValue().data(),
                               refGrad().data(), valueFraction().data());
}

SpecieTransferVelocity13PatchField::SpecieTransferVelocity13PatchField(const FvContext& ctx, label patchi,
                                                                       const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, spec, "specieTransferVelocity") {
    if (spec.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": specieTransferVelocity needs a value entry");
    if (spec.dict) {
        phiName_ = word(*spec.dict, "phi", "phi");
        rhoName_ = word(*spec.dict, "rho", "rho");
    }
}

Array<scalar> SpecieTransferVelocity13PatchField::phip() const {
    Array<scalar> sum(static_cast<std::size_t>(size_));
    specieTransferSum(ctx_, patchi_, sum);
    return sum;
}

void SpecieTransferVelocity13PatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const VolField<scalar>* rho = ctx_.registry().scalarField(rhoName_);
    if (!rho)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": specieTransferVelocity did not find " +
                                 rhoName_);
    const Array<scalar> sum = phip();
    if (size_ == 0 || !args.boundary) return;
    specieTransferUKernel(ctx_.mesh().view(), start_, bstart_, size_, sum.data(), rho->boundary().data(),
                          static_cast<const Vec3*>(args.boundary), refValue().data());
}

const scalar* SpecieTransferVelocity13PatchField::flux() const {
    return specieTransferFlux(ctx_, patchi_, nullptr, phiName_, "specieTransferVelocity");
}

void SpecieTransferVelocity13PatchField::valueInternalCoeffs(Vec3* out) const {
    if (size_ == 0) return;
    // Inflow: fixed value; outflow (phi >= 0): fixed gradient.
    const scalar* phi = flux();
    const label b0 = bstart_;
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const scalar w = phi[i] >= 0 ? scalar(1) : scalar(0);
            out[b0 + i] = Vec3{w, w, w};
        });
}

void SpecieTransferVelocity13PatchField::valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary,
                                                             Vec3* out) const {
    if (size_ == 0) return;
    const scalar* phi = flux();
    const label b0 = bstart_, s0 = start_;
    const FvMeshView m = ctx_.mesh().view();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const Vec3 U = boundary[b0 + i];
            out[b0 + i] = phi[i] >= 0 ? U - internal[m.owner[s0 + i]] : U;
        });
}

SpecieTransferTemperature13PatchField::SpecieTransferTemperature13PatchField(const FvContext& ctx, label patchi,
                                                                             const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, semiPermeableSpec(ctx, patchi, spec),
                              "specieTransferTemperature") {
    if (spec.dict) {
        phiName_ = word(*spec.dict, "phi", "phi");
        UName_ = word(*spec.dict, "U", "U");
    }
    heVf_.resize(size_);
    heRv_.resize(size_);
    heRg_.resize(size_);
    if (size_ > 0) {
        fillArray(heVf_, size_, scalar(0));
        fillArray(heRv_, size_, scalar(0));
        fillArray(heRg_, size_, scalar(0));
    }
}

void SpecieTransferTemperature13PatchField::assign(const scalar* values, scalar* boundary) const {
    PatchField<scalar>::assign(values, boundary);
}

void SpecieTransferTemperature13PatchField::evaluate(const scalar*, scalar*) const {}

void SpecieTransferTemperature13PatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const FieldRegistry& reg = ctx_.registry();
    const char* type = "specieTransferTemperature";
    const scalar* phip = specieTransferFlux(ctx_, patchi_, &args, phiName_, type);
    const VolField<Vec3>* U = reg.vectorField(UName_);
    if (!U || !dynamic_cast<const SpecieTransferVelocity13PatchField*>(&U->patchField(patchi_)))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": specieTransferTemperature needs a specieTransferVelocity condition on " + UName_);
    const VolField<scalar>* he = reg.scalarField("thermo:he");
    const VolField<scalar>* T = reg.scalarField("T");
    if (!he || !T) io::refuse(type, "patch " + patchName(ctx_, patchi_) + " needs a fluid thermo");
    const label n = size_, b0 = bstart_;
    Array<scalar> uPhip(static_cast<std::size_t>(n)), hsg(static_cast<std::size_t>(n)),
        Tsg(static_cast<std::size_t>(n)), q(static_cast<std::size_t>(n)), phiHe(static_cast<std::size_t>(n)),
        hGradY(static_cast<std::size_t>(n)), sg(static_cast<std::size_t>(n));
    specieTransferSum(ctx_, patchi_, uPhip);
    patchSnGrad(ctx_, *he, patchi_, hsg.data());
    patchSnGrad(ctx_, *T, patchi_, Tsg.data());
    const Array<scalar> alphaEff = needBoundaryArray(ctx_, patchi_, "alphaEff", type)(0);
    const Array<scalar> kappaEff = needBoundaryArray(ctx_, patchi_, "kappaEff", type)(0);
    const Array<scalar> D = needBoundaryArray(ctx_, patchi_, "DEff", type)(0);
    const auto& hei = needBoundaryArray(ctx_, patchi_, "hei", type);
    const auto& hsi = needBoundaryArray(ctx_, patchi_, "hsi", type);
    fillArray(phiHe, n, scalar(0));
    fillArray(hGradY, n, scalar(0));
    const std::vector<const VolField<scalar>*> Y = reg.speciesFields()();
    for (std::size_t i = 0; i < Y.size(); ++i) {
        const auto* bc = dynamic_cast<const SpecieTransferMassFraction13PatchField*>(&Y[i]->patchField(patchi_));
        if (!bc)
            throw std::runtime_error("The mass-fraction condition on patch " + patchName(ctx_, patchi_) +
                                     " is not of type semiPermeableBaffleMassFraction.");
        const Array<scalar> he_i = hei(static_cast<label>(i));
        const Array<scalar> hs_i = hsi(static_cast<label>(i));
        patchSnGrad(ctx_, *Y[i], patchi_, sg.data());
        const scalar* py = bc->phiYp(Y[i]->internal().data()).data();
        const scalar* a = he_i.data();
        const scalar* hs = hs_i.data();
        const scalar* s = sg.data();
        scalar* ph = phiHe.data();
        scalar* hg = hGradY.data();
        parallel_for(
            n, VELA_LAMBDA(label k) {
                ph[k] += py[k] * a[b0 + k];
                hg[k] += hs[b0 + k] * s[k];
            });
    }
    {
        // q = -kappaEff snGrad(T) - DEff sum_i hsi snGrad(Yi)
        const scalar* ke = kappaEff.data();
        const scalar* ts = Tsg.data();
        const scalar* d = D.data();
        const scalar* hg = hGradY.data();
        scalar* qq = q.data();
        parallel_for(
            n, VELA_LAMBDA(label k) {
                scalar v = -(ke[b0 + k] * ts[k]);
                v -= d[b0 + k] * hg[k];
                qq[k] = v;
            });
    }
    specieTransferHeKernel(ctx_.mesh().view(), start_, bstart_, n, phip, uPhip.data(), alphaEff.data(),
                           he->boundary().data(), hsg.data(), q.data(), phiHe.data(), heVf_.data(), heRv_.data(),
                           heRg_.data());
    markCoeffsSet();
}

// --------------------------------------------------------- mappedFlowRate
MappedFlowRatePatchField::MappedFlowRatePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "mappedFlowRate") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "mappedFlowRate");
    nbrPhiName_ = word(d, "nbrPhi", "phi");
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "rho");
}

void MappedFlowRatePatchField::updateCoeffs(const PatchUpdateArgs&) {
    const FieldRegistry& reg = ctx_.registry();
    if (!reg.mappedFlux())
        io::refuse("mappedFlowRate", "patch " + patchName(ctx_, patchi_) +
                                         ": mappedFlowRate needs a coupled region that provides " + nbrPhiName_);
    if (size_ == 0) return;
    const std::vector<double> q = reg.mappedFlux()(patchi_, nbrPhiName_);
    nbrPhi_.assign(std::vector<scalar>(q.begin(), q.end()));
    const bool mass = reg.massFlux(phiName_);
    if (mass && !reg.scalarField(rhoName_))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": mappedFlowRate did not find the density " +
                                 rhoName_);
    if (mass)
        mappedFlowRateKernel<true>(ctx_.mesh().view(), start_, size_, nbrPhi_.data(), patchValues(rhoName_),
                                   refValue().data());
    else
        mappedFlowRateKernel<false>(ctx_.mesh().view(), start_, size_, nbrPhi_.data(), nullptr, refValue().data());
}

// ------------------------------------------- filmPyrolysisVelocityCoupled
FilmPyrolysisVelocityPatchField::FilmPyrolysisVelocityPatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "filmPyrolysisVelocityCoupled") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "filmPyrolysisVelocityCoupled");
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "rho");
}

void FilmPyrolysisVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    const FieldRegistry& reg = ctx_.registry();
    // As v1912: nothing before the film and pyrolysis models exist.
    if (!reg.filmPatchData() || !reg.mappedFlux()) return;
    // (collective in a decomposed run: also on processors without its faces)
    const std::vector<double> alpha = reg.filmPatchData()(patchi_, "alpha");
    const std::vector<double> Us = reg.filmPatchData()(patchi_, "Us");
    if (size_ == 0) return;
    std::vector<double> phi = reg.mappedFlux()(patchi_, "phiGas");
    if (reg.massFlux(phiName_)) {
        const VolField<scalar>* rho = reg.scalarField(rhoName_);
        if (!rho)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": filmPyrolysisVelocityCoupled did not find the density " + rhoName_);
        const std::vector<scalar> rb = rho->boundaryToHost();
        for (label j = 0; j < size_; ++j) phi[static_cast<std::size_t>(j)] /= rb[static_cast<std::size_t>(bstart_ + j)];
    }
    const std::vector<Vec3>& Sf = ctx_.mesh().hostGeometry().faceAreas;
    std::vector<Vec3> v(static_cast<std::size_t>(size_));
    for (label j = 0; j < size_; ++j) {
        const std::size_t k = static_cast<std::size_t>(j);
        const Vec3 S = Sf[static_cast<std::size_t>(start_ + j)];
        const scalar magSf = mag(S);
        const Vec3 nf = S / magSf;
        const scalar UAve = static_cast<scalar>(-phi[k]) / magSf;
        const scalar a = static_cast<scalar>(alpha[k]);
        const Vec3 uf{static_cast<scalar>(Us[3 * k]), static_cast<scalar>(Us[3 * k + 1]),
                      static_cast<scalar>(Us[3 * k + 2])};
        v[k] = a * uf + ((scalar(1) - a) * UAve) * nf;
    }
    refValue().assign(v);
}

PhaseHydrostaticPressurePatchField::PhaseHydrostaticPressurePatchField(const FvContext& ctx, label patchi,
                                                                       const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, phaseHydrostaticSpec(ctx, patchi, spec),
                              "phaseHydrostaticPressure") {
    const io::Dictionary& d = *spec.dict;
    alphaName_ = word(d, "phaseFraction", "alpha");
    rho_ = d.get<double>("rho");
    pRefValue_ = d.get<double>("pRefValue");
    pRefPoint_ = d.get<Vec3>("pRefPoint");
    if (const io::Entry* e = d.findEntry("patchType")) e->markUsed();
}

void PhaseHydrostaticPressurePatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const FieldRegistry& reg = ctx_.registry();
    const VolField<scalar>* alpha = reg.scalarField(alphaName_);
    if (!alpha)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": phaseHydrostaticPressure: no field " +
                                 alphaName_);
    if (!reg.hasGravity())
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": phaseHydrostaticPressure needs gravity");
    const Vec3 g = reg.gravity();
    const scalar ref = static_cast<scalar>(pRefValue_), rho = static_cast<scalar>(rho_);
    const scalar gRef = dot(g, pRefPoint_);
    const scalar* a = alpha->boundary().data() + bstart_;
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    scalar* vf = valueFraction().data();
    scalar* rv = refValue().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const scalar x = a[i];
            vf[i] = x < scalar(0) ? scalar(0) : (x > scalar(1) ? scalar(1) : x);
            rv[i] = ref + rho * (dot(g, m.Cf[start + i]) - gRef);
        });
}

// ------------------------------------------------ outletMachNumberPressure
OutletMachNumberPressurePatchField::OutletMachNumberPressurePatchField(const FvContext& ctx, label patchi,
                                                                       const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, spec, "outletMachNumberPressure"),
      fieldName_(spec.fieldName) {
    const std::string t = "outletMachNumberPressure";
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, t);
    if (spec.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs value");
    M_ = d.getOrDefault<double>("M", 0);
    pBack_ = d.get<double>("pBack");
    c1_ = d.getOrDefault<double>("c1", 0);
    A1_ = d.getOrDefault<double>("A1", 0);
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "rho");
    UName_ = word(d, "U", "U");
    choked_ = d.get<bool>("choked");
    relax_ = d.getOrDefault<double>("relax", 0);
    if (choked_ && !(M_ > 0))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + ": M must be positive when choked");
    if (!choked_ && (A1_ == 0 || c1_ == 0))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t +
                                 ": A1 and c1 are needed when not choked");
}

void OutletMachNumberPressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    (void)args;
    const std::string t = "outletMachNumberPressure";
    const FieldRegistry& reg = ctx_.registry();
    const VolField<Vec3>* U = reg.vectorField(UName_);
    const VolField<scalar>* rho = reg.scalarField(rhoName_);
    const auto& thermo = reg.thermoPatchCp();
    // Before the solver has set up the fields (construction): the value as
    // read.
    if (!U || !rho || !thermo || !reg.surfaceScalar(phiName_)) return;
    if (!reg.massFlux(phiName_))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": " + t + ": phi is not a mass flux");
    const auto* pOld = static_cast<const scalar*>(reg.oldTimeBoundary(fieldName_));
    const auto* UOld = static_cast<const Vec3*>(reg.oldTimeBoundary(UName_));
    if (!pOld || !UOld)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": " + t +
                                 " needs the old-time p and U of a compressible solver");
    const label n = size_, b0 = bstart_;
    const std::vector<scalar> pb = hostRange(pOld + b0, n);
    const std::vector<Vec3> Ub = hostRange(U->boundary().data() + b0, n);
    const std::vector<Vec3> Ub0 = hostRange(UOld + b0, n);
    const std::vector<scalar> rb = hostRange(rho->boundary().data() + b0, n);
    const std::vector<double> gamma = thermo(patchi_, "gamma");
    const double nf = static_cast<double>(parallel::sum(static_cast<long long>(n)));
    double sumMb = 0;
    for (label i = 0; i < n; ++i) {
        const Vec3 u = Ub0[i] * scalar(relax_) + Ub[i] * scalar(1 - relax_);
        sumMb += mag(u) / std::sqrt(gamma[i] * pb[i] / rb[i]);
    }
    const double MbAvg = parallel::sum(static_cast<scalar>(sumMb)) / nf;
    std::vector<double> ptot(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i)
        ptot[i] = pb[i] * std::pow(1 + (gamma[i] - 1) / 2 * (MbAvg * MbAvg), gamma[i] / (gamma[i] - 1));
    double Mavg = M_;
    if (!choked_) {
        const std::vector<scalar> a = hostRange(ctx_.mesh().view().magSf + start_, n);
        double area = 0;
        for (scalar x : a) area += x;
        area = parallel::sum(static_cast<scalar>(area));
        double sumM = 0;
        for (label i = 0; i < n; ++i) {
            const double r = pBack_ / ptot[i], g = gamma[i];
            sumM += A1_ / (c1_ * area) * std::sqrt(2 / (g - 1) * (std::pow(r, 2 / g) - std::pow(r, (g + 1) / g)));
        }
        Mavg = parallel::sum(static_cast<scalar>(sumM)) / nf;
    }
    std::vector<scalar> pNew(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const double g = gamma[i];
        const double v = ptot[i] / std::pow(1 + (g - 1) / 2 * (Mavg * Mavg), g / (g - 1));
        pNew[i] = static_cast<scalar>(relax_ * pb[i] + (1 - relax_) * v);
    }
    if (n > 0) mem::copyHostToBackend(refValue().data(), pNew.data(), sizeof(scalar) * static_cast<std::size_t>(n));
}

void FixedShearStressPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const VolField<scalar>* nuEff = ctx_.registry().scalarField("turbulence:nuEff");
    if (!nuEff)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": fixedShearStress needs a momentum transport model (nuEff)");
    if (!args.internal) {
        updated_ = false;
        return;
    }
    const Vec3* Ui = static_cast<const Vec3*>(args.internal);
    const scalar* nb = nuEff->boundary().data();
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_, bstart = bstart_;
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    const Vec3 tau0 = tau0_;
    const Vec3 tauHat = tau0 / (mag(tau0) + rootVSmall);
    Vec3* rv = refValue().data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 Uc = Ui[m.owner[f]];
            const scalar c = scalar(1) / (m.deltaCoeffs[f] * nb[bstart + i]);
            rv[i] = tauHat * dot(tauHat, tau0 * c + Uc);
        });
}

// ---------------------------------------------------- rotatingWallVelocity
namespace {
void rotatingWallKernel(const FvMeshView m, label start, label n, Vec3 origin, Vec3 a, scalar omega, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 up = (-omega) * cross(m.Cf[f] - origin, a);
            rv[i] = up - nf * dot(nf, up);
        });
}
}  // namespace

RotatingWallVelocityPatchField::RotatingWallVelocityPatchField(const FvContext& ctx, label patchi,
                                                               const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "rotatingWallVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "rotatingWallVelocity");
    origin_ = d.get<Vec3>("origin");
    axis_ = d.get<Vec3>("axis");
    if (mag(axis_) == 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": rotatingWallVelocity axis is zero");
    omega_ = Function1<scalar>::New("omega", d);
}

void RotatingWallVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    rotatingWallKernel(ctx_.mesh().view(), start_, size_, origin_, axis_ / mag(axis_),
                       omega_->value(ctx_.registry().time()), refValue().data());
}

// ------------------------------------------------ translatingWallVelocity
namespace {
void translatingWallKernel(const FvMeshView m, label start, label n, Vec3 U, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            rv[i] = U - nf * dot(nf, U);
        });
}
}  // namespace

TranslatingWallVelocityPatchField::TranslatingWallVelocityPatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "translatingWallVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "translatingWallVelocity");
    U_ = Function1<Vec3>::New("U", d);
    set();
}

void TranslatingWallVelocityPatchField::set() {
    if (size_ == 0) return;
    translatingWallKernel(ctx_.mesh().view(), start_, size_, U_->value(ctx_.registry().time()), refValue().data());
}

void TranslatingWallVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) { set(); }

// ------------------------------------------------ cylindricalInletVelocity
namespace {
void cylindricalInletKernel(const FvMeshView m, label start, label n, Vec3 origin, Vec3 a, scalar axial, scalar radial,
                            scalar omega, Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 r = m.Cf[start + i] - origin;
            const Vec3 d = r - a * dot(a, r);
            rv[i] = cross(a * omega, d) + a * axial + (d * radial) / mag(d);
        });
}
}  // namespace

CylindricalInletVelocityPatchField::CylindricalInletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                       const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "cylindricalInletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "cylindricalInletVelocity");
    origin_ = d.found("origin") ? d.get<Vec3>("origin") : d.get<Vec3>("centre");
    axis_ = d.get<Vec3>("axis");
    if (mag(axis_) == 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": cylindricalInletVelocity axis is zero");
    axial_ = Function1<scalar>::New("axialVelocity", d);
    radial_ = Function1<scalar>::New("radialVelocity", d);
    rpm_ = Function1<scalar>::New("rpm", d);
}

void CylindricalInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const double t = ctx_.registry().time();
    const double pi = 3.14159265358979323846;
    const scalar omega = static_cast<scalar>(rpm_->value(t) * pi / 30);  // rpmToRads
    cylindricalInletKernel(ctx_.mesh().view(), start_, size_, origin_, axis_ / mag(axis_), axial_->value(t),
                           radial_->value(t), omega, refValue().data());
}

// ------------------------------------------- swirlFlowRateInletVelocity
namespace {
// A Function2 of (time, radius) in one of its constant forms: a bare
// number, `constant <v>`, `uniform <v>`, `zero`, or a dictionary with
// `type constant|uniform|zero` and `value`. Other forms are refused.
scalar constantFunction2(const io::Dictionary& d, const char* key, const std::string& where) {
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e) throw std::runtime_error(where + " needs " + key);
    io::TokenList ts;
    std::string type;
    if (e->isDict()) {
        type = e->dict().getOrDefault<std::string>("type", "constant");
        if (const io::Entry* v = e->dict().findEntry("value", false, false); v && v->isStream()) ts = v->stream();
    } else {
        ts = e->stream();
        if (!ts.empty() && ts[0].isWord()) {
            type = ts[0].text;
            ts.erase(ts.begin());
        } else {
            type = "constant";
        }
    }
    if (type == "zero" && ts.empty()) return 0;
    if ((type == "constant" || type == "uniform") && ts.size() == 1 && ts[0].isNumber())
        return static_cast<scalar>(ts[0].number());
    io::refuse("bc",
               where + " " + key + " as a Function2 of type " + type + " (only its constant forms are supported)");
    return 0;
}

// The origin and axis of a swirl; by default the patch centroid
// gSum(Cf |Sf|)/gSum(|Sf|) and the inward mean normal -gSum(Sf)/gSum(|Sf|),
// zero for an empty patch.
void swirlFrame(const FvContext& ctx, label patchi, const io::Dictionary& d, Vec3& origin, Vec3& axis) {
    const Patch& p = ctx.patches()[patchi];
    const auto& g = ctx.mesh().hostGeometry();
    Vec3 cs{}, ss{};
    scalar a = 0;
    for (label i = 0; i < p.size; ++i) {
        const auto f = static_cast<std::size_t>(p.start + i);
        const scalar m = mag(g.faceAreas[f]);
        cs += g.faceCentres[f] * m;
        ss += g.faceAreas[f];
        a += m;
    }
    const Vec3 C{parallel::sum(cs.x), parallel::sum(cs.y), parallel::sum(cs.z)};
    const Vec3 S{parallel::sum(ss.x), parallel::sum(ss.y), parallel::sum(ss.z)};
    const scalar A = parallel::sum(a);
    const bool any = parallel::sum(static_cast<long long>(p.size)) > 0;
    origin = d.found("origin") ? d.get<Vec3>("origin") : any ? C / A : Vec3{0, 0, 0};
    axis = d.found("axis") ? d.get<Vec3>("axis") : any ? -S / A : Vec3{0, 0, 0};
}
}  // namespace

SwirlFlowRateInletVelocityPatchField::SwirlFlowRateInletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                           const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "swirlFlowRateInletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "swirlFlowRateInletVelocity");
    const std::string where = "patch " + patchName(ctx, patchi);
    foundation_ = io::foundationLibraries();
    swirlFrame(ctx, patchi, d, origin_, axis_);
    if (!foundation_) {
        phiName_ = word(d, "phi", "phi");
        rhoName_ = word(d, "rho", "rho");
        flowRate_ = Function1<scalar>::New("flowRate", d);
        rpm_ = Function1<scalar>::New("rpm", d);
        // fixedValue's dictionary constructor: the value entry is read.
        if (!d.found("value")) throw std::runtime_error(where + ": swirlFlowRateInletVelocity needs a value entry");
        return;
    }
    if (d.found("volumetricFlowRate")) {
        flowRate_ = Function1<scalar>::New("volumetricFlowRate", d);
    } else if (d.found("massFlowRate")) {
        flowRate_ = Function1<scalar>::New("massFlowRate", d);
        rhoName_ = word(d, "rho", "rho");
        mass_ = rhoName_ != "none";
    } else {
        throw std::runtime_error(where + ": swirlFlowRateInletVelocity needs volumetricFlowRate or massFlowRate");
    }
    rhoInlet_ = static_cast<scalar>(d.getOrDefault<double>("rhoInlet", -1));
    radial_ = constantFunction2(d, "radialVelocity", where + ": swirlFlowRateInletVelocity");
    if (d.found("omega") && d.found("rpm"))
        throw std::runtime_error(where + ": swirlFlowRateInletVelocity has both omega and rpm");
    if (d.found("omega") || d.found("rpm")) {
        omegaGiven_ = true;
        rpmUnits_ = !d.found("omega");
        rpm_ = Function1<scalar>::New(rpmUnits_ ? "rpm" : "omega", d);
    } else if (d.found("tangentialVelocity")) {
        tangential_ = constantFunction2(d, "tangentialVelocity", where + ": swirlFlowRateInletVelocity");
    } else {
        throw std::runtime_error(where + ": swirlFlowRateInletVelocity needs omega, rpm or tangentialVelocity");
    }
    // Evaluated at construction without a value entry (decided from the
    // dictionary, so that every processor joins the sums).
    evaluateAtStart_ = !d.found("value");
    deferred_ = mass_ && rhoInlet_ < 0 && !ctx.registry().scalarField(rhoName_);
}

void SwirlFlowRateInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    const Patch& p = ctx_.patches()[patchi_];
    const auto& g = ctx_.mesh().hostGeometry();
    const double t = ctx_.registry().time();
    const double pi = 3.14159265358979323846;
    const std::size_t n = static_cast<std::size_t>(size_);
    std::vector<scalar> rho;
    const bool rhoField =
        (foundation_ ? mass_ : ctx_.registry().massFlux(phiName_)) && ctx_.registry().scalarField(rhoName_);
    if (rhoField && n > 0) {
        rho.resize(n);
        mem::copyBackendToHost(rho.data(), patchValues(rhoName_), sizeof(scalar) * n);
    }
    std::vector<Vec3> v(n);
    if (!foundation_) {
        double a = 0;
        for (label i = 0; i < p.size; ++i) a += mag(g.faceAreas[static_cast<std::size_t>(p.start + i)]);
        const scalar totArea = parallel::sum(static_cast<scalar>(a));
        if (!(totArea > scalar(1e-150)) || mag(axis_) == 0 || n == 0) return;  // ROOTVSMALL
        if (ctx_.registry().massFlux(phiName_) && !rhoField)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": swirlFlowRateInletVelocity did not find the density field " + rhoName_);
        const scalar omega = static_cast<scalar>(rpm_->value(t) * pi / 30);  // rpmToRads
        const scalar avgU = -static_cast<scalar>(flowRate_->value(t)) / totArea;
        const Vec3 aHat = axis_ / mag(axis_);
        for (std::size_t i = 0; i < n; ++i) {
            const auto f = static_cast<std::size_t>(p.start) + i;
            const Vec3 tv = cross(aHat, omega * (g.faceCentres[f] - origin_));
            const Vec3 nf = g.faceAreas[f] / mag(g.faceAreas[f]);
            v[i] = rhoField ? tv + nf * avgU / rho[i] : tv + nf * avgU;
        }
    } else {
        if (mass_ && !rhoField && rhoInlet_ < 0)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": swirlFlowRateInletVelocity did not find the density field " + rhoName_ +
                                     " and has no rhoInlet");
        const scalar r0 = !mass_ ? scalar(1) : rhoInlet_;
        double a = 0;
        for (std::size_t i = 0; i < n; ++i)
            a += (rhoField ? rho[i] : r0) * mag(g.faceAreas[static_cast<std::size_t>(p.start) + i]);
        const scalar rhoArea = parallel::sum(static_cast<scalar>(a));
        if (n == 0) return;
        const scalar axial = static_cast<scalar>(flowRate_->value(t)) / rhoArea;
        const scalar om = omegaGiven_ ? static_cast<scalar>(rpm_->value(t)) * (rpmUnits_ ? scalar(pi / 30) : 1) : 0;
        const Vec3 aHat = axis_ / mag(axis_);
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3 dd = g.faceCentres[static_cast<std::size_t>(p.start) + i] - origin_;
            const Vec3 r = dd - dot(aHat, dd) * aHat;
            const scalar mr = mag(r);
            const Vec3 rHat = r / mr;
            const scalar tang = omegaGiven_ ? om * mr : tangential_;
            v[i] = axial * aHat + radial_ * rHat + tang * cross(aHat, rHat);
        }
    }
    mem::copyHostToBackend(refValue().data(), v.data(), sizeof(Vec3) * n);
}

// ------------------------------------------------------ swirlInletVelocity
SwirlInletVelocityPatchField::SwirlInletVelocityPatchField(const FvContext& ctx, label patchi,
                                                           const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "swirlInletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "swirlInletVelocity");
    if (io::foundationLibraries()) {
        const std::string where = "patch " + patchName(ctx, patchi) + ": swirlInletVelocity";
        swirlFrame(ctx, patchi, d, origin_, axis_);
        constant_ = true;
        speeds_ = {constantFunction2(d, "axialVelocity", where), constantFunction2(d, "radialVelocity", where), 0};
        if (d.found("omega") || d.found("rpm")) {
            rpmUnits_ = !d.found("omega");
            omega_ = Function1<scalar>::New(rpmUnits_ ? "rpm" : "omega", d);
        } else if (d.found("tangentialVelocity")) {
            speeds_.z = constantFunction2(d, "tangentialVelocity", where);
        } else {
            throw std::runtime_error(where + " needs omega, rpm or tangentialVelocity");
        }
        evaluateAtStart_ = !d.found("value");
        return;
    }
    origin_ = d.get<Vec3>("origin");
    axis_ = d.get<Vec3>("axis");
    if (mag(axis_) == 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": swirlInletVelocity axis is zero");
    axial_ = Function1<scalar>::New("axialVelocity", d);
    radial_ = Function1<scalar>::New("radialVelocity", d);
    tangential_ = Function1<scalar>::New("tangentialVelocity", d);
}

void SwirlInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    // The functions take the radius, so they are evaluated per face on the
    // host.
    std::vector<Vec3> Cf(static_cast<std::size_t>(size_));
    mem::copyBackendToHost(Cf.data(), ctx_.mesh().view().Cf + start_, sizeof(Vec3) * Cf.size());
    const Vec3 a = axis_ / mag(axis_);
    std::vector<Vec3> v(Cf.size());
    const scalar omega =
        omega_
            ? static_cast<scalar>(omega_->value(ctx_.registry().time()) * (rpmUnits_ ? 3.14159265358979323846 / 30 : 1))
            : scalar(0);
    for (std::size_t i = 0; i < Cf.size(); ++i) {
        Vec3 r = Cf[i] - origin_;
        r = r - a * dot(a, r);
        const scalar mr = mag(r);
        const Vec3 rHat = r / mr;
        if (constant_) {
            v[i] = a * speeds_.x + rHat * speeds_.y + cross(a, rHat) * (omega_ ? omega * mr : speeds_.z);
            continue;
        }
        v[i] = a * scalar(axial_->value(mr)) + rHat * scalar(radial_->value(mr)) +
               cross(a, rHat) * scalar(tangential_->value(mr));
    }
    mem::copyHostToBackend(refValue().data(), v.data(), sizeof(Vec3) * v.size());
}

// -------------------------------------------- atmBoundaryLayerInlet*
namespace {
template <class T>
PatchFieldSpec<T> ablSpec(PatchFieldSpec<T> s) {
    // The inlet value is the profile, set after construction.
    s.inletValue = {FieldTraits<T>::uniform(0)};
    return s;
}
const char* ablName(int q) {
    return q == 0   ? "atmBoundaryLayerInletVelocity"
           : q == 1 ? "atmBoundaryLayerInletK"
           : q == 2 ? "atmBoundaryLayerInletEpsilon"
                    : "atmBoundaryLayerInletOmega";
}
}  // namespace

template <class T>
void AtmBoundaryLayerInletPatchField<T>::assign(const T* values, T* boundary) const {
    if (io::foundationDialect() && !this->fluxSeen()) {
        const label b0 = this->bstart_;
        const T* rv = this->refValue().data();
        parallel_for(this->size_, VELA_LAMBDA(label i) { boundary[b0 + i] = rv[i]; });
        return;
    }
    MixedPatchField<T>::assign(values, boundary);
}

template <class T>
AtmBoundaryLayerInletPatchField<T>::AtmBoundaryLayerInletPatchField(const FvContext& ctx, label patchi,
                                                                    const PatchFieldSpec<T>& spec, Quantity q)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::inletOutlet, ablSpec(spec),
                         ablName(static_cast<int>(q))),
      q_(q) {
    const std::string type = ablName(static_cast<int>(q));
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, type);
    flowDir_ = Function1<Vec3>::New("flowDir", d);
    zDir_ = Function1<Vec3>::New("zDir", d);
    Uref_ = Function1<scalar>::New("Uref", d);
    Zref_ = Function1<scalar>::New("Zref", d);
    double v = 0;
    if (d.readIfPresent("kappa", v)) kappa_ = static_cast<scalar>(v);
    if (d.readIfPresent("Cmu", v)) Cmu_ = static_cast<scalar>(v);
    // Set when the case's OpenFOAM 14 atmosphericBoundaryLayer* condition was
    // read into this one (vela/io/field_io.cpp).
    of14_ = d.getOrDefault<bool>("velaOpenFOAM14", false);
    if (of14_) {
        offset_ = d.found("Ulower");
        if (d.readIfPresent("Ulower", v)) Ulower_ = static_cast<scalar>(v);
        if (d.readIfPresent("kLower", v)) kLower_ = static_cast<scalar>(v);
        if (d.readIfPresent("epsilonLower", v)) epsilonLower_ = static_cast<scalar>(v);
    }
    const std::size_t n = static_cast<std::size_t>(this->size_);
    z0_ = io::readPatchFunction1Constant(d, "z0", 1, n);
    Cf_.resize(n);
    if (n) mem::copyBackendToHost(Cf_.data(), ctx.mesh().view().Cf + this->start_, sizeof(Vec3) * n);
    v2412_ = io::v2412Dialect();
    if (q == Quantity::omega && !v2412_) io::refuse(type, "is a v2412 condition: give the case a v2412 header");
    if (!v2412_) {
        zGround_ = io::readPatchFunction1Constant(d, "zGround", 1, n);
    } else {
        // v2412 atmBoundaryLayer: zGround = (zDir . min of the patch
        // points' bounding box over all processors) + d. zDir is taken
        // at the start time (its value at each update below).
        if (d.readIfPresent("C1", v)) C1_ = static_cast<scalar>(v);
        if (d.readIfPresent("C2", v)) C2_ = static_cast<scalar>(v);
        bool init = true;
        d.readIfPresent("initABL", init);
        initProfile_ = init;
        zGround_ = io::readPatchFunction1Constant(d, "d", 1, n);
        const PolyMesh* pm = ctx.registry().polyMesh();
        if (!pm)
            io::refuse(type, "patch " + patchName(ctx, patchi) + ": the v2412 ground height needs the mesh points");
        const Patch& pp = pm->patches[static_cast<std::size_t>(patchi)];
        const double big = 1e300;
        double lo[3] = {big, big, big};
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            for (label k = 0; k < pm->faceSize(f); ++k) {
                const Vec3& x = pm->points[static_cast<std::size_t>(pm->face(f)[k])];
                lo[0] = std::min(lo[0], double(x.x));
                lo[1] = std::min(lo[1], double(x.y));
                lo[2] = std::min(lo[2], double(x.z));
            }
        if (parallel::active())
            for (double& c : lo) c = double(parallel::min(static_cast<scalar>(c)));
        ppMin_ = Vec3{static_cast<scalar>(lo[0]), static_cast<scalar>(lo[1]), static_cast<scalar>(lo[2])};
    }
    constant_ = flowDir_->isConstant() && zDir_->isConstant() && Uref_->isConstant() && Zref_->isConstant();
    const std::vector<T> p = profile();
    if (n) mem::copyHostToBackend(this->refValue().data(), p.data(), sizeof(T) * n);
    // As OpenFOAM's constructor (v1912 and v2412): value fraction 1 from
    // the start, so before the first update the snGrad (seen by gradients
    // taken then, such as the k-omega SST nut at the start) is that of the
    // profile, and without a value entry the first evaluation gives it.
    fillArray(this->valueFraction(), this->size_, scalar(1));
    this->markCoeffsSet();
}

template <class T>
std::vector<T> AtmBoundaryLayerInletPatchField<T>::profile() const {
    const double t = this->ctx_.registry().time();
    auto unit = [&](const Function1<Vec3>& f, const char* name) {
        const Vec3 dir = f.value(t);
        const scalar m = mag(dir);
        if (m < scalar(1e-15))
            throw std::runtime_error("patch " + patchName(this->ctx_, this->patchi_) + ": magnitude of " + name +
                                     " vector must be greater than zero");
        return dir / m;
    };
    const Vec3 flowDir = unit(*flowDir_, "flowDir"), zDir = unit(*zDir_, "zDir");
    const scalar Uref = static_cast<scalar>(Uref_->value(t)), Zref = static_cast<scalar>(Zref_->value(t));
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    std::vector<T> out(Cf_.size());
    for (std::size_t i = 0; i < Cf_.size(); ++i) {
        const scalar z0 = std::max(static_cast<scalar>(z0_[i]), rootVSmall);
        const scalar Ustar = kappa_ * Uref / std::log((Zref + z0) / z0);
        if (v2412_) {
            const scalar dz = dot(zDir, Cf_[i]) - dot(zDir, ppMin_) - static_cast<scalar>(zGround_[i]) + z0;
            const scalar lg = std::log(dz / z0);
            if constexpr (std::is_same_v<T, Vec3>) {
                out[i] = flowDir * ((Ustar / kappa_) * lg);
            } else if (q_ == Quantity::k) {
                out[i] = Ustar * Ustar / std::sqrt(Cmu_) * std::sqrt(C1_ * lg + C2_);
            } else if (q_ == Quantity::omega) {
                out[i] = Ustar / (kappa_ * std::sqrt(Cmu_) * dz);
            } else {
                out[i] = Ustar * (Ustar * Ustar) / (kappa_ * dz) * std::sqrt(C1_ * lg + C2_);
            }
            continue;
        }
        const scalar dz = dot(zDir, Cf_[i]) - static_cast<scalar>(zGround_[i]) + z0;
        if (of14_) {
            // OpenFOAM 14 atmosphericBoundaryLayer::U, k, epsilon.
            const scalar zmg = dot(zDir, Cf_[i]) - static_cast<scalar>(zGround_[i]);
            if constexpr (std::is_same_v<T, Vec3>) {
                const scalar Un = (Ustar / kappa_) * std::log(std::max(zmg + z0, z0) / z0);
                out[i] = offset_ ? flowDir * Un + flowDir * Ulower_ : flowDir * Un;
            } else if (q_ == Quantity::k) {
                const scalar k = Ustar * Ustar / std::sqrt(Cmu_);
                out[i] = offset_ && zmg < 0 ? kLower_ : k;
            } else {
                const scalar e = Ustar * Ustar * Ustar / (kappa_ * (zmg + z0));
                out[i] = offset_ && zmg < 0 ? epsilonLower_ : e;
            }
            continue;
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            out[i] = flowDir * ((Ustar / kappa_) * std::log(dz / z0));
        } else if (q_ == Quantity::k) {
            out[i] = Ustar * Ustar / std::sqrt(Cmu_);
        } else {
            out[i] = Ustar * Ustar * Ustar / (kappa_ * dz);
        }
    }
    return out;
}

template <class T>
void AtmBoundaryLayerInletPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    if (!constant_ && this->size_ > 0) {
        const std::vector<T> p = profile();
        mem::copyHostToBackend(this->refValue().data(), p.data(), sizeof(T) * p.size());
    }
    MixedPatchField<T>::updateCoeffs(args);
}

// ------------------------------------------------------- uniformFixedValue
namespace {
template <class T>
PatchFieldSpec<T> withValue(PatchFieldSpec<T> s) {
    if (s.value.empty()) s.value = {FieldTraits<T>::uniform(0)};
    return s;
}
}  // namespace

template <class T>
UniformFixedValuePatchField<T>::UniformFixedValuePatchField(const FvContext& ctx, label patchi,
                                                            const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, withValue(spec), "uniformFixedValue") {
    if (!io::foundationDialect() && isCodedFunction1Entry(*spec.dict, "uniformValue")) {
        // OpenFOAM v1912/v2412 uniformValue is a PatchFunction1 (OpenFOAM 13:
        // a Function1 of time, handled below).
        const MeshGeometry& g = ctx.mesh().hostGeometry();
        const label n = this->size_, start = this->start_;
        std::vector<double> Cf(3 * n), Sf(3 * n);
        for (label i = 0; i < n; ++i)
            for (int k = 0; k < 3; ++k) {
                Cf[3 * i + k] = FieldTraits<Vec3>::cmpt(g.faceCentres[start + i], k);
                Sf[3 * i + k] = FieldTraits<Vec3>::cmpt(g.faceAreas[start + i], k);
            }
        patchFunction_ =
            std::make_unique<CodedPatchFunction1<T>>(spec.dict, "uniformValue", ctx.patches()[patchi].name,
                                                     static_cast<int>(patchi), std::move(Cf), std::move(Sf));
        if (spec.value.empty()) setFromPatchFunction();
        return;
    }
    if (!io::foundationDialect()) {
        // OpenFOAM v2412: `uniformValue { type expression; ... }` is a patch
        // expression (PatchExprField) of the run's fields.
        const io::Dictionary* ud = spec.dict->findDict("uniformValue");
        if (ud && ud->getOrDefault<std::string>("type", "") == "expression") {
            const std::string where = "patch " + ctx.patches()[patchi].name + ": uniformFixedValue uniformValue";
            if (const io::Entry* e = ud->findEntry("type")) e->markUsed();
            patchExpr_ = std::make_unique<PatchExpression<T>>(ctx, patchi, *ud, spec.fieldName, where);
            if (spec.value.empty() && this->size_ > 0)
                io::refuse("boundary conditions", where + ": an expression without a value entry");
            return;
        }
    }
    uniformValue_ = Function1<T>::New("uniformValue", *spec.dict);
    // OpenFOAM 13 evaluates the function at construction time; v1912 and
    // v2412 keep the file's `value` until the first update (and evaluate
    // only without one).
    if (spec.value.empty() || io::foundationDialect())
        fillArray(this->refValue(), this->size_, uniformValue_->value(ctx.registry().time()));
}

template <class T>
void UniformFixedValuePatchField<T>::setFromPatchFunction() {
    const auto& reg = this->ctx_.registry();
    const std::vector<T> v =
        patchFunction_->value(reg.time(), reg.time(), reg.deltaT(), reg.deltaT0(), reg.timeIndex(), reg.timeName());
    if (!v.empty()) mem::copyHostToBackend(this->refValue().data(), v.data(), sizeof(T) * v.size());
}

template <class T>
UniformFixedValuePatchField<T>::~UniformFixedValuePatchField() = default;

template <class T>
void UniformFixedValuePatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    if (patchExpr_) {
        if (this->size_ > 0) {
            const std::vector<T> v = patchExpr_->evaluate(args, *this, this->ctx_.registry().time());
            mem::copyHostToBackend(this->refValue().data(), v.data(), sizeof(T) * v.size());
        }
        set_ = true;
        return;
    }
    if (patchFunction_) {
        setFromPatchFunction();
        set_ = true;
        return;
    }
    if (uniformValue_->isConstant() && set_) return;
    fillArray(this->refValue(), this->size_, uniformValue_->value(this->ctx_.registry().time()));
    set_ = true;
}

// -------------------------------------------------- timeVaryingMassSorption
namespace {
VELA_HD inline scalar pos0Part(scalar x) { return x > 0 ? x : scalar(0); }
}  // namespace

TimeVaryingMassSorptionPatchField::TimeVaryingMassSorptionPatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, MixedPatchField<scalar>::Kind::fixedValue, spec, "timeVaryingMassSorption") {
    const std::string t = "timeVaryingMassSorption";
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, t);
    kabs_ = d.get<scalar>("kabs");
    max_ = d.get<scalar>("max");
    kdes_ = d.getOrDefault<scalar>("kdes", scalar(0));
    if (kabs_ < 0 || max_ < 0 || kdes_ < 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " kabs, max and kdes must be >= 0");
    if (spec.value.empty()) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs a value");
    value0_ = Array<scalar>(this->size_);
    if (const auto* sch = ctx.registry().schemes(); sch && !spec.fieldName.empty()) {
        const DdtScheme::Kind k = sch->ddt(spec.fieldName).kind;
        if (k != DdtScheme::Kind::Euler && k != DdtScheme::Kind::CrankNicolson)
            io::refuse("boundaryConditions", "patch " + patchName(ctx, patchi) + ": " + t +
                                                 " with a ddt scheme other than Euler or CrankNicolson");
    }
}

void TimeVaryingMassSorptionPatchField::source(const scalar* internal, scalar* out) const {
    const label n = this->size_;
    if (n == 0) return;
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    const scalar* cp = this->refValue().data();
    const scalar kabs = kabs_, mx = max_, kdes = kdes_;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar ci = internal[m.owner[start + i]];
            const scalar w = pos0Part(1 - cp[i] / mx);
            out[i] = -kabs * w * pos0Part(ci - cp[i]) + kdes * pos0Part(cp[i] - ci);
        });
}

void TimeVaryingMassSorptionPatchField::beginSubStep(scalar dt) {
    const label n = this->size_;
    scalar* v0 = value0_.data();
    const scalar* cp = this->refValue().data();
    if (n > 0) parallel_for(n, VELA_LAMBDA(label i) { v0[i] = cp[i]; });
    timeIndex_ = this->ctx_.registry().timeIndex();
    subDt_ = dt;
}

void TimeVaryingMassSorptionPatchField::endSubCycle() {
    subDt_ = -1;
    timeIndex_ = -1;
}

void TimeVaryingMassSorptionPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const label n = this->size_;
    if (!args.internal || n == 0) return;
    scalar* cp = this->refValue().data();
    // The old-time value: the value at the end of the last time step.
    const long long ti = this->ctx_.registry().timeIndex();
    scalar* v0 = value0_.data();
    if (ti != timeIndex_ && subDt_ < 0) {
        parallel_for(n, VELA_LAMBDA(label i) { v0[i] = cp[i]; });
        timeIndex_ = ti;
    }
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    const scalar* internal = static_cast<const scalar*>(args.internal);
    const scalar dt = subDt_ > 0 ? subDt_ : static_cast<scalar>(this->ctx_.registry().deltaT());
    const scalar kabs = kabs_, mx = max_, kdes = kdes_;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar ci = internal[m.owner[start + i]];
            const scalar w = pos0Part(1 - cp[i] / mx);
            scalar d = kabs * w * pos0Part(ci - cp[i]) * dt;
            d -= kdes * pos0Part(cp[i] - ci) * dt;
            cp[i] = v0[i] + d;
        });
}

// --------------------------------------------------------- scaledFixedValue
template <class T>
ScaledFixedValuePatchField<T>::ScaledFixedValuePatchField(const FvContext& ctx, label patchi,
                                                          const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, withValue(spec), "scaledFixedValue") {
    const std::string t = "scaledFixedValue";
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, t);
    const io::Entry* se = d.findEntry("scale");
    if (!se) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs scale");
    scale_ = Function1<scalar>::New("scale", d);
    const io::Dictionary* rd = d.findDict("refValue");
    if (!rd) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs a refValue dictionary");
    PatchFieldSpec<T> rs;
    rs.type = rd->get<std::string>("type");
    rs.fieldName = spec.fieldName;
    // Shares ownership with the condition's dictionary, so entries the
    // reference condition reads are marked as read there.
    rs.dict = std::shared_ptr<const io::Dictionary>(spec.dict, rd);
    const label n = ctx.patches()[patchi].size;
    if (rd->found("value")) rs.value = readPatchValues<T>(*rd, "value", n);
    if (rs.type == t) io::refuse(t, "patch " + patchName(ctx, patchi) + ": a scaledFixedValue reference");
    ref_ = makePatchField<T>(ctx, patchi, rs);
    const auto* m = dynamic_cast<const MixedPatchField<T>*>(ref_.get());
    if (!m || m->kind() != MixedPatchField<T>::Kind::fixedValue)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t +
                                 " condition can only be applied to fixed value conditions (refValue type " + rs.type +
                                 ")");
    // OpenFOAM sets the value at construction: scale(t) times the reference.
    apply();
}

template <class T>
ScaledFixedValuePatchField<T>::~ScaledFixedValuePatchField() = default;

template <class T>
void ScaledFixedValuePatchField<T>::apply() {
    const label n = this->size_;
    if (n == 0) return;
    const scalar s = static_cast<scalar>(scale_->value(this->ctx_.registry().time()));
    const T* r = static_cast<MixedPatchField<T>*>(ref_.get())->refValue().data();
    T* rv = this->refValue().data();
    parallel_for(n, VELA_LAMBDA(label i) { rv[i] = r[i] * s; });
}

template <class T>
void ScaledFixedValuePatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    ref_->updateCoeffs(args);
    apply();
}

// --------------------------------------------------------------- fixedMean
namespace {
template <class T>
PatchFieldSpec<T> fixedMeanSpec(PatchFieldSpec<T> s, bool outletInlet) {
    s = withValue(std::move(s));
    // fixedMeanOutletInlet: refValue = the file's value until the first
    // update.
    if (outletInlet) s.inletValue = s.value;
    return s;
}
}  // namespace

template <class T>
FixedMeanPatchField<T>::FixedMeanPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec,
                                            bool outletInlet)
    : MixedPatchField<T>(ctx, patchi,
                         outletInlet ? MixedPatchField<T>::Kind::outletInlet : MixedPatchField<T>::Kind::fixedValue,
                         fixedMeanSpec(spec, outletInlet), outletInlet ? "fixedMeanOutletInlet" : "fixedMean"),
      outletInlet_(outletInlet) {
    const char* type = outletInlet ? "fixedMeanOutletInlet" : "fixedMean";
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, type);
    if (!d.found("meanValue"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs meanValue");
    meanValue_ = Function1<T>::New("meanValue", d);
    area_ = patchArea(ctx, patchi);
    // OpenFOAM 13/14 fixedMean evaluates when it is constructed (also with
    // a value entry); v1912/v2412 only without one.
    // (Decided from the entry, not the values read: a processor patch without
    // faces reads `value nonuniform 0()`, and every rank must agree, since
    // the evaluation takes a global mean.)
    evaluateAtStart_ = !outletInlet && (!d.found("value") || io::foundationLibraries());
}

template <class T>
void FixedMeanPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    const label n = this->size_;
    if (!args.internal || (n == 0 && !parallel::active())) return;
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    T* rv = this->refValue().data();
    cellValuesKernel(m, start, n, static_cast<const T*>(args.internal), rv);
    constexpr int nc = FieldTraits<T>::nComponents;
    T mean = FieldTraits<T>::uniform(0);
    for (int c = 0; c < nc; ++c) {
        const scalar s =
            n == 0 ? scalar(0)
                   : parallel_sum<scalar>(
                         n, VELA_LAMBDA(label i) { return m.magSf[start + i] * FieldTraits<T>::cmpt(rv[i], c); });
        setCmpt(mean, c, parallel::sum(s) / area_);
    }
    const T target = meanValue_->value(this->ctx_.registry().time());
    scalar magTarget = 0, magMean = 0;
    for (int c = 0; c < nc; ++c) {
        magTarget += FieldTraits<T>::cmpt(target, c) * FieldTraits<T>::cmpt(target, c);
        magMean += FieldTraits<T>::cmpt(mean, c) * FieldTraits<T>::cmpt(mean, c);
    }
    magTarget = std::sqrt(magTarget);
    magMean = std::sqrt(magMean);
    // Scale the profile when the target is well defined and the current mean
    // is not far from it; otherwise shift it.
    if (magTarget > scalar(1e-15) && magMean / magTarget > scalar(0.5)) {
        affineKernel(n, magTarget / magMean, FieldTraits<T>::uniform(0), rv);
    } else {
        affineKernel(n, scalar(1), target - mean, rv);
    }
    // outletInlet: the value fraction from the flux.
    if (outletInlet_) MixedPatchField<T>::updateCoeffs(args);
}

// ------------------------------------------------------------------ mapped
namespace {
template <class T>
void gatherKernel(label n, const label* cells, const T* internal, T* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            if (c >= 0) {
                out[i] = internal[c];
            } else if (c == kZeroSample) {
                out[i] = FieldTraits<T>::uniform(0);
            }
        });
}
template <class T>
void scatterKernel(label n, const label* faces, const T* values, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[faces[i]] = values[i]; });
}
// Owner cell of each sampled boundary face (zero samples stay as they are).
template <class T>
void gatherOwnerKernel(const FvMeshView m, label n, const label* faces, const T* internal, T* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label b = faces[i];
            if (b >= 0) {
                out[i] = internal[m.owner[m.nInternalFaces + b]];
            } else if (b == kZeroSample) {
                out[i] = FieldTraits<T>::uniform(0);
            }
        });
}
// Message tag of a mapped patch's exchange (above the processor halo tags).
constexpr int kMappedTag = 20001;
template <class T>
scalar magOf(const T& v) {
    scalar s = 0;
    for (int c = 0; c < FieldTraits<T>::nComponents; ++c) s += FieldTraits<T>::cmpt(v, c) * FieldTraits<T>::cmpt(v, c);
    return std::sqrt(s);
}
}  // namespace

template <class T>
MappedPatchField<T>::MappedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool flux,
                                      const char* name)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, withValue(spec),
                         name ? name : (flux ? "mappedVelocityFlux" : "mapped")) {
    const char* type = name ? name : (flux ? "mappedVelocityFlux" : "mapped");
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, type);
    const Patch& p = ctx.patches()[patchi];
    const std::string& pn = p.name;
    if (flux) {
        // mappedVelocityFluxFixedValueFvPatchField: the mesh patch's
        // sampling only; the flux is "phi" unless named.
        if (p.mapping.sampleMode == "nearestCell") {
            throw std::runtime_error("patch " + pn + ": " + type + " can not be used in nearestCell mode");
        }
        if (!p.mapping.sampleRegion.empty() && this->size_ > 0 && p.mapping.sampleCells.empty()) {
            io::refuse("mappedSampleRegion", "patch " + pn + ": " + type + " sampling another region (" +
                                                 p.mapping.sampleRegion + ") is not supported");
        }
        if (static_cast<label>(p.mapping.sampleCells.size()) != this->size_) {
            throw std::runtime_error("patch " + pn + ": " + type + " needs a mappedPatch or mappedWall patch");
        }
        if (parallel::active()) {
            io::refuse("mappedVelocityFluxParallel", "patch " + pn + ": " + type + " is supported in serial runs only");
        }
        fluxName_ = word(d, "phi", "phi");
        sampleCells_.assign(p.mapping.sampleCells);
        samplesFaces_ = p.mapping.samplesFaces;
        fluxBuf_.resize(this->size_);
        area_ = patchArea(ctx, patchi);
        return;
    }
    // OpenFOAM Foundation mappedValue `samePatch yes`: another field's
    // values on this patch (any patch type).
    // (Decomposed by OpenFOAM 13/14, samePatch is written as
    // neighbourRegion <this region> and neighbourPatch <this patch>.)
    const bool samePatchForm = io::foundationDialect() && !vela::isMappedPatchType(p.type) &&
                               d.found("neighbourPatch") && d.get<std::string>("neighbourPatch") == pn;
    if (io::foundationDialect() && (d.getOrDefault<bool>("samePatch", false) || samePatchForm)) {
        if (samePatchForm)
            for (const char* key : {"neighbourRegion", "neighbourPatch"})
                if (const io::Entry* e = d.findEntry(key)) e->markUsed();
        const std::string f = d.get<std::string>("field");
        if (f == spec.fieldName)
            throw std::runtime_error("patch " + pn + ": mappedValue with samePatch maps field " + f + " onto itself");
        sourceField_ = f;
        setAverage_ = d.getOrDefault<bool>("setAverage", d.found("average"));
        if (d.found("average")) {
            const std::vector<T> a = readPatchValues<T>(d, "average", 1);
            if (!a.empty()) average_ = a[0];
        } else if (setAverage_) {
            throw std::runtime_error("patch " + pn + ": mappedValue with setAverage needs average");
        }
        std::vector<label> own(static_cast<std::size_t>(this->size_));
        for (label i = 0; i < this->size_; ++i) own[static_cast<std::size_t>(i)] = p.start + i - ctx.nInternalFaces();
        sampleCells_.assign(own);
        samplesFaces_ = true;
        area_ = patchArea(ctx, patchi);
        return;
    }
    // Patches sampling another region have no sample cells (see
    // resolveMappedPatches).
    // (They take another region's values from the registry when its
    // owner provides them: a surface film; refused at the first update
    // otherwise.)
    const bool otherRegion = p.mapping.sampleCells.empty() && this->size_ > 0 && !p.mapping.sampleRegion.empty();
    if (otherRegion) {
        if (p.mapping.sampleMode != "nearestPatchFace")
            io::refuse("mappedSampleRegion", "patch " + pn + ": the mapped condition sampling another region (" +
                                                 p.mapping.sampleRegion + ") in sampleMode " + p.mapping.sampleMode +
                                                 " is not supported (nearestPatchFace is)");
        sampleRegion_ = p.mapping.sampleRegion;
    }
    if (!otherRegion && static_cast<label>(p.mapping.sampleCells.size()) != this->size_) {
        throw std::runtime_error("patch " + pn + ": the mapped condition needs a mappedPatch or mappedWall patch");
    }
    const std::string scheme = word(d, "interpolationScheme", "cell");
    if (scheme != "cell" && !otherRegion) {
        io::refuse("mappedInterpolationScheme",
                   "patch " + pn + ": mapped interpolationScheme " + scheme + " is not supported yet (cell is)");
    }
    // OpenFOAM writes the sampled field's name as "field" (read as
    // "field" or "fieldName"); another field of the same type is looked up
    // when the patch updates.
    for (const char* key : {"field", "fieldName"}) {
        if (!d.found(key)) continue;
        const std::string f = d.get<std::string>(key);
        if (f != spec.fieldName) sourceField_ = f;
    }
    // (OpenFOAM Foundation's mappedValue: setAverage defaults to whether an
    // average is given.)
    setAverage_ = d.getOrDefault<bool>("setAverage", io::foundationDialect() && d.found("average"));
    if (d.found("average")) {
        const std::vector<T> a = readPatchValues<T>(d, "average", 1);
        if (!a.empty()) average_ = a[0];
    } else if (setAverage_) {
        throw std::runtime_error("patch " + pn + ": mapped with setAverage needs average");
    }
    if (otherRegion) {
        if (sourceField_.empty()) sourceField_ = spec.fieldName;
        area_ = patchArea(ctx, patchi);
        return;
    }
    sampleCells_.assign(p.mapping.sampleCells);
    samplesFaces_ = p.mapping.samplesFaces;
    const PatchMapping& m = p.mapping;
    sendProcs_ = m.sendProcs;
    sendOffsets_ = m.sendOffsets;
    recvProcs_ = m.recvProcs;
    recvOffsets_ = m.recvOffsets;
    sendCells_.assign(m.sendCells);
    recvFaces_.assign(m.recvFaces);
    sendBuf_.resize(static_cast<label>(m.sendCells.size()));
    recvBuf_.resize(static_cast<label>(m.recvFaces.size()));
    area_ = patchArea(ctx, patchi);
}

template <class T>
void MappedPatchField<T>::exchangeRemote(const T* source, T* rv, bool faceOwners) {
    // Point to point only: ranks without sends or receives skip it.
    if (sendProcs_.empty() && recvProcs_.empty()) return;
    const label ns = sendCells_.size(), nr = recvFaces_.size();
    if (ns > 0) {
        if (faceOwners) {
            gatherOwnerKernel(this->ctx_.mesh().view(), ns, sendCells_.data(), source, sendBuf_.data());
        } else {
            gatherKernel(ns, sendCells_.data(), source, sendBuf_.data());
        }
    }
    const std::vector<T> send = sendBuf_.toHost();
    std::vector<T> recv(static_cast<std::size_t>(nr));
    const int tag = kMappedTag + static_cast<int>(this->patchi_);
    {
        parallel::Exchange ex;
        for (std::size_t i = 0; i < recvProcs_.size(); ++i) {
            const label a = recvOffsets_[i], b = recvOffsets_[i + 1];
            ex.receive(recvProcs_[i], tag, recv.data() + a, sizeof(T) * static_cast<std::size_t>(b - a));
        }
        for (std::size_t i = 0; i < sendProcs_.size(); ++i) {
            const label a = sendOffsets_[i], b = sendOffsets_[i + 1];
            ex.send(sendProcs_[i], tag, send.data() + a, sizeof(T) * static_cast<std::size_t>(b - a));
        }
        ex.waitAll();
    }
    if (nr > 0) {
        recvBuf_.assign(recv);
        scatterKernel(nr, recvFaces_.data(), recvBuf_.data(), rv);
    }
}

template <class T>
const T* MappedPatchField<T>::sampledField(const PatchUpdateArgs& args, bool internal) const {
    if (sourceField_.empty()) return static_cast<const T*>(internal ? args.internal : args.boundary);
    const VolField<T>* src = nullptr;
    if constexpr (std::is_same_v<T, scalar>) src = this->ctx_.registry().scalarField(sourceField_);
    if constexpr (std::is_same_v<T, Vec3>) src = this->ctx_.registry().vectorField(sourceField_);
    if constexpr (std::is_same_v<T, Tensor>) src = this->ctx_.registry().tensorField(sourceField_);
    if (!src) {
        throw std::runtime_error("patch " + this->ctx_.patches()[this->patchi_].name + ": mapped field " +
                                 sourceField_ + " is not available");
    }
    return internal ? src->internal().data() : src->boundary().data();
}

template <class T>
void MappedPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    const label n = this->size_;
    if (!args.internal) return;
    T* rv = this->refValue().data();
    if (!sampleRegion_.empty()) {
        // Another region's values on this patch's faces.
        const void* v = this->ctx_.registry().regionPatchValues(this->patchi_, sampleRegion_, sourceField_);
        if (!v)
            io::refuse("mappedSampleRegion", "patch " + this->ctx_.patches()[this->patchi_].name +
                                                 ": the mapped condition sampling another region (" + sampleRegion_ +
                                                 ", field " + sourceField_ + ") is not supported");
        mem::copyBackendToBackend(rv, v, static_cast<std::size_t>(n) * sizeof(T));
    } else {
        // nearestPatchFace samples the boundary values of the sample patch.
        if (samplesFaces_ && !args.boundary) return;
        const T* source = sampledField(args, !samplesFaces_);
        if (n > 0) gatherKernel(n, sampleCells_.data(), source, rv);
        exchangeRemote(source, rv);  // before any early return: other ranks may wait on it
    }
    if (!fluxName_.empty()) {
        mapFlux();
        return;
    }
    if (n == 0 && !(setAverage_ && parallel::active())) return;
    if (!setAverage_) return;
    // mappedPatchFieldBase::mappedField: scale to the target mean, or shift
    // when the current mean is far from it.
    const FvMeshView m = this->ctx_.mesh().view();
    const label start = this->start_;
    constexpr int nc = FieldTraits<T>::nComponents;
    T mean = FieldTraits<T>::uniform(0);
    for (int c = 0; c < nc; ++c) {
        const scalar s =
            n == 0 ? scalar(0)
                   : parallel_sum<scalar>(
                         n, VELA_LAMBDA(label i) { return m.magSf[start + i] * FieldTraits<T>::cmpt(rv[i], c); });
        setCmpt(mean, c, parallel::sum(s) / area_);
    }
    const scalar magAvg = magOf(average_), magMean = magOf(mean);
    if (magMean / magAvg > scalar(0.5)) {
        affineKernel(n, magAvg / magMean, FieldTraits<T>::uniform(0), rv);
    } else {
        affineKernel(n, scalar(1), average_ - mean, rv);
    }
}

template <class T>
void MappedPatchField<T>::mapFlux() {
    const label n = this->size_;
    if (n == 0) return;
    const SurfaceField<scalar>* phi = this->ctx_.registry().surfaceScalar(fluxName_);
    if (!phi) return;  // before the flux exists
    // The sampled faces' flux, then written over this patch's flux.
    scalar* pb = const_cast<scalar*>(phi->boundaryData());
    gatherKernel(n, sampleCells_.data(), static_cast<const scalar*>(pb), fluxBuf_.data());
    const scalar* src = fluxBuf_.data();
    scalar* dst = pb + this->bstart_;
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

// ------------------------------------- mapped(Pushed)InternalValue
namespace {
template <class T>
void assignCellsKernel(label n, const label* cells, const label* faces, const T* values, T* field) {
    parallel_for(n, VELA_LAMBDA(label i) { field[cells[i]] = values[faces[i]]; });
}
}  // namespace

template <class T>
MappedInternalValuePatchField<T>::MappedInternalValuePatchField(const FvContext& ctx, label patchi,
                                                                const PatchFieldSpec<T>& spec, bool push)
    : MappedPatchField<T>(ctx, patchi, spec, false,
                          push ? "mappedFixedPushedInternalValue" : "mappedFixedInternalValue"),
      push_(push) {
    const std::string type = push ? "mappedFixedPushedInternalValue" : "mappedFixedInternalValue";
    const Patch& p = ctx.patches()[patchi];
    if (!push && p.mapping.sampleMode == "nearestCell") {
        throw std::runtime_error("patch " + p.name + ": " + type + " cannot be used in nearestCell mode");
    }
    const label n = this->size_;
    std::vector<label> owner(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(owner.data(), ctx.mesh().view().owner + this->start_, sizeof(label) * n);
    std::vector<label> cells, faces;
    std::unordered_map<label, std::size_t> at;
    for (label i = 0; i < n; ++i) {
        const auto [it, added] = at.emplace(owner[static_cast<std::size_t>(i)], cells.size());
        if (added) {
            cells.push_back(owner[static_cast<std::size_t>(i)]);
            faces.push_back(i);
        } else {
            faces[it->second] = i;
        }
    }
    // OpenFOAM's processor patches keep the neighbour's value of their
    // last evaluation, so the other processor does not see the overwritten
    // cells until then; not reproduced: refused when a written cell lies on
    // a processor boundary.
    bool onProcessor = false;
    if (parallel::active() && !cells.empty()) {
        const FvMesh& mesh = ctx.mesh();
        std::vector<label> own(static_cast<std::size_t>(mesh.nFaces()));
        if (!own.empty()) mem::copyBackendToHost(own.data(), mesh.view().owner, sizeof(label) * own.size());
        std::unordered_map<label, bool> written;
        for (label c : cells) written[c] = true;
        const auto& patches = ctx.patches();
        for (std::size_t pi = 0; pi < patches.size() && !onProcessor; ++pi) {
            if (patches[pi].type != "processor" && patches[pi].type != "processorCyclic") continue;
            if (!mesh.coupledPatch(static_cast<label>(pi))) continue;
            for (label i = 0; i < patches[pi].size && !onProcessor; ++i) {
                const label f = mesh.coupledFace(static_cast<label>(pi), i);
                onProcessor = written.count(own[static_cast<std::size_t>(f)]) > 0;
            }
        }
    }
    if (parallel::any(onProcessor)) {
        io::refuse("mappedInternalValueParallel",
                   "patch " + p.name + ": " + type +
                       " writes cells on a processor boundary (decompose so that the cells next to the patch "
                       "are not next to another processor)");
    }
    cells_.assign(cells);
    cellFace_.assign(faces);
    buf_.resize(n);
}

template <class T>
void MappedInternalValuePatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    MappedPatchField<T>::updateCoeffs(args);
    const label n = this->size_;
    // (No return on ranks without faces: they may send sampled cells.)
    if (!args.internal) return;
    if (this->samplesFaces_ && !args.boundary) return;
    T* field = const_cast<T*>(static_cast<const T*>(args.internal));
    const label nc = cells_.size();
    if (push_) {
        // The patch's new values (the mapped values, after setAverage).
        if (nc > 0)
            assignCellsKernel(nc, cells_.data(), cellFace_.data(), static_cast<const T*>(this->refValue().data()),
                              field);
        return;
    }
    // The sampled faces' cells, gathered before any of them is written.
    const T* cellsSource = this->sampledField(args, true);
    gatherOwnerKernel(this->ctx_.mesh().view(), n, this->sampleCells_.data(), cellsSource, buf_.data());
    this->exchangeRemote(cellsSource, buf_.data(), true);
    if (nc > 0) assignCellsKernel(nc, cells_.data(), cellFace_.data(), static_cast<const T*>(buf_.data()), field);
}

template class MappedInternalValuePatchField<scalar>;
template class MappedInternalValuePatchField<Vec3>;

// ------------------------------------------ pressurePIDControlInletVelocity
PressurePIDControlInletVelocityPatchField::PressurePIDControlInletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                                     const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, withValue(spec), "pressurePIDControlInletVelocity") {
    const char* type = "pressurePIDControlInletVelocity";
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, type);
    upstream_ = d.get<std::string>("upstream");
    downstream_ = d.get<std::string>("downstream");
    deltaP_ = d.get<scalar>("deltaP");
    shapeFactor_ = d.getOrDefault<scalar>("shapeFactor", 0);
    pName_ = word(d, "p", "p");
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "none");
    P_ = d.get<scalar>("P");
    I_ = d.get<scalar>("I");
    D_ = d.get<scalar>("D");
    error_ = d.getOrDefault<scalar>("error", 0);
    errorIntegral_ = d.getOrDefault<scalar>("errorIntegral", 0);
    timeIndex_ = ctx.registry().timeIndex();
    // The flow rate of the file's value: -gSum(U & Sf), the whole patch.
    scalar q = 0;
    if (size_ > 0) {
        const std::vector<Vec3> v = refValue().toHost();
        std::vector<Vec3> Sf(static_cast<std::size_t>(size_));
        mem::copyBackendToHost(Sf.data(), ctx.mesh().view().Sf + start_, sizeof(Vec3) * Sf.size());
        for (label i = 0; i < size_; ++i) q += dot(v[i], Sf[i]);
    }
    Q_ = -parallel::sum(q);
}

void PressurePIDControlInletVelocityPatchField::resolveZones() {
    const char* type = "pressurePIDControlInletVelocity";
    const std::vector<io::Zone>* zones = ctx_.faceZones();
    const FvMesh& mesh = ctx_.mesh();
    const FvMeshView m = mesh.view();
    // PolyMesh face -> FvMesh face.
    const std::vector<label>& polyOf = mesh.polyFaces();
    label nPoly = 0;
    for (label f : polyOf) nPoly = std::max(nPoly, f + 1);
    std::vector<label> fvOf(static_cast<std::size_t>(nPoly), -1);
    for (std::size_t f = 0; f < polyOf.size(); ++f) {
        if (polyOf[f] >= 0) fvOf[static_cast<std::size_t>(polyOf[f])] = static_cast<label>(f);
    }
    const label nIntPoly = mesh.nPolyInternalFaces();
    const label nInt = mesh.nInternalFaces();
    const auto build = [&](const std::string& name, ZoneFaces& z) {
        const io::Zone* zone = nullptr;
        if (zones) {
            for (const auto& fz : *zones)
                if (fz.name == name) zone = &fz;
        }
        if (!zone) {
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) + " (" + type + "): cannot find faceZone " +
                                     name);
        }
        for (label pf : zone->labels) {
            const label f = pf < nPoly ? fvOf[static_cast<std::size_t>(pf)] : -1;
            if (f < 0) throw std::runtime_error(std::string(type) + ": faceZone " + name + " face out of range");
            // OpenFOAM averages internal faces and the owner side of
            // coupled faces only (syncTools::getInternalOrMasterFaces):
            // faces on ordinary patches are skipped.
            if (pf >= nIntPoly && f >= nInt) continue;
            if (pf >= nIntPoly && f < nInt) {
                io::refuse("pressurePIDControlCoupledZone", "patch " + patchName(ctx_, patchi_) + ": " + type +
                                                                " faceZone " + name +
                                                                " has faces on a coupled patch (not supported)");
            }
            z.faces.push_back(f);
        }
        const std::size_t n = z.faces.size();
        z.owner.resize(n);
        z.neighbour.assign(n, -1);
        z.weight.assign(n, 0);
        z.magSf.resize(n);
        z.Cf.resize(n);
        std::vector<label> own(n), nei(n, 0);
        for (std::size_t k = 0; k < n; ++k) {
            const label f = z.faces[k];
            mem::copyBackendToHost(&z.magSf[k], m.magSf + f, sizeof(scalar));
            mem::copyBackendToHost(&z.Cf[k], m.Cf + f, sizeof(Vec3));
            mem::copyBackendToHost(&own[k], m.owner + f, sizeof(label));
            mem::copyBackendToHost(&nei[k], m.neighbour + f, sizeof(label));
            mem::copyBackendToHost(&z.weight[k], m.weights + f, sizeof(scalar));
        }
        if (n == 0) {
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) + " (" + type + "): faceZone " + name +
                                     " has no internal faces (faces on patches are not averaged)");
        }
        z.cellsOwn.assign(own);
        z.cellsNei.assign(nei);
        z.pOwn.resize(static_cast<label>(n));
        z.pNei.resize(static_cast<label>(n));
    };
    build(upstream_, up_);
    build(downstream_, down_);
    resolved_ = true;
}

// faceZoneAverage: area and area-weighted mean of the face centres and (if
// p is given) of the linearly interpolated pressure, summed in zone order.
void PressurePIDControlInletVelocityPatchField::zoneAverage(ZoneFaces& z, scalar& area, Vec3* x, scalar* p) {
    const std::size_t n = z.faces.size();
    std::vector<scalar> po, pn;
    if (p) {
        const VolField<scalar>* pf = ctx_.registry().scalarField(pName_);
        const label nn = static_cast<label>(n);
        if (nn > 0) {
            gatherKernel(nn, z.cellsOwn.data(), pf->internal().data(), z.pOwn.data());
            gatherKernel(nn, z.cellsNei.data(), pf->internal().data(), z.pNei.data());
        }
        po = z.pOwn.toHost();
        pn = z.pNei.toHost();
    }
    area = 0;
    Vec3 xs{0, 0, 0};
    scalar ps = 0;
    for (std::size_t k = 0; k < n; ++k) {
        const scalar da = z.magSf[k];
        area += da;
        if (x) xs = xs + z.Cf[k] * da;
        if (p) {
            // linearInterpolate: w (p_P - p_N) + p_N.
            const scalar v = z.weight[k] * (po[k] - pn[k]) + pn[k];
            ps += da * v;
        }
    }
    // OpenFOAM reduces the area and the weighted sums over every process
    // (faceZoneAverage: reduce(area), reduce(average)).
    scalar r[5] = {area, xs.x, xs.y, xs.z, ps};
    parallel::sum(r, 5);
    area = r[0];
    xs = Vec3{r[1], r[2], r[3]};
    ps = r[4];
    if (x) *x = xs / area;
    if (p) *p = ps / area;
}

void PressurePIDControlInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (!resolved_) resolveZones();
    const FieldRegistry& reg = ctx_.registry();
    const scalar deltaT = static_cast<scalar>(reg.deltaT());
    if (timeIndex_ != reg.timeIndex()) {
        timeIndex_ = reg.timeIndex();
        oldQ_ = Q_;
        oldError_ = error_;
        oldErrorIntegral_ = errorIntegral_;
    }
    // Host copies of this patch's geometry and current values.
    const FvMeshView m = ctx_.mesh().view();
    const std::size_t n = static_cast<std::size_t>(size_);
    std::vector<Vec3> Sf(n), U(n);
    std::vector<scalar> magSf(n);
    if (n > 0) {
        mem::copyBackendToHost(Sf.data(), m.Sf + start_, sizeof(Vec3) * n);
        mem::copyBackendToHost(magSf.data(), m.magSf + start_, sizeof(scalar) * n);
        const Vec3* b = args.boundary ? static_cast<const Vec3*>(args.boundary) + bstart_ : nullptr;
        if (b) {
            mem::copyBackendToHost(U.data(), b, sizeof(Vec3) * n);
        } else {
            U = refValue().toHost();
        }
    }
    scalar rho = 1;
    if (ctx_.registry().massFlux(phiName_)) {
        const scalar* r = patchValues(rhoName_);
        std::vector<scalar> rv(n);
        if (n > 0) mem::copyBackendToHost(rv.data(), r, sizeof(scalar) * n);
        scalar ra = 0, a = 0;
        for (std::size_t i = 0; i < n; ++i) {
            ra += rv[i] * magSf[i];
            a += magSf[i];
        }
        // gSum(rho magSf)/gSum(magSf): the whole patch in decomposed runs.
        rho = parallel::sum(ra) / parallel::sum(a);
    }
    scalar patchA = 0, q = 0;
    for (std::size_t i = 0; i < n; ++i) {
        patchA += magSf[i];
        q += dot(U[i], Sf[i]);
    }
    // gSum(magSf) and -gSum(U & Sf) over the whole patch.
    patchA = parallel::sum(patchA);
    Q_ = -parallel::sum(q);

    scalar Aa = 0, Ab = 0;
    Vec3 xa{}, xb{};
    zoneAverage(up_, Aa, &xa, nullptr);
    zoneAverage(down_, Ab, &xb, nullptr);
    const scalar L = mag(xa - xb);
    const scalar LbyALinear = L / (Aa - Ab) * std::log(Aa / Ab);
    const scalar LbyAStep = L / 2 * (1 / Aa + 1 / Ab);
    const scalar LbyA = (1 - shapeFactor_) * LbyALinear + shapeFactor_ * LbyAStep;

    const bool havePressure = reg.scalarField(pName_) != nullptr;
    scalar deltaP = deltaP_;
    if (havePressure) {
        scalar pa = 0, pb = 0;
        zoneAverage(up_, Aa, nullptr, &pa);
        zoneAverage(down_, Ab, nullptr, &pb);
        deltaP = pa - pb;
    }
    const bool steady = reg.schemes() && reg.schemes()->ddt("default").kind == DdtScheme::Kind::steadyState;
    scalar QTarget, QMeasured;
    const scalar a = (1 / (Ab * Ab) - 1 / (Aa * Aa)) / (2 * rho);
    if (!steady && havePressure) {
        const scalar b = LbyA / deltaT;
        const scalar c = -LbyA / deltaT * oldQ_;
        QTarget = (-b + std::sqrt(b * b - 4 * a * (c - deltaP_))) / (2 * a);
        QMeasured = (-b + std::sqrt(b * b - 4 * a * (c - deltaP))) / (2 * a);
    } else {
        QTarget = std::sqrt(deltaP_ / a);
        QMeasured = std::sqrt(deltaP / a);
    }
    error_ = QTarget - QMeasured;
    errorIntegral_ = oldErrorIntegral_ + scalar(0.5) * (error_ + oldError_);
    const scalar errorDifferential = oldError_ - error_;
    const scalar Qnew = QTarget + P_ * error_ + I_ * errorIntegral_ + D_ * errorDifferential;
    std::vector<Vec3> v(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 nf = Sf[i] / magSf[i];
        v[i] = -nf * Qnew / patchA;
    }
    if (n > 0) mem::copyHostToBackend(refValue().data(), v.data(), sizeof(Vec3) * n);
}

// ------------------------------------------------------ freestream U and p
namespace {
PatchFieldSpec<Vec3> freestreamVelocitySpec(const FvContext& ctx, label patchi, PatchFieldSpec<Vec3> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "freestreamVelocity");
    if (!d.found("freestreamValue"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": freestreamVelocity needs freestreamValue");
    s.refValue = readPatchValues<Vec3>(d, "freestreamValue", ctx.patches()[patchi].size);
    s.refGradient = {Vec3{0, 0, 0}};
    s.valueFraction = {scalar(1)};
    return s;
}
PatchFieldSpec<scalar> freestreamPressureSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "freestreamPressure");
    if (!d.found("freestreamValue"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": freestreamPressure needs freestreamValue");
    s.refValue = readPatchValues<scalar>(d, "freestreamValue", ctx.patches()[patchi].size);
    s.refGradient = {scalar(0)};
    // OpenFOAM (v1912, v2412 and 13 alike) starts from valueFraction 0:
    // zero gradient until the first update. It shows in a restart, where
    // SIMPLEC's snGrad(p) is taken before the pressure equation updates
    // the condition.
    s.valueFraction = {scalar(0)};
    return s;
}
}  // namespace

FluxCorrectedVelocityPatchField::FluxCorrectedVelocityPatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::zeroGradient, spec, "fluxCorrectedVelocity") {
    phiName_ = spec.dict ? word(*spec.dict, "phi", "phi") : std::string("phi");
    rhoName_ = spec.dict ? word(*spec.dict, "rho", "rho") : std::string("rho");
}

void FluxCorrectedVelocityPatchField::evaluate(const Vec3* internal, Vec3* boundary) const {
    if (size_ == 0) return;
    const SurfaceField<scalar>* phi = ctx_.registry().surfaceScalar(phiName_);
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* b = boundary + bstart_;
    if (!phi) {
        // Before the flux exists: zero gradient.
        parallel_for(size_, VELA_LAMBDA(label i) { b[i] = internal[m.owner[start + i]]; });
        return;
    }
    const scalar* ph = phi->values().data();
    // A mass flux (compressible solvers) is divided by the patch density,
    // as OpenFOAM's: n phi/(rho |Sf|).
    const scalar* rho = ctx_.registry().massFlux(phiName_) ? patchValues(rhoName_) : nullptr;
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 n = m.Sf[f] / m.magSf[f];
            const Vec3 u = internal[m.owner[f]];
            // (n phi)/(rho |Sf|) in OpenFOAM's order.
            const scalar d = rho ? rho[i] * m.magSf[f] : m.magSf[f];
            b[i] = u - n * dot(n, u) + n * ph[f] / d;
        });
}

FreestreamVelocityPatchField::FreestreamVelocityPatchField(const FvContext& ctx, label patchi,
                                                           const PatchFieldSpec<Vec3>& spec, const char* type)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::mixed, freestreamVelocitySpec(ctx, patchi, spec), type) {
    if (const io::Entry* e = spec.dict->findEntry("freestreamValue")) e->markUsed();
}

void FreestreamVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    // Blend by the direction of the adjacent cell velocity.
    if (size_ == 0 || !args.internal) return;
    if (io::foundationDialect()) {
        // OpenFOAM 13: by the mean of the face and its cell's velocity.
        const FvMeshView m = ctx_.mesh().view();
        const label s0 = start_;
        const Vec3* ub = static_cast<const Vec3*>(args.boundary) + bstart_;
        const Vec3* ui = static_cast<const Vec3*>(args.internal);
        scalar* vf = valueFraction().data();
        parallel_for(
            size_, VELA_LAMBDA(label i) {
                const label f = s0 + i;
                const Vec3 u = scalar(0.5) * (ui[m.owner[f]] + ub[i]);
                const scalar mu = mag(u);
                vf[i] = mu > scalar(0) ? scalar(0.5) - scalar(0.5) * dot(u, m.Sf[f]) / (mu * m.magSf[f]) : scalar(0.5);
            });
        return;
    }
    freestreamFractionKernel(ctx_.mesh().view(), start_, size_, static_cast<const Vec3*>(args.boundary) + bstart_,
                             scalar(-1), valueFraction().data());
}

MrfFreestreamVelocityPatchField::MrfFreestreamVelocityPatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<Vec3>& spec)
    : FreestreamVelocityPatchField(ctx, patchi, spec, "MRFFreestreamVelocity") {
    const io::Dictionary& d = *spec.dict;
    if (!d.found("freestreamValue0"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": MRFFreestreamVelocity needs freestreamValue0");
    U0_ = d.get<Vec3>("freestreamValue0");
    zone_ = d.getOrDefault<std::string>("MRFZoneName", "");
}

void MrfFreestreamVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const MRFZoneList* mrf = activeMrfZones();
    Vec3 Omega{};
    if (!mrf || !mrf->zoneOmega(zone_, ctx_.registry().time(), Omega))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": MRFFreestreamVelocity needs " +
                                 (zone_.empty() ? std::string("a single MRF zone") : "the MRF zone " + zone_));
    const double omega = static_cast<double>(mag(Omega));
    const Vec3 axis = Omega / static_cast<scalar>(omega);
    const double theta = ctx_.registry().time() * omega;
    const Vec3 r = static_cast<scalar>(std::cos(theta)) * U0_ - static_cast<scalar>(std::sin(theta)) * cross(axis, U0_);
    fillArray(refValue(), size_, r);
    FreestreamVelocityPatchField::updateCoeffs(args);
}

MrfSlipPatchField::MrfSlipPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "MRFslip") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "MRFslip");
    fromFile_ = d.found("value");
    zone_ = d.getOrDefault<std::string>("MRFZoneName", "");
}

void MrfSlipPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    if (!args.internal)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": MRFslip needs the cell values");
    const MRFZoneList* mrf = activeMrfZones();
    Vec3 Omega{}, origin{};
    if (!mrf || !mrf->zoneFrame(zone_, ctx_.registry().time(), Omega, origin))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": MRFslip needs " +
                                 (zone_.empty() ? std::string("a single MRF zone") : "the MRF zone " + zone_));
    const FvMeshView m = ctx_.mesh().view();
    const Vec3* uc = static_cast<const Vec3*>(args.internal);
    Vec3* o = refValue().data();
    const label s0 = start_;
    parallel_for(
        size_, VELA_LAMBDA(label k) {
            const label f = s0 + k;
            const Vec3 n = m.Sf[f] / m.magSf[f];
            const Vec3 r = cross(Omega, m.Cf[f] - origin);
            const Vec3 u = uc[m.owner[f]] - r;
            // transform(I - 2 sqr(n), u), with OpenFOAM's tensor arithmetic.
            const scalar txx = scalar(1) - scalar(2) * (n.x * n.x), txy = -(scalar(2) * (n.x * n.y)),
                         txz = -(scalar(2) * (n.x * n.z)), tyx = -(scalar(2) * (n.y * n.x)),
                         tyy = scalar(1) - scalar(2) * (n.y * n.y), tyz = -(scalar(2) * (n.y * n.z)),
                         tzx = -(scalar(2) * (n.z * n.x)), tzy = -(scalar(2) * (n.z * n.y)),
                         tzz = scalar(1) - scalar(2) * (n.z * n.z);
            const Vec3 t{txx * u.x + txy * u.y + txz * u.z, tyx * u.x + tyy * u.y + tyz * u.z,
                         tzx * u.x + tzy * u.y + tzz * u.z};
            o[k] = (u + t) / scalar(2) + r;
        });
}

// ------------------------------------------------------------- SRF
namespace {
const SrfFrame& needSrf(const FvContext& ctx, label patchi, const char* type) {
    const SrfFrame* f = srfFrame();
    if (!f)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type +
                                 " needs a rotating frame (SRFSimpleFoam, SRFPimpleFoam)");
    return *f;
}
}  // namespace

namespace {
std::vector<Vec3> srfVelocityTarget(const FvContext& ctx, label patchi,
                                    const std::shared_ptr<const io::Dictionary>& dict, bool wall) {
    const char* type = wall ? "SRFWallVelocity" : "SRFVelocity";
    const io::Dictionary& d = *needDict(ctx, patchi, dict, type);
    const label n = ctx.patches()[patchi].size;
    const label start = ctx.patches()[patchi].start;
    const auto& g = ctx.mesh().hostGeometry();
    std::vector<Vec3> v;
    if (wall) {
        const SrfFrame& f = needSrf(ctx, patchi, type);
        v.resize(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) {
            const std::size_t k = static_cast<std::size_t>(start + i);
            const Vec3 up = -srfVelocity(f.omega, f.origin, f.axis, g.faceCentres[k]);
            const Vec3 nf = g.faceAreas[k] / mag(g.faceAreas[k]);
            v[static_cast<std::size_t>(i)] = up - nf * dot(nf, up);
        }
        return v;
    }
    v = readPatchValues<Vec3>(d, "inletValue", n);
    if (v.size() == 1) v.assign(static_cast<std::size_t>(n), v.empty() ? Vec3{} : v[0]);
    if (!d.get<bool>("relative")) {
        const SrfFrame& f = needSrf(ctx, patchi, type);
        for (label i = 0; i < n; ++i)
            v[static_cast<std::size_t>(i)] =
                -srfVelocity(f.omega, f.origin, f.axis, g.faceCentres[static_cast<std::size_t>(start + i)]) +
                v[static_cast<std::size_t>(i)];
    }
    return v;
}

PatchFieldSpec<Vec3> srfVelocitySpec(const std::vector<Vec3>& target, PatchFieldSpec<Vec3> s) {
    if (s.value.empty()) s.value = target;
    return s;
}
}  // namespace

SrfVelocityPatchField::SrfVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec,
                                             bool wall)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue,
                            srfVelocitySpec(srfVelocityTarget(ctx, patchi, spec.dict, wall), spec),
                            wall ? "SRFWallVelocity" : "SRFVelocity") {
    target_.assign(srfVelocityTarget(ctx, patchi, spec.dict, wall));
}

void SrfVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ > 0) mem::copyBackendToBackend(refValue().data(), target_.data(), sizeof(Vec3) * size_);
}

// ------------------------------------------- adjointShapeOptimizationFoam
namespace {
template <class T>
PatchFieldSpec<T> needFileValue(const FvContext& ctx, label patchi, PatchFieldSpec<T> s, const char* type) {
    needDict(ctx, patchi, s.dict, type);
    if (s.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs value");
    return s;
}

const scalar* boundaryFlux(const FvContext& ctx, label patchi, const char* type, const std::string& name,
                           label bstart) {
    const SurfaceField<scalar>* f = ctx.registry().surfaceScalar(name);
    if (!f) throw std::runtime_error("patch " + patchName(ctx, patchi) + " (" + type + "): needs field " + name);
    return f->boundaryData() + bstart;
}

const Vec3* boundaryVector(const FvContext& ctx, label patchi, const char* type, const std::string& name) {
    const VolField<Vec3>* f = ctx.registry().vectorField(name);
    if (!f) throw std::runtime_error("patch " + patchName(ctx, patchi) + " (" + type + "): needs field " + name);
    return f->boundary().data();
}

void adjointPressureKernel(const FvMeshView m, label start, label n, const scalar* phi, const scalar* phia,
                           const Vec3* U, const Vec3* Ua, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar ms = m.magSf[start + i];
            out[i] = (phia[i] / ms - scalar(1)) * phi[i] / ms + dot(U[i], Ua[i]);
        });
}

void adjointVelocityKernel(const FvMeshView m, label start, label n, const scalar* phia, const Vec3* U, Vec3* out) {
    // SMALL: v1912 1e-15, OpenFOAM 13 small (DBL_EPSILON).
    const scalar small = io::foundationDialect() || io::foundationLegacy()
                             ? scalar(std::numeric_limits<double>::epsilon())
                             : scalar(1e-15);
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 Sf = m.Sf[start + i];
            const scalar ms = m.magSf[start + i];
            const Vec3 nf = Sf / ms;
            const scalar Un = absS(dot(nf, U[i]));
            const Vec3 UtHat = (U[i] - nf * Un) / (Un + small);
            out[i] = phia[i] * Sf / (ms * ms) + UtHat;
        });
}
}  // namespace

AdjointOutletPressurePatchField::AdjointOutletPressurePatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, needFileValue(ctx, patchi, spec, "adjointOutletPressure"),
                              "adjointOutletPressure") {}

void AdjointOutletPressurePatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const char* t = "adjointOutletPressure";
    const label b0 = boundaryStart();
    adjointPressureKernel(ctx_.mesh().view(), start_, size_, boundaryFlux(ctx_, patchi_, t, "phi", b0),
                          boundaryFlux(ctx_, patchi_, t, "phia", b0), boundaryVector(ctx_, patchi_, t, "U") + b0,
                          boundaryVector(ctx_, patchi_, t, "Ua") + b0, refValue().data());
}

AdjointOutletVelocityPatchField::AdjointOutletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needFileValue(ctx, patchi, spec, "adjointOutletVelocity"),
                            "adjointOutletVelocity") {}

void AdjointOutletVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const char* t = "adjointOutletVelocity";
    const label b0 = boundaryStart();
    adjointVelocityKernel(ctx_.mesh().view(), start_, size_, boundaryFlux(ctx_, patchi_, t, "phia", b0),
                          boundaryVector(ctx_, patchi_, t, "U") + b0, refValue().data());
}

namespace {
PatchFieldSpec<Vec3> srfFreestreamSpec(const FvContext& ctx, label patchi, PatchFieldSpec<Vec3> s) {
    needDict(ctx, patchi, s.dict, "SRFFreestreamVelocity");
    s.refValue = s.value.empty() ? std::vector<Vec3>{Vec3{}} : s.value;
    s.refGradient = {Vec3{}};
    s.valueFraction = {scalar(1)};
    return s;
}
}  // namespace

SrfFreestreamVelocityPatchField::SrfFreestreamVelocityPatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::mixed, srfFreestreamSpec(ctx, patchi, spec), "SRFFreestreamVelocity") {
    const io::Dictionary& d = *spec.dict;
    relative_ = d.getOrDefault<bool>("relative", false);
    UInf_ = d.get<Vec3>("UInf");
    (void)d.getOrDefault<std::string>("phi", "phi");
}

void SrfFreestreamVelocityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const SrfFrame& f = needSrf(ctx_, patchi_, "SRFFreestreamVelocity");
    const auto& g = ctx_.mesh().hostGeometry();
    std::vector<Vec3> ref(static_cast<std::size_t>(size_));
    std::vector<scalar> frac(static_cast<std::size_t>(size_));
    Vec3 uInf = UInf_;
    if (f.transient) {
        const double theta = ctx_.registry().time() * static_cast<double>(mag(f.omega));
        uInf =
            static_cast<scalar>(std::cos(theta)) * UInf_ + static_cast<scalar>(std::sin(theta)) * cross(f.axis, UInf_);
    }
    for (label i = 0; i < size_; ++i) {
        const std::size_t k = static_cast<std::size_t>(start_ + i);
        Vec3 r = uInf;
        if (f.transient || !relative_) r = uInf - srfVelocity(f.omega, f.origin, f.axis, g.faceCentres[k]);
        ref[static_cast<std::size_t>(i)] = r;
        frac[static_cast<std::size_t>(i)] = dot(r, g.faceAreas[k]) >= 0 ? scalar(0) : scalar(1);
    }
    toDevice(refValue(), ref, size_);
    toDevice(valueFraction(), frac, size_);
    markCoeffsSet();
}

FreestreamPressurePatchField::FreestreamPressurePatchField(const FvContext& ctx, label patchi,
                                                           const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, freestreamPressureSpec(ctx, patchi, spec),
                              "freestreamPressure") {
    UName_ = word(*spec.dict, "U", "U");
    supersonic_ = spec.dict->getOrDefault<bool>("supersonic", false);
    if (const io::Entry* e = spec.dict->findEntry("freestreamValue")) e->markUsed();
}

void FreestreamPressurePatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const VolField<Vec3>* U = ctx_.registry().vectorField(UName_);
    if (!U) return;  // keeps the initial fixed value until U is available
    // Blend by the direction of U's patch values, whatever condition U has
    // there (OpenFOAM looks up the patch field's values only).
    freestreamFractionKernel(ctx_.mesh().view(), start_, size_, U->boundary().data() + bstart_,
                             supersonic_ ? scalar(-1) : scalar(1), valueFraction().data());
}

// ------------------------------------------------- advective / waveTransmissive
namespace {
template <class T>
void copyKernel(label n, const T* src, T* dst) {
    parallel_for(n, VELA_LAMBDA(label i) { dst[i] = src[i]; });
}

// scheme: 0 Euler/CrankNicolson, 1 backward, 2 localEuler (rDeltaT: cell
// values, taken at the face owner as OpenFOAM's extrapolatedCalculated
// boundary of rDeltaT).
template <class T>
void advectiveKernel(const FvMeshView m, label start, label n, const scalar* phi, const scalar* rho, const scalar* psi,
                     scalar gamma, scalar constSpeed, int scheme, scalar dt, const scalar* rDeltaT, scalar lInf,
                     T fieldInf, const T* old, const T* oldOld, T* rv, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            scalar speed = !phi ? constSpeed : rho ? phi[i] / (rho[i] * m.magSf[f]) : phi[i] / m.magSf[f];
            if (psi) speed += std::sqrt(gamma / psi[i]);
            const scalar w = maxS(speed, scalar(0));
            // Time step of the face: deltaT, or 1/rDeltaT of its cell.
            const scalar t = scheme == 2 ? scalar(1) / rDeltaT[m.owner[f]] : dt;
            const scalar alpha = w * t * m.deltaCoeffs[f];
            const scalar k = lInf > 0 ? w * t / lInf : scalar(0);
            if (scheme == 1) {
                rv[i] = (scalar(2) * old[i] - scalar(0.5) * oldOld[i] + k * fieldInf) / (scalar(1.5) + k);
                vf[i] = (scalar(1.5) + k) / (scalar(1.5) + alpha + k);
            } else {
                rv[i] = (old[i] + k * fieldInf) / (scalar(1) + k);
                vf[i] = (scalar(1) + k) / (scalar(1) + alpha + k);
            }
        });
}

template <class T>
PatchFieldSpec<T> advectiveSpec(PatchFieldSpec<T> s, label n) {
    // As OpenFOAM's constructor: refValue = the value (or the cell values,
    // set at the first evaluation), refGrad 0, valueFraction 0.
    s.refValue = s.value.empty() ? std::vector<T>{FieldTraits<T>::uniform(0)} : s.value;
    s.refGradient = {FieldTraits<T>::uniform(0)};
    s.valueFraction = {scalar(0)};
    (void)n;
    return s;
}
}  // namespace

template <class T>
AdvectivePatchField<T>::AdvectivePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec,
                                            bool waveTransmissive, bool acoustic)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::mixed, advectiveSpec(spec, ctx.patches()[patchi].size),
                         acoustic           ? "acousticWaveTransmissive"
                         : waveTransmissive ? "waveTransmissive"
                                            : "advective"),
      wave_(waveTransmissive),
      valueGiven_(!spec.value.empty()),
      fieldName_(spec.fieldName),
      startIndex_(ctx.registry().timeIndex()) {
    const std::string type = this->type();
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, type);
    if (acoustic) {
        if (!d.found("advectiveSpeed"))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs advectiveSpeed");
        speed_ = static_cast<scalar>(d.get<double>("advectiveSpeed"));
    } else {
        phiName_ = word(d, "phi", "phi");
        rhoName_ = word(d, "rho", "rho");
    }
    if (wave_) {
        psiName_ = word(d, "psi", "thermo:psi");
        if (!d.found("gamma"))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": waveTransmissive needs gamma");
        gamma_ = static_cast<scalar>(d.get<double>("gamma"));
    }
    if (d.found("lInf")) {
        lInf_ = static_cast<scalar>(d.get<double>("lInf"));
        if (!d.found("fieldInf"))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " with lInf needs fieldInf");
        fieldInf_ = readPatchValues<T>(d, "fieldInf", 1).at(0);
        if (lInf_ < 0) {
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs a positive lInf, got " +
                                     std::to_string(lInf_));
        }
    }
    // Older cases name the field; OpenFOAM v1912 ignores the entry.
    if (const io::Entry* e = d.findEntry("field")) e->markUsed();
    if (const io::Entry* e = d.findEntry("refValue")) e->markUsed();
    if (const io::Entry* e = d.findEntry("refGradient")) e->markUsed();
    if (const io::Entry* e = d.findEntry("valueFraction")) e->markUsed();
}

template <class T>
void AdvectivePatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    const label n = this->size_;
    if (n == 0) return;
    const FieldRegistry& reg = this->ctx_.registry();
    const T* current = nullptr;
    if (args.boundary) {
        current = static_cast<const T*>(args.boundary) + this->bstart_;
    } else if constexpr (std::is_same_v<T, scalar>) {
        if (const VolField<scalar>* f = reg.scalarField(fieldName_)) current = f->boundary().data() + this->bstart_;
    } else {
        if (const VolField<Vec3>* f = reg.vectorField(fieldName_)) current = f->boundary().data() + this->bstart_;
    }
    if (!current) {
        this->updated_ = false;
        return;
    }
    // Before the first time step (setup evaluations) the condition keeps
    // its value: OpenFOAM evaluates it only inside the time loop.
    if (reg.timeIndex() <= startIndex_ || !reg.schemes()) {
        copyKernel(n, current, this->refValue().data());
        fillArray(this->valueFraction(), n, scalar(1));
        return;
    }
    inLoop_ = true;
    // OpenFOAM's oldTime() boundary values: those at the end of the last
    // time step, i.e. the values before this step's first evaluation.
    if (snapshotIndex_ != reg.timeIndex()) {
        if (snapshotIndex_ < 0) {
            old_.resize(n);
            oldOld_.resize(n);
            copyKernel(n, current, old_.data());
            // A restart's <field>_0 is the old-old level of the first step.
            const auto* r = static_cast<const Array<T>*>(reg.restartOldBoundary(fieldName_));
            copyKernel(n, r ? r->data() + this->bstart_ : current, oldOld_.data());
        } else {
            std::swap(old_, oldOld_);
            copyKernel(n, current, old_.data());
        }
        snapshotIndex_ = reg.timeIndex();
    }

    const DdtScheme ddt = reg.schemes()->ddt(fieldName_);
    int scheme = 0;
    const scalar* rDeltaT = nullptr;
    switch (ddt.kind) {
        case DdtScheme::Kind::Euler:
        case DdtScheme::Kind::CrankNicolson:
            break;
        case DdtScheme::Kind::backward:
            scheme = 1;
            // OpenFOAM 13: the backward form reads the field's old-old
            // boundary, which makes its old-old level, so the field's next
            // backward ddt, even on the first step, is backward (see
            // VolField::markBackwardDdt).
            if (io::foundationDialect()) {
                if constexpr (std::is_same_v<T, scalar>) {
                    if (const VolField<scalar>* f = reg.scalarField(fieldName_)) f->markBackwardDdt();
                } else {
                    if (const VolField<Vec3>* f = reg.vectorField(fieldName_)) f->markBackwardDdt();
                }
            }
            break;
        case DdtScheme::Kind::localEuler: {
            scheme = 2;
            const VolField<scalar>* r = reg.scalarField("rDeltaT");
            if (!r)
                throw std::runtime_error("patch " + patchName(this->ctx_, this->patchi_) + ": " + this->type() +
                                         " with localEuler needs the solver's rDeltaT field");
            rDeltaT = r->internal().data();
            break;
        }
        default:
            throw std::runtime_error("patch " + patchName(this->ctx_, this->patchi_) + ": " + this->type() +
                                     " does not support the ddt scheme of " + fieldName_ +
                                     " (Euler, CrankNicolson, backward or localEuler)");
    }
    const bool acoustic = speed_ >= 0;
    const scalar* phi = acoustic ? nullptr : this->patchFlux(args, phiName_);
    const scalar* rho = !acoustic && reg.massFlux(phiName_) ? this->patchValues(rhoName_) : nullptr;
    const scalar* psi = wave_ ? this->patchValues(psiName_) : nullptr;
    advectiveKernel(this->ctx_.mesh().view(), this->start_, n, phi, rho, psi, gamma_, speed_, scheme,
                    static_cast<scalar>(reg.deltaT()), rDeltaT, lInf_, fieldInf_, old_.data(), oldOld_.data(),
                    this->refValue().data(), this->valueFraction().data());
}

template <class T>
void AdvectivePatchField<T>::snGrad(const T* internal, T* out) const {
    if (inLoop_) {
        MixedPatchField<T>::snGrad(internal, out);
        return;
    }
    T* o = out + this->bstart_;
    parallel_for(this->size_, VELA_LAMBDA(label i) { o[i] = T{}; });
}

// ------------------------------------------------- turbulence inlet values
namespace {
PatchFieldSpec<scalar> turbulentInletSpec(PatchFieldSpec<scalar> s) {
    // refValue is computed in updateCoeffs; start from the file value.
    s.inletValue = s.value.empty() ? std::vector<scalar>{scalar(0)} : s.value;
    return s;
}
const char* turbulentInletName(TurbulentInletPatchField::Model m) {
    switch (m) {
        case TurbulentInletPatchField::Model::intensityK:
            return "turbulentIntensityKineticEnergyInlet";
        case TurbulentInletPatchField::Model::mixingLengthEpsilon:
            return "turbulentMixingLengthDissipationRateInlet";
        default:
            return "turbulentMixingLengthFrequencyInlet";
    }
}
}  // namespace

TurbulentInletPatchField::TurbulentInletPatchField(const FvContext& ctx, label patchi, Model model,
                                                   const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::inletOutlet, turbulentInletSpec(spec), turbulentInletName(model)),
      model_(model) {
    const std::string type = turbulentInletName(model);
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, type);
    const char* key = model == Model::intensityK ? "intensity" : "mixingLength";
    if (!d.found(key)) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs " + key);
    coeff_ = static_cast<scalar>(d.get<double>(key));
    if (model == Model::intensityK) {
        if (coeff_ < 0 || coeff_ > 1) {
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": intensity must be in [0, 1], got " +
                                     std::to_string(coeff_));
        }
        sourceName_ = word(d, "U", "U");
    } else {
        if (!(coeff_ > 0))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": mixingLength must be positive");
        sourceName_ = word(d, "k", "k");
        // Older cases give Cmu here; OpenFOAM v1912 takes it from the
        // turbulence model's coefficients instead (updateCoeffs). The
        // Foundation's condition (OpenFOAM 13, 14) reads its own.
        const double cmu = d.getOrDefault<double>("Cmu", 0.09);
        if (io::foundationDialect()) {
            dictCmu_ = true;
            Cmu_ = static_cast<scalar>(cmu);
        }
    }
}

void TurbulentInletPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const bool velocity = model_ == Model::intensityK;
    if (!dictCmu_) Cmu_ = static_cast<scalar>(ctx_.registry().turbulenceCmu());
    turbulentInletKernel(size_, static_cast<int>(model_), coeff_, Cmu_, velocity ? nullptr : patchValues(sourceName_),
                         velocity ? patchVectorValues(sourceName_) : nullptr, refValue().data());
    MixedPatchField<scalar>::updateCoeffs(args);  // valueFraction from the flux
}

// ------------------------------------------------------------------ wedge
// Rotation from a to b in their plane, s I + (1 - s) n3 n3/|n3|^2 + (b a - a b)
// with s = a.b, n3 = a x b, evaluated term by term as OpenFOAM's
// rotationTensor (b need not be a unit vector: a wedge's average normal).
Tensor rotationTensor(const Vec3& a, const Vec3& b) {
    const scalar s = dot(a, b);
    const Vec3 v = cross(a, b);
    const scalar s2 = magSqr(v);
    if (!(s2 > scalar(1e-15))) {
        if (s >= 0) return Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1);
        throw std::runtime_error("rotationTensor: opposite vectors");
    }
    const scalar k = 1 - s;
    const auto term = [&](scalar d, scalar vi, scalar vj, scalar bi, scalar aj, scalar ai, scalar bj) {
        return (s * d + k * (vi * vj) / s2) + (bi * aj - ai * bj);
    };
    return Tensor(term(1, v.x, v.x, b.x, a.x, a.x, b.x), term(0, v.x, v.y, b.x, a.y, a.x, b.y),
                  term(0, v.x, v.z, b.x, a.z, a.x, b.z), term(0, v.y, v.x, b.y, a.x, a.y, b.x),
                  term(1, v.y, v.y, b.y, a.y, a.y, b.y), term(0, v.y, v.z, b.y, a.z, a.y, b.z),
                  term(0, v.z, v.x, b.z, a.x, a.z, b.x), term(0, v.z, v.y, b.z, a.y, a.z, b.y),
                  term(1, v.z, v.z, b.z, a.z, a.z, b.z));
}

void wedgeTransforms(const Vec3& n, Tensor& faceT, Tensor& cellT) {
    // Centre-plane normal: components of the wedge normal larger than 1/2
    // in magnitude, reduced by 1/2 (the coordinate axis the normal leans to).
    auto part = [](scalar x) {
        return x > 0 ? maxS(x, scalar(0.5)) - scalar(0.5) : -(maxS(-x, scalar(0.5)) - scalar(0.5));
    };
    Vec3 c{part(n.x), part(n.y), part(n.z)};
    const scalar mc = mag(c);
    if (!(mc > 0)) throw std::runtime_error("wedge: cannot find the centre plane (wedge angle too large)");
    c = c / mc;
    faceT = rotationTensor(c, n);
    // cellT = faceT . faceT
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k) s += faceT[3 * i + k] * faceT[3 * k + j];
            r[3 * i + j] = s;
        }
    cellT = r;
}

template <class T>
WedgePatchField<T>::WedgePatchField(const FvContext& ctx, label patchi) : PatchField<T>(ctx, patchi) {
    refresh();
}

template <class T>
void WedgePatchField<T>::refresh() const {
    if (moves_ == this->ctx_.meshMoves()) return;
    moves_ = this->ctx_.meshMoves();
    auto& cache = this->ctx_.wedgeTransformCache();
    if (const auto it = cache.find(this->patchi_); it != cache.end()) {
        faceT_ = it->second.first;
        cellT_ = it->second.second;
        return;
    }
    // The average of the face unit normals over all ranks (OpenFOAM's
    // gAverage, not renormalised: a slightly warped wedge keeps |n| < 1).
    const auto& g = this->ctx_.mesh().hostGeometry().faceAreas;
    scalar s[3] = {0, 0, 0};
    for (label i = 0; i < this->size_; ++i) {
        const Vec3 nf = g[this->start_ + i] / mag(g[this->start_ + i]);
        s[0] += nf.x;
        s[1] += nf.y;
        s[2] += nf.z;
    }
    parallel::sum(s, 3);
    const long long n = parallel::sum(static_cast<long long>(this->size_));
    if (n == 0) {
        faceT_ = cellT_ = Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1);
    } else {
        const scalar rn = scalar(n);
        wedgeTransforms(Vec3{s[0] / rn, s[1] / rn, s[2] / rn}, faceT_, cellT_);
    }
    cache.emplace(this->patchi_, std::make_pair(faceT_, cellT_));
}

namespace {
// Rotated value (scalars unchanged, vectors R v, tensors R v R^T) and the
// implicit diagonal 0.5 diag(I - cellT) (tensors: none, they are only
// evaluated, never solved for).
VELA_HD inline scalar rotate(const Tensor&, scalar v) { return v; }
VELA_HD inline Vec3 rotate(const Tensor& R, const Vec3& v) { return dot(R, v); }
VELA_HD inline Tensor rotate(const Tensor& R, const Tensor& v) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k)
                for (int l = 0; l < 3; ++l) s += R[3 * i + k] * v[3 * k + l] * R[3 * j + l];
            r[3 * i + j] = s;
        }
    return r;
}
// Symmetric tensors: R s R^T as OpenFOAM's transform(tensor, symmTensor)
// (row i of R s, dotted with row j of R).
VELA_HD inline scalar symmAt(const SymmTensor& s, int i, int j) {
    const int k = i <= j ? (i == 0 ? j : (i == 1 ? 2 + j : 5)) : (j == 0 ? i : (j == 1 ? 2 + i : 5));
    return s[k];
}
VELA_HD inline SymmTensor rotate(const Tensor& R, const SymmTensor& s) {
    scalar rs[9];
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            rs[3 * i + k] =
                R[3 * i] * symmAt(s, 0, k) + R[3 * i + 1] * symmAt(s, 1, k) + R[3 * i + 2] * symmAt(s, 2, k);
    scalar r[6];
    const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {0, 1, 2, 1, 2, 2};
    for (int m = 0; m < 6; ++m)
        r[m] = rs[3 * I[m]] * R[3 * J[m]] + rs[3 * I[m] + 1] * R[3 * J[m] + 1] + rs[3 * I[m] + 2] * R[3 * J[m] + 2];
    return {r[0], r[1], r[2], r[3], r[4], r[5]};
}
VELA_HD inline scalar wedgeDiag(const Tensor&, scalar) { return 0; }
// OpenFOAM's snGradTransformDiag for rank 2: symm(d d) with
// d = 0.5 diag(I - cellT).
VELA_HD inline SymmTensor wedgeDiag(const Tensor& cT, const SymmTensor&) {
    const scalar dx = scalar(0.5) * (1 - cT.xx), dy = scalar(0.5) * (1 - cT.yy), dz = scalar(0.5) * (1 - cT.zz);
    return {dx * dx, dx * dy, dx * dz, dy * dy, dy * dz, dz * dz};
}
VELA_HD inline Vec3 wedgeDiag(const Tensor& cT, const Vec3&) {
    return {scalar(0.5) * (1 - cT.xx), scalar(0.5) * (1 - cT.yy), scalar(0.5) * (1 - cT.zz)};
}
VELA_HD inline Tensor wedgeDiag(const Tensor&, const Tensor&) { return Tensor{}; }

template <class T>
void wedgeEvaluate(const FvMeshView m, label start, label n, Tensor fT, const T* internal, T* b) {
    parallel_for(n, VELA_LAMBDA(label i) { b[i] = rotate(fT, internal[m.owner[start + i]]); });
}
template <class T>
void wedgeVIC(label n, Tensor cT, T* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = FieldTraits<T>::uniform(1) - wedgeDiag(cT, T{}); });
}
template <class T>
void wedgeVBC(const FvMeshView m, label start, label n, Tensor fT, Tensor cT, const T* internal, T* o) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const T iF = internal[m.owner[start + i]];
            const T vic = FieldTraits<T>::uniform(1) - wedgeDiag(cT, T{});
            o[i] = rotate(fT, iF) - cmptMultiply(vic, iF);
        });
}
template <class T>
void wedgeGIC(const FvMeshView m, label start, label n, Tensor cT, T* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = -m.deltaCoeffs[start + i] * wedgeDiag(cT, T{}); });
}
template <class T>
void wedgeSnGrad(const FvMeshView m, label start, label n, Tensor cT, const T* internal, T* o) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const T iF = internal[m.owner[f]];
            o[i] = (rotate(cT, iF) - iF) * (scalar(0.5) * m.deltaCoeffs[f]);
        });
}
template <class T>
void wedgeGBC(const FvMeshView m, label start, label n, Tensor cT, const T* internal, T* o) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar dc = m.deltaCoeffs[f];
            const T iF = internal[m.owner[f]];
            const T snGrad = (rotate(cT, iF) - iF) * (scalar(0.5) * dc);
            const T gic = -dc * wedgeDiag(cT, T{});
            o[i] = snGrad - cmptMultiply(gic, iF);
        });
}
}  // namespace

template <class T>
void WedgePatchField<T>::snGrad(const T* internal, T* out) const {
    wedgeSnGrad(this->ctx_.mesh().view(), this->start_, this->size_, cellT(), internal, out + this->bstart_);
}
template <class T>
void WedgePatchField<T>::evaluate(const T* internal, T* boundary) const {
    wedgeEvaluate(this->ctx_.mesh().view(), this->start_, this->size_, faceT(), internal, boundary + this->bstart_);
}
template <class T>
void WedgePatchField<T>::valueInternalCoeffs(T* out) const {
    wedgeVIC(this->size_, cellT(), out + this->bstart_);
}
template <class T>
void WedgePatchField<T>::valueBoundaryCoeffs(const T* internal, const T*, T* out) const {
    wedgeVBC(this->ctx_.mesh().view(), this->start_, this->size_, faceT(), cellT(), internal, out + this->bstart_);
}
template <class T>
void WedgePatchField<T>::gradientInternalCoeffs(T* out) const {
    wedgeGIC(this->ctx_.mesh().view(), this->start_, this->size_, cellT(), out + this->bstart_);
}
template <class T>
void WedgePatchField<T>::gradientBoundaryCoeffs(const T* internal, const T*, T* out) const {
    wedgeGBC(this->ctx_.mesh().view(), this->start_, this->size_, cellT(), internal, out + this->bstart_);
}

// ------------------------------------------------- partialSlip / maxwellSlipU
namespace {

constexpr scalar piByTwo = scalar(1.5707963267948966);

// (I - nn) & v, as OpenFOAM's transform(I - sqr(n), v) (tensor rows).
VELA_HD inline Vec3 tangential(const Vec3& n, const Vec3& v) {
    const scalar xx = 1 - n.x * n.x, xy = -(n.x * n.y), xz = -(n.x * n.z);
    const scalar yx = -(n.y * n.x), yy = 1 - n.y * n.y, yz = -(n.y * n.z);
    const scalar zx = -(n.z * n.x), zy = -(n.z * n.y), zz = 1 - n.z * n.z;
    return Vec3{xx * v.x + xy * v.y + xz * v.z, yx * v.x + yy * v.y + yz * v.z, zx * v.x + zy * v.y + zz * v.z};
}

// snGradTransformDiag: valueFraction + (1 - valueFraction)|n| (per component).
VELA_HD inline Vec3 partialSlipDiag(const Vec3& n, scalar w) {
    const Vec3 a{n.x < 0 ? -n.x : n.x, n.y < 0 ? -n.y : n.y, n.z < 0 ? -n.z : n.z};
    return w * Vec3{1, 1, 1} + (1 - w) * a;
}

// op 0: value, 1: valueInternalCoeffs, 2: valueBoundaryCoeffs,
// 3: gradientInternalCoeffs, 4: gradientBoundaryCoeffs.
void partialSlipKernel(const FvMeshView m, label start, label n, int op, const Vec3* rv, const scalar* vf,
                       const Vec3* internal, const Vec3* boundary, Vec3* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const scalar w = vf[i];
            const scalar dc = m.deltaCoeffs[f];
            const Vec3 diag = partialSlipDiag(nf, w);
            switch (op) {
                case 0: {
                    const Vec3 Ui = internal[m.owner[f]];
                    out[i] = w * rv[i] + (1 - w) * tangential(nf, Ui);
                    break;
                }
                case 1:
                    out[i] = Vec3{1, 1, 1} - diag;
                    break;
                case 2: {
                    const Vec3 Ui = internal[m.owner[f]];
                    out[i] = boundary[i] - cmptMultiply(Vec3{1, 1, 1} - diag, Ui);
                    break;
                }
                case 3:
                    out[i] = -dc * diag;
                    break;
                default: {
                    const Vec3 Ui = internal[m.owner[f]];
                    const Vec3 snGrad = (w * rv[i] + (1 - w) * tangential(nf, Ui) - Ui) * dc;
                    out[i] = snGrad - cmptMultiply(-dc * diag, Ui);
                    break;
                }
            }
        });
}

// maxwellSlipU coefficients (gradT: cell gradient of T, taken at the face
// owner: its tangential part is that of the boundary gradient).
void maxwellSlipKernel(const FvMeshView m, label start, label n, scalar sigma, const scalar* psi, const scalar* mu,
                       const scalar* rho, const scalar* T, const Vec3* gradT, const Tensor* tau, const scalar* tauMu,
                       const Vec3* Uwall, Vec3* rv, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const scalar C1 = std::sqrt(psi[i] * piByTwo) * (2 - sigma) / sigma;
            const scalar nu = mu[i] / rho[i];
            vf[i] = 1 / (1 + m.deltaCoeffs[f] * C1 * nu);
            Vec3 r = Uwall[i];
            if (gradT) r = r - 3 * nu / (4 * T[i]) * tangential(nf, gradT[m.owner[f]]);
            if (tau) {
                const Tensor& t = tau[i];
                const Vec3 nt{nf.x * t.xx + nf.y * t.yx + nf.z * t.zx, nf.x * t.xy + nf.y * t.yy + nf.z * t.zy,
                              nf.x * t.xz + nf.y * t.yz + nf.z * t.zz};
                r = r - (tauMu ? tauMu[i] : scalar(1)) * C1 / rho[i] * tangential(nf, nt);
            }
            rv[i] = r;
        });
}

void smoluchowskiKernel(const FvMeshView m, label start, label n, scalar sigma, scalar gamma, scalar Pr,
                        const scalar* psi, const scalar* mu, const scalar* rho, const scalar* Twall, scalar* rv,
                        scalar* rg, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar C2 =
                mu[i] / rho[i] * std::sqrt(psi[i] * piByTwo) * 2 * gamma / Pr / (gamma + 1) * (2 - sigma) / sigma;
            vf[i] = 1 / (1 + m.deltaCoeffs[start + i] * C2);
            rv[i] = Twall[i];
            rg[i] = 0;
        });
}

scalar accommodation(const FvContext& ctx, label patchi, const io::Dictionary& d, const char* type) {
    const scalar s = static_cast<scalar>(d.get<double>("accommodationCoeff"));
    if (std::abs(s) < scalar(1e-15) || std::abs(s) > 2)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type +
                                 " has an unphysical accommodationCoeff (0 < accommodationCoeff <= 1)");
    return s;
}

}  // namespace

PartialSlipPatchField::PartialSlipPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec,
                                             std::string typeName)
    : PatchField<Vec3>(ctx, patchi), typeName_(std::move(typeName)) {
    fillArray(refValue_, size_, Vec3{});
    fillArray(valueFraction_, size_, scalar(1));
    if (typeName_ != "partialSlip") return;
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, typeName_);
    toDevice(valueFraction_, readPatchValues<scalar>(d, "valueFraction", size_), size_);
    if (d.found("refValue")) toDevice(refValue_, readPatchValues<Vec3>(d, "refValue", size_), size_);
    if (const io::Entry* e = d.findEntry("value")) e->markUsed();
}

void PartialSlipPatchField::evaluate(const Vec3* internal, Vec3* boundary) const {
    partialSlipKernel(ctx_.mesh().view(), start_, size_, 0, refValue_.data(), valueFraction_.data(), internal, nullptr,
                      boundary + bstart_);
}
void PartialSlipPatchField::valueInternalCoeffs(Vec3* out) const {
    partialSlipKernel(ctx_.mesh().view(), start_, size_, 1, refValue_.data(), valueFraction_.data(), nullptr, nullptr,
                      out + bstart_);
}
void PartialSlipPatchField::valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const {
    partialSlipKernel(ctx_.mesh().view(), start_, size_, 2, refValue_.data(), valueFraction_.data(), internal,
                      boundary + bstart_, out + bstart_);
}
void PartialSlipPatchField::gradientInternalCoeffs(Vec3* out) const {
    partialSlipKernel(ctx_.mesh().view(), start_, size_, 3, refValue_.data(), valueFraction_.data(), nullptr, nullptr,
                      out + bstart_);
}
void PartialSlipPatchField::gradientBoundaryCoeffs(const Vec3* internal, const Vec3*, Vec3* out) const {
    partialSlipKernel(ctx_.mesh().view(), start_, size_, 4, refValue_.data(), valueFraction_.data(), internal, nullptr,
                      out + bstart_);
}

MaxwellSlipUPatchField::MaxwellSlipUPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : PartialSlipPatchField(ctx, patchi, spec, "maxwellSlipU") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "maxwellSlipU");
    TName_ = word(d, "T", "T");
    rhoName_ = word(d, "rho", "rho");
    psiName_ = word(d, "psi", "thermo:psi");
    muName_ = word(d, "mu", "thermo:mu");
    tauMCName_ = word(d, "tauMC", "tauMC");
    accommodationCoeff_ = accommodation(ctx, patchi, d, "maxwellSlipU");
    if (!d.found("Uwall")) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": maxwellSlipU needs Uwall");
    toDevice(Uwall_, readPatchValues<Vec3>(d, "Uwall", size_), size_);
    thermalCreep_ = d.getOrDefault<bool>("thermalCreep", true);
    curvature_ = d.getOrDefault<bool>("curvature", true);
    // As OpenFOAM: with a value, refValue and valueFraction from the file
    // (both, else the value with valueFraction 1); the value itself is kept
    // until the first update.
    valueGiven_ = !spec.value.empty();
    if (valueGiven_) {
        if (d.found("refValue") && d.found("valueFraction")) {
            toDevice(refValue_, readPatchValues<Vec3>(d, "refValue", size_), size_);
            toDevice(valueFraction_, readPatchValues<scalar>(d, "valueFraction", size_), size_);
        } else {
            toDevice(refValue_, spec.value, size_);
        }
    }
    startIndex_ = ctx.registry().timeIndex();
}

void MaxwellSlipUPatchField::updateCoeffs(const PatchUpdateArgs&) {
    // (The gradient of T fills processor values: every processor takes it, also
    // one without faces on this patch.)
    if (size_ == 0 && !thermalCreep_) return;
    const FieldRegistry& reg = ctx_.registry();
    // Before the first time step (fields still being built) the file's
    // coefficients hold, as in OpenFOAM, which does not evaluate the patch.
    if (reg.timeIndex() <= startIndex_) {
        updated_ = false;
        return;
    }
    std::unique_ptr<VolField<Vec3>> gradT;
    const scalar* Tb = nullptr;
    if (thermalCreep_) {
        const VolField<scalar>* T = reg.scalarField(TName_);
        if (!T || !reg.schemes())
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": maxwellSlipU needs the field " + TName_);
        gradT = std::make_unique<VolField<Vec3>>(fvc::grad(*T, reg.schemes()->grad("grad(" + TName_ + ")")));
        Tb = T->boundary().data() + bstart_;
    }
    if (size_ == 0) return;
    const Tensor* tau = nullptr;
    const scalar* tauMu = nullptr;
    if (curvature_) {
        const VolField<Tensor>* t = reg.tensorField(tauMCName_);
        if (!t)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": maxwellSlipU with curvature needs the " +
                                     "field " + tauMCName_ + " (rhoCentralFoam)");
        tau = t->boundary().data() + bstart_;
        // OpenFOAM 13 (rhoCentralFoam's Foundation form): tauMC is
        // dev2(T(grad(U))) and muEff comes apart, as the devTau flux
        // -muEff_f Sf.dev2(T(grad(U)))_f.
        if (const VolField<scalar>* mu = reg.scalarField(tauMCName_ + ":muEff"))
            tauMu = mu->boundary().data() + bstart_;
    }
    maxwellSlipKernel(ctx_.mesh().view(), start_, size_, accommodationCoeff_, patchValues(psiName_),
                      patchValues(muName_), patchValues(rhoName_), Tb, gradT ? gradT->internal().data() : nullptr, tau,
                      tauMu, Uwall_.data(), refValue_.data(), valueFraction_.data());
}

namespace {
PatchFieldSpec<scalar> smoluchowskiSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "smoluchowskiJumpT");
    if (!d.found("Twall"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": smoluchowskiJumpT needs Twall");
    // As OpenFOAM's constructor: refValue = the value (or the cell values),
    // refGrad 0, valueFraction 0, whatever the file stores.
    s.refValue = s.value.empty() ? std::vector<scalar>{scalar(0)} : s.value;
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(0)};
    for (const char* key : {"refValue", "refGradient", "valueFraction"})
        if (const io::Entry* e = d.findEntry(key)) e->markUsed();
    return s;
}
}  // namespace

SmoluchowskiJumpTPatchField::SmoluchowskiJumpTPatchField(const FvContext& ctx, label patchi,
                                                         const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, smoluchowskiSpec(ctx, patchi, spec), "smoluchowskiJumpT") {
    const io::Dictionary& d = *spec.dict;
    valueGiven_ = !spec.value.empty();
    rhoName_ = word(d, "rho", "rho");
    psiName_ = word(d, "psi", "thermo:psi");
    muName_ = word(d, "mu", "thermo:mu");
    (void)word(d, "U", "U");  // read but unused, as OpenFOAM
    accommodationCoeff_ = accommodation(ctx, patchi, d, "smoluchowskiJumpT");
    toDevice(Twall_, readPatchValues<scalar>(d, "Twall", size_), size_);
    gamma_ = static_cast<scalar>(d.getOrDefault<double>("gamma", 1.4));
    startIndex_ = ctx.registry().timeIndex();
}

void SmoluchowskiJumpTPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const FieldRegistry& reg = ctx_.registry();
    if (reg.timeIndex() <= startIndex_) {
        updated_ = false;
        return;
    }
    if (Pr_ < 0) {
        // mixture/transport/Pr of thermophysicalProperties (read even when
        // the transport model has no use for it).
        const io::Dictionary* td = reg.thermoDict();
        if (!td)
            throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                     ": smoluchowskiJumpT needs a thermophysicalProperties dictionary");
        Pr_ = static_cast<scalar>(td->subDict("mixture").subDict("transport").get<double>("Pr"));
    }
    smoluchowskiKernel(ctx_.mesh().view(), start_, size_, accommodationCoeff_, gamma_, Pr_, patchValues(psiName_),
                       patchValues(muName_), patchValues(rhoName_), Twall_.data(), refValue().data(), refGrad().data(),
                       valueFraction().data());
}

namespace {
PatchFieldSpec<Vec3> supersonicSpec(const FvContext& ctx, label patchi, PatchFieldSpec<Vec3> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "supersonicFreestream");
    // As OpenFOAM's constructor: refValue = the value (or the cell values),
    // refGrad 0, valueFraction 1.
    s.refValue = s.value.empty() ? std::vector<Vec3>{Vec3{}} : s.value;
    s.refGradient = {Vec3{}};
    s.valueFraction = {scalar(1)};
    for (const char* key : {"refValue", "refGradient", "valueFraction"})
        if (const io::Entry* e = d.findEntry(key)) e->markUsed();
    return s;
}

// Returns the number of faces with an unphysical subsonic inflow.
scalar supersonicFreestreamKernel(const FvMeshView m, label start, label n, Vec3 UInf, scalar pInf, scalar gamma,
                                  scalar MachInf, const Vec3* Uc, const scalar* pp, const scalar* psi, Vec3* Up,
                                  scalar* vf) {
    const Vec3 UInfHat = UInf / mag(UInf);
    const scalar nuMachInf = std::sqrt((gamma + 1) / (gamma - 1)) *
                                 std::atan(std::sqrt((gamma - 1) / (gamma + 1) * (MachInf * MachInf - 1))) -
                             std::atan(MachInf * MachInf - 1);
    return parallel_sum<scalar>(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 U = Uc[m.owner[f]];
            const Vec3 nnInfHat = cross(UInfHat, nf);
            const Vec3 nHatInf = cross(nnInfHat, UInfHat);
            const Vec3 Un = nHatInf * dot(nHatInf, U);
            const Vec3 Ut = U - Un;
            vf[i] = 1;
            scalar bad = 0;
            if (pp[i] >= pInf) {  // outflow
                const scalar fpp =
                    std::sqrt(MachInf * MachInf - 1) / (gamma * (MachInf * MachInf)) * mag(Ut) * std::log(pp[i] / pInf);
                Up[i] = Ut + fpp * nHatInf;
                const scalar Mach = mag(Up[i]) / std::sqrt(gamma / psi[i]);
                if (Mach <= 1) {  // subsonic
                    Up[i] = U;
                    vf[i] = 0;
                }
            } else {  // inflow
                const scalar Mach = std::sqrt((2 / (gamma - 1)) * (1 + ((gamma - 1) / 2) * (MachInf * MachInf)) *
                                                  std::pow(pp[i] / pInf, (1 - gamma) / gamma) -
                                              2 / (gamma - 1));
                if (Mach > 1) {
                    const scalar nuMachf = std::sqrt((gamma + 1) / (gamma - 1)) *
                                               std::atan(std::sqrt((gamma - 1) / (gamma + 1) * (Mach * Mach - 1))) -
                                           std::atan(Mach * Mach - 1);
                    const scalar fpp = (nuMachInf - nuMachf) * mag(Ut);
                    Up[i] = Ut + fpp * nHatInf;
                } else {
                    bad = 1;
                }
            }
            return bad;
        });
}
}  // namespace

SupersonicFreestreamPatchField::SupersonicFreestreamPatchField(const FvContext& ctx, label patchi,
                                                               const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::mixed, supersonicSpec(ctx, patchi, spec), "supersonicFreestream") {
    const io::Dictionary& d = *spec.dict;
    valueGiven_ = !spec.value.empty();
    TName_ = word(d, "T", "T");
    pName_ = word(d, "p", "p");
    psiName_ = word(d, "psi", "thermo:psi");
    UInf_ = options_detail::readDimensionedVector(d, "UInf");
    pInf_ = static_cast<scalar>(d.get<double>("pInf"));
    TInf_ = static_cast<scalar>(d.get<double>("TInf"));
    gamma_ = static_cast<scalar>(d.get<double>("gamma"));
    if (pInf_ < scalar(1e-15))
        throw std::runtime_error("patch " + patchName(ctx, patchi) +
                                 ": supersonicFreestream has an unphysical pInf (pInf <= 0)");
}

void SupersonicFreestreamPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    const scalar* T = patchValues(TName_);
    const scalar* p = patchValues(pName_);
    const scalar* psi = patchValues(psiName_);
    // R = 1/(psi T) on the patch's first face.
    scalar psi0 = 0, T0 = 0;
    mem::copyBackendToHost(&psi0, psi, sizeof(scalar));
    mem::copyBackendToHost(&T0, T, sizeof(scalar));
    const scalar R = scalar(1) / (psi0 * T0);
    const scalar MachInf = mag(UInf_) / std::sqrt(gamma_ * R * TInf_);
    if (MachInf < 1)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": supersonicFreestream needs a supersonic freestream (MachInf < 1)");
    const Vec3* Uc = static_cast<const Vec3*>(args.internal);
    if (!Uc) throw std::runtime_error("supersonicFreestream: the cell values are needed");
    const scalar bad = supersonicFreestreamKernel(ctx_.mesh().view(), start_, size_, UInf_, pInf_, gamma_, MachInf, Uc,
                                                  p, psi, refValue().data(), valueFraction().data());
    if (bad > 0)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": supersonicFreestream: unphysical subsonic inflow has been generated");
}

// ------------------------------------------- Johnson-Jackson granular walls
namespace {
constexpr scalar jjPi = scalar(3.14159265358979323846);
constexpr scalar jjSmall = scalar(1e-15);  // OpenFOAM's SMALL

// The phase of a field named <name>.<phase>.
std::string fieldGroup(const std::string& name) {
    const std::size_t dot = name.rfind('.');
    return dot == std::string::npos ? std::string() : name.substr(dot + 1);
}

scalar unitCoefficient(const FvContext& ctx, label patchi, const io::Dictionary& d, const char* key, const char* type) {
    if (!d.found(key)) throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + " needs " + key);
    const scalar x = static_cast<scalar>(d.get<double>(key));
    if (x < 0 || x > 1)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + type + ": the " + key +
                                 " has to be between 0 and 1");
    return x;
}

// OpenFOAM 13: nut is the kinetic part alone (v1912: nut - nuFric) and
// small is the machine epsilon.
void jjSlipKernel(const FvMeshView m, label start, label n, scalar spec, scalar alphaMax, const scalar* alpha,
                  const scalar* gs0, const scalar* nu, const scalar* nuFric, const scalar* Theta, scalar* vf,
                  bool f13) {
    const scalar sm = f13 ? std::numeric_limits<scalar>::epsilon() : jjSmall;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar nk = f13 ? nu[i] : nu[i] - nuFric[i];
            const scalar c = jjPi * alpha[i] * gs0[i] * spec * std::sqrt(3 * Theta[i]) / maxS(6 * nk * alphaMax, sm);
            vf[i] = c / (c + m.deltaCoeffs[start + i]);
        });
}

void jjThetaKernel(const FvMeshView m, label start, label n, scalar e, scalar spec, scalar alphaMax,
                   const scalar* internal, const scalar* alpha, const Vec3* U, const scalar* gs0, const scalar* kappa,
                   scalar* rv, scalar* rg, scalar* vf, bool f13) {
    const scalar jjSm = f13 ? std::numeric_limits<scalar>::epsilon() : jjSmall;
    const bool elastic = e == scalar(1.0);
    const scalar e2 = scalar(1) - e * e;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar th = internal[m.owner[f]];
            const scalar u2 = dot(U[i], U[i]);
            if (!elastic) {
                rv[i] = scalar(2.0 / 3.0) * spec * u2 / e2;
                rg[i] = 0;
                const scalar c =
                    jjPi * alpha[i] * gs0[i] * e2 * std::sqrt(3 * th) / maxS(4 * kappa[i] * alphaMax, jjSm);
                vf[i] = c / (c + m.deltaCoeffs[f]);
            } else {
                rv[i] = 0;
                const scalar p0 = alpha[i] - jjSm >= 0 ? scalar(1) : scalar(0);
                rg[i] =
                    p0 * jjPi * spec * alpha[i] * gs0[i] * std::sqrt(3 * th) * u2 / maxS(6 * kappa[i] * alphaMax, jjSm);
                vf[i] = 0;
            }
        });
}

PatchFieldSpec<scalar> jjThetaSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    (void)needDict(ctx, patchi, s.dict, "JohnsonJacksonParticleTheta");
    // OpenFOAM leaves the coefficients unset until the first update.
    s.refValue = s.value.empty() ? std::vector<scalar>{scalar(0)} : s.value;
    s.refGradient = {scalar(0)};
    s.valueFraction = {scalar(0)};
    return s;
}
}  // namespace

JohnsonJacksonParticleSlipPatchField::JohnsonJacksonParticleSlipPatchField(const FvContext& ctx, label patchi,
                                                                           const PatchFieldSpec<Vec3>& spec)
    : PartialSlipPatchField(ctx, patchi, spec, "JohnsonJacksonParticleSlip") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "JohnsonJacksonParticleSlip");
    specularity_ = unitCoefficient(ctx, patchi, d, "specularityCoefficient", "JohnsonJacksonParticleSlip");
    if (const io::Entry* e = d.findEntry("value")) e->markUsed();
    phase_ = fieldGroup(spec.fieldName);
    startIndex_ = ctx.registry().timeIndex();
}

void JohnsonJacksonParticleSlipPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const FieldRegistry& reg = ctx_.registry();
    if (reg.timeIndex() <= startIndex_) {
        updated_ = false;
        return;
    }
    if (alphaMax_ < 0)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": JohnsonJacksonParticleSlip needs a kineticTheory phase");
    const std::string g = "." + phase_;
    const std::string thetaName = "Theta" + g;
    const scalar* alpha = patchValues("alpha" + g);
    const scalar* theta = reg.scalarField(thetaName) ? patchValues(thetaName) : alpha;
    jjSlipKernel(ctx_.mesh().view(), start_, size_, specularity_, alphaMax_, alpha, patchValues("gs0" + g),
                 patchValues("nut" + g), patchValues("nuFric" + g), theta, valueFraction_.data(),
                 io::foundationCompressibleForms());
}

JohnsonJacksonParticleThetaPatchField::JohnsonJacksonParticleThetaPatchField(const FvContext& ctx, label patchi,
                                                                             const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, jjThetaSpec(ctx, patchi, spec), "JohnsonJacksonParticleTheta") {
    const io::Dictionary& d = *spec.dict;
    restitution_ = unitCoefficient(ctx, patchi, d, "restitutionCoefficient", "JohnsonJacksonParticleTheta");
    specularity_ = unitCoefficient(ctx, patchi, d, "specularityCoefficient", "JohnsonJacksonParticleTheta");
    phase_ = fieldGroup(spec.fieldName);
    startIndex_ = ctx.registry().timeIndex();
}

void JohnsonJacksonParticleThetaPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 || !args.internal) return;
    const FieldRegistry& reg = ctx_.registry();
    if (reg.timeIndex() <= startIndex_) {
        updated_ = false;
        return;
    }
    if (alphaMax_ < 0)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": JohnsonJacksonParticleTheta needs a kineticTheory phase");
    const std::string g = "." + phase_;
    jjThetaKernel(ctx_.mesh().view(), start_, size_, restitution_, specularity_, alphaMax_,
                  static_cast<const scalar*>(args.internal), patchValues("alpha" + g), patchVectorValues("U" + g),
                  patchValues("gs0" + g), patchValues("kappa" + g), refValue().data(), refGrad().data(),
                  valueFraction().data(), io::foundationCompressibleForms());
}

// ---------------------------------------------------- freestream (freestreamBC)
template <class T>
FreestreamBCPatchField<T>::FreestreamBCPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(
          ctx, patchi, MixedPatchField<T>::Kind::inletOutlet,
          [&] {
              PatchFieldSpec<T> s = spec;
              const std::string where = "patch " + patchName(ctx, patchi) + ": freestream";
              if (!s.dict || !s.dict->found("value"))
                  throw std::runtime_error(where + " with freestreamBC needs value");
              s.inletValue = s.value;
              return s;
          }(),
          "freestream") {
    const io::Dictionary& sub = spec.dict->subDict("freestreamBC");
    PatchFieldSpec<T> in;
    in.type = sub.get<std::string>("type");
    in.fieldName = spec.fieldName;
    in.dict = std::make_shared<io::Dictionary>(sub);
    if (sub.found("value")) in.value = readPatchValues<T>(sub, "value", this->size_);
    inner_ = makePatchField<T>(ctx, patchi, in);
    work_ = Array<T>(ctx.nBoundaryFaces());
}

template <class T>
void FreestreamBCPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    // freestreamBC->evaluate(); freestreamValue() = freestreamBC.
    inner_->updateCoeffs(args);
    inner_->evaluate(static_cast<const T*>(args.internal), work_.data());
    if (this->size_ > 0) copyPatchSlice(work_.data() + this->bstart_, this->refValue().data(), this->size_);
    MixedPatchField<T>::updateCoeffs(args);
}

template <class T>
void copyPatchSlice(const T* from, T* to, label n) {
    parallel_for(n, VELA_LAMBDA(label i) { to[i] = from[i]; });
}

// ------------------------------------------ atmTurbulentHeatFluxTemperature
namespace {
PatchFieldSpec<scalar> atmHeatFluxSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "atmTurbulentHeatFluxTemperature");
    // Without both gradient and value: zero gradient from the cell values.
    if (!d.found("gradient") || !d.found("value")) s.gradient = {scalar(0)};
    return s;
}
}  // namespace

AtmTurbulentHeatFluxTemperaturePatchField::AtmTurbulentHeatFluxTemperaturePatchField(const FvContext& ctx, label patchi,
                                                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, MixedPatchField<scalar>::Kind::fixedGradient,
                              atmHeatFluxSpec(ctx, patchi, spec), "atmTurbulentHeatFluxTemperature") {
    const io::Dictionary& d = *spec.dict;
    const std::string t = "patch " + patchName(ctx, patchi) + ": atmTurbulentHeatFluxTemperature";
    const std::string hs = d.getOrDefault<std::string>("heatSource", "power");
    if (hs != "power" && hs != "flux") throw std::runtime_error(t + ": heatSource must be power or flux, not " + hs);
    power_ = hs == "power";
    alphaEffName_ = d.get<std::string>("alphaEff");
    Cp0_ = Function1<scalar>::New("Cp0", d);
    const std::vector<double> q = io::readPatchFunction1Constant(d, "q", 1, static_cast<std::size_t>(size_));
    std::vector<scalar> qs(q.begin(), q.end());
    q_.assign(qs);
    // gSum(magSf), summed as OpenFOAM's gSum (in face order, then reduced).
    double A = 0;
    const std::vector<Vec3>& Sf = ctx.mesh().hostGeometry().faceAreas;
    for (label i = 0; i < size_; ++i) A += mag(Sf[static_cast<std::size_t>(start_ + i)]);
    area_ = parallel::sum(static_cast<scalar>(A));
}

void AtmTurbulentHeatFluxTemperaturePatchField::updateCoeffs(const PatchUpdateArgs&) {
    const volScalarField* a = ctx_.registry().scalarField(alphaEffName_);
    if (!a)
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) + ": atmTurbulentHeatFluxTemperature: field " +
                                 alphaEffName_ + " not found");
    const scalar Cp0 = Cp0_->value(ctx_.registry().time());
    if (Cp0 < scalar(1e-15))
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": atmTurbulentHeatFluxTemperature: Cp0 must be positive");
    if (size_ == 0) return;
    atmHeatFluxGradient(refGrad().data(), q_.data(), a->boundary().data() + bstart_, size_, power_ ? area_ * Cp0 : Cp0);
}

void atmHeatFluxGradient(scalar* g, const scalar* q, const scalar* alphaEff, label n, scalar c) {
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    parallel_for(n, VELA_LAMBDA(label i) { g[i] = q[i] / (c * alphaEff[i] + small); });
}

// ---------------------------------------------------------- instantiation
// ---------------------------------------------------- uniformFixedGradient
namespace {
template <class T>
PatchFieldSpec<T> uniformGradientSpec(const FvContext& ctx, label patchi, PatchFieldSpec<T> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "uniformFixedGradient");
    if (!d.found("uniformGradient"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": uniformFixedGradient needs uniformGradient");
    // v1912 evaluates at construction (the gradient applied at once), and so
    // does v2412 without a `value` entry; with one, v2412 keeps it with a
    // zero gradient until the first update.
    if (io::esiSince(2306) && d.found("value"))
        s.gradient = {FieldTraits<T>::uniform(0)};
    else
        s.gradient = {Function1<T>::New("uniformGradient", d)->value(ctx.registry().time())};
    return s;
}
}  // namespace

template <class T>
UniformFixedGradientPatchField<T>::UniformFixedGradientPatchField(const FvContext& ctx, label patchi,
                                                                  const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedGradient, uniformGradientSpec(ctx, patchi, spec),
                         "uniformFixedGradient") {
    gradient_ = Function1<T>::New("uniformGradient", *spec.dict);
    if (const io::Entry* e = spec.dict->findEntry("patchType")) e->markUsed();
}

template <class T>
bool UniformFixedGradientPatchField<T>::initialValueFromFile() const {
    return io::v2412Dialect();
}

template <class T>
void UniformFixedGradientPatchField<T>::updateCoeffs(const PatchUpdateArgs&) {
    if (this->size_ == 0) return;
    fillArray(this->refGrad(), this->size_, gradient_->value(this->ctx_.registry().time()));
}

// ------------------------------------------------------------- fixedProfile
template <class T>
FixedProfilePatchField<T>::FixedProfilePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, withValue(spec), "fixedProfile") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "fixedProfile");
    const std::string t = "patch " + patchName(ctx, patchi) + ": fixedProfile";
    if (!d.found("profile") || !d.found("direction") || !d.found("origin"))
        throw std::runtime_error(t + " needs profile, direction and origin");
    const Function1ArgumentUnit si(1);  // (of the distance)
    const std::unique_ptr<Function1<T>> profile = Function1<T>::New("profile", d);
    Vec3 dir = d.get<Vec3>("direction");
    const double magDir = mag(dir);
    if (magDir < 1e-15) throw std::runtime_error(t + ": the direction must have a magnitude greater than zero");
    dir = dir / static_cast<scalar>(magDir);
    const double origin = d.get<double>("origin");
    if (this->size_ == 0) return;
    const FvMeshView m = ctx.mesh().view();
    const std::vector<Vec3> Cf = hostRange(m.Cf + this->start_, this->size_);
    std::vector<T> v(Cf.size());
    for (std::size_t i = 0; i < Cf.size(); ++i) v[i] = profile->value(static_cast<scalar>(dot(dir, Cf[i]) - origin));
    this->refValue().assign(v);
}

// ------------------------------------------------ outletMappedUniformInlet
template <class T>
OutletMappedUniformInletPatchField<T>::OutletMappedUniformInletPatchField(const FvContext& ctx, label patchi,
                                                                          const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, spec, "outletMappedUniformInlet") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "outletMappedUniformInlet");
    phiName_ = word(d, "phi", "phi");
    const std::string where = "patch " + patchName(ctx, patchi) + ": outletMappedUniformInlet";
    if (const io::Dictionary* od = d.findDict("outlets")) {
        // OpenFOAM v2412: outlets { <patch> { offset; fraction; timeDelay;
        // mapField; mapTime; } ... }, in dictionary order.
        if (od->empty()) throw std::runtime_error(where + ": outlets dictionary is empty");
        for (const std::string& key : od->keys()) {
            const io::Dictionary* sd = od->findDict(key);
            if (!sd) throw std::runtime_error(where + ": outlets entry " + key + " is not a dictionary");
            Outlet o;
            o.patch = ctx.patchIndex(key);
            if (o.patch < 0) throw std::runtime_error(where + ": unable to find outlet patch " + key);
            if (sd->found("offset")) o.offset = Function1<T>::New("offset", *sd);
            if (sd->found("fraction")) o.fraction = Function1<scalar>::New("fraction", *sd);
            if (sd->found("timeDelay")) o.timeDelay = Function1<scalar>::New("timeDelay", *sd);
            // mapField/mapTime: the delayed values a restart carries; only
            // empty lists are read.
            for (const char* k : {"mapField", "mapTime"}) {
                if (!sd->found(k)) continue;
                const io::TokenList& toks = sd->lookupStream(k);
                bool empty = true;
                for (std::size_t i = 0; i < toks.size(); ++i)
                    if (!toks[i].isPunct() && !(i == 0 && toks[i].isLabel() && toks[i].labelValue == 0)) empty = false;
                if (!empty)
                    io::refuse("bc",
                               where + ": outlet " + key + ": a non-empty " + k + " (restart with delayed values)");
            }
            outlets_.push_back(std::move(o));
        }
        if (d.found("uniformValue")) {
            const io::TokenList& toks = d.lookupStream("uniformValue");
            if (!toks.empty() && toks.front().isWord("nonuniform"))
                io::refuse("bc", where + ": a nonuniform uniformValue");
            uniformValue_ = Function1<T>::New("uniformValue", d);
        }
        return;
    }
    const std::string outlet = d.get<std::string>("outletPatch");
    outlet_ = ctx.patchIndex(outlet);
    if (outlet_ < 0) throw std::runtime_error(where + ": unable to find outlet patch " + outlet);
}

template <class T>
T OutletMappedUniformInletPatchField<T>::outletAverage(label patch, const T* boundary, bool& byFlux) const {
    // gSum(phi f)/gSum(phi) when gSum(phi) > SMALL, else the area average
    // gSum(magSf f)/gSum(magSf).
    const SurfaceField<scalar>* phiF = this->ctx_.registry().surfaceScalar(phiName_);
    const std::string t = "patch " + patchName(this->ctx_, this->patchi_) + ": outletMappedUniformInlet";
    if (!phiF) throw std::runtime_error(t + ": flux field '" + phiName_ + "' is not available");
    const Patch& op = this->ctx_.patches()[patch];
    const label ob = op.start - this->ctx_.nInternalFaces();
    const label n = op.size;
    const FvMeshView m = this->ctx_.mesh().view();
    const std::vector<scalar> phi = hostRange(phiF->boundaryData() + ob, n);
    const std::vector<T> f = hostRange(boundary + ob, n);
    const std::vector<scalar> magSf = hostRange(m.magSf + op.start, n);
    constexpr int nc = FieldTraits<T>::nComponents;
    double sumPhi = 0;
    for (scalar x : phi) sumPhi += x;
    sumPhi = parallel::sum(static_cast<scalar>(sumPhi));
    byFlux = sumPhi > 1e-15;
    double den = byFlux ? sumPhi : 0;
    if (!byFlux) {
        for (scalar a : magSf) den += a;
        den = parallel::sum(static_cast<scalar>(den));
    }
    T avg = FieldTraits<T>::uniform(0);
    for (int c = 0; c < nc; ++c) {
        double num = 0;
        for (label i = 0; i < n; ++i) num += (byFlux ? phi[i] : magSf[i]) * FieldTraits<T>::cmpt(f[i], c);
        setCmpt(avg, c, static_cast<scalar>(parallel::sum(static_cast<scalar>(num)) / den));
    }
    return avg;
}

namespace {
// OpenFOAM's interpolateXY: linear between the nearest points below and
// above x (in any order), the nearest point's value outside them.
template <class T>
T interpolateXY(double x, const std::vector<double>& xs, const std::vector<T>& ys) {
    const std::size_t n = xs.size();
    std::size_t lo = 0;
    while (lo < n && xs[lo] > x) ++lo;
    if (lo < n)
        for (std::size_t i = lo; i < n; ++i)
            if (xs[i] > xs[lo] && xs[i] <= x) lo = i;
    std::size_t hi = 0;
    while (hi < n && xs[hi] < x) ++hi;
    if (hi < n)
        for (std::size_t i = hi; i < n; ++i)
            if (xs[i] < xs[hi] && xs[i] >= x) hi = i;
    if (lo < n && hi < n && lo != hi) {
        const scalar w = static_cast<scalar>((x - xs[lo]) / (xs[hi] - xs[lo]));
        return ys[lo] + w * (ys[hi] - ys[lo]);
    }
    if (lo == hi) return ys[lo];
    if (lo == n) return ys[hi];
    return ys[lo];
}
}  // namespace

template <class T>
void OutletMappedUniformInletPatchField<T>::updateCoeffs(const PatchUpdateArgs& args) {
    const std::string t = "patch " + patchName(this->ctx_, this->patchi_) + ": outletMappedUniformInlet";
    if (!args.boundary) throw std::runtime_error(t + ": no boundary values");
    const T* boundary = static_cast<const T*>(args.boundary);
    if (outlets_.empty()) {
        // v1912: the outlet's average at every update.
        bool byFlux = false;
        const T avg = outletAverage(outlet_, boundary, byFlux);
        if (this->size_ > 0) fillArray(this->refValue(), this->size_, avg);
        return;
    }
    // v2412: once per time step. Each outlet appends its value (flux
    // average times fraction plus offset; the area average when no flux
    // leaves) at t + timeDelay; the inlet takes the sum over the outlets
    // whose first time has come of their interpolated values, then drops
    // the passed times the way OpenFOAM's loop does (removing index i then
    // moving on to i + 1), plus uniformValue.
    const FieldRegistry& reg = this->ctx_.registry();
    if (timeIndex_ == reg.timeIndex()) return;
    timeIndex_ = reg.timeIndex();
    const double time = reg.time();
    T inlet = FieldTraits<T>::uniform(0);
    for (Outlet& o : outlets_) {
        const double delay = o.timeDelay ? std::max(static_cast<double>(o.timeDelay->value(time)), 0.0) : 0.0;
        o.mapTime.push_back(time + delay);
        bool byFlux = false;
        T v = outletAverage(o.patch, boundary, byFlux);
        if (byFlux) {
            const scalar fraction = o.fraction ? o.fraction->value(time) : scalar(1);
            v = v * fraction;
            if (o.offset) v = v + o.offset->value(time);
        }
        o.mapField.push_back(v);
    }
    for (Outlet& o : outlets_) {
        if (o.mapTime.empty() || time < o.mapTime.front()) continue;
        inlet = inlet + interpolateXY(time, o.mapTime, o.mapField);
        std::size_t i = 0;
        while (!o.mapTime.empty() && i < o.mapTime.size() && time >= o.mapTime[i]) {
            o.mapTime.erase(o.mapTime.begin() + static_cast<std::ptrdiff_t>(i));
            o.mapField.erase(o.mapField.begin() + static_cast<std::ptrdiff_t>(i));
            ++i;
        }
    }
    if (uniformValue_) inlet = inlet + uniformValue_->value(time);
    if (this->size_ > 0) fillArray(this->refValue(), this->size_, inlet);
}

// ------------------------------------------------- uniformNormalFixedValue
namespace {
bool isPatchFunction1Constant(const io::Dictionary& d, const std::string& key) {
    if (d.findDict(key)) return false;
    const io::TokenList& toks = d.lookupStream(key);
    if (toks.empty()) return true;
    const io::Token& f = toks.front();
    return f.isNumber() || f.isWord("uniform") || f.isWord("nonuniform") || f.isWord("constant");
}
void normalTimesKernel(const FvMeshView m, label start, label n, const scalar* val, scalar uniformVal, scalar factor,
                       Vec3* rv) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            rv[i] = m.Sf[f] * (factor * (val ? val[i] : uniformVal) / m.magSf[f]);
        });
}
}  // namespace

UniformNormalFixedValuePatchField::UniformNormalFixedValuePatchField(const FvContext& ctx, label patchi,
                                                                     const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "uniformNormalFixedValue") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "uniformNormalFixedValue");
    if (!d.found("uniformValue"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": uniformNormalFixedValue needs uniformValue");
    if (isPatchFunction1Constant(d, "uniformValue")) {
        const std::vector<double> v = io::readPatchFunction1Constant(d, "uniformValue", 1, size_);
        toDevice(normalValue_, std::vector<scalar>(v.begin(), v.end()), size_);
    } else {
        value_ = Function1<scalar>::New("uniformValue", d);
    }
    if (d.found("ramp")) ramp_ = Function1<scalar>::New("ramp", d);
    fromFile_ = d.found("value");
}

void UniformNormalFixedValuePatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    const double t = ctx_.registry().time();
    const scalar r = ramp_ ? ramp_->value(t) : scalar(1);
    normalTimesKernel(ctx_.mesh().view(), start_, size_, value_ ? nullptr : normalValue_.data(),
                      value_ ? value_->value(t) : scalar(0), r, refValue().data());
}

// ------------------------------------------- matchedFlowRateOutletVelocity
MatchedFlowRateOutletVelocityPatchField::MatchedFlowRateOutletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                                 const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, needValueOrZero(spec), "matchedFlowRateOutletVelocity") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "matchedFlowRateOutletVelocity");
    const std::string inlet = d.get<std::string>("inletPatch");
    inlet_ = ctx.patchIndex(inlet);
    if (inlet_ < 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": unable to find inlet patch " + inlet);
    fieldName_ = spec.fieldName;
    volumetric_ = d.getOrDefault<bool>("volumetric", true);
    if (!volumetric_)
        rhoName_ = word(d, "rho", "rho");
    else if (const io::Entry* e = d.findEntry("rho"))
        e->markUsed();
    fromFile_ = d.found("value");
    deferred_ = !volumetric_ && !ctx.registry().scalarField(rhoName_);
}

void MatchedFlowRateOutletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const std::string t = "patch " + patchName(ctx_, patchi_) + ": matchedFlowRateOutletVelocity";
    if (!args.internal || !args.boundary) return;
    const FvMeshView m = ctx_.mesh().view();
    const Patch& ip = ctx_.patches()[inlet_];
    const label ib = ip.start - ctx_.nInternalFaces();
    const label ni = ip.size, n = size_;
    const scalar* rhoB = nullptr;
    if (!volumetric_) {
        const VolField<scalar>* rho = ctx_.registry().scalarField(rhoName_);
        if (!rho) throw std::runtime_error(t + ": cannot find density field " + rhoName_);
        rhoB = rho->boundary().data();
    }
    // As v1912, the inlet condition is updated from here (when it has not
    // been since its last evaluation), which also leaves it marked updated:
    // after the last momentum corrector it keeps that time's value through
    // the next time step's momentum assembly.
    if (VolField<Vec3>* Uf =
            fieldName_.empty() ? nullptr : const_cast<VolField<Vec3>*>(ctx_.registry().vectorField(fieldName_))) {
        PatchField<Vec3>& ipf = Uf->patchField(inlet_);
        ipf.update(args);  // no-op when already updated
        // OpenFOAM's fixed-value conditions set their values in updateCoeffs.
        if (ipf.valueSetOnUpdate())
            ipf.evaluate(static_cast<const Vec3*>(args.internal),
                         const_cast<Vec3*>(static_cast<const Vec3*>(args.boundary)));
    }
    // Inlet flow rate from the inlet patch's current boundary velocity.
    const std::vector<Vec3> Ui = hostRange(static_cast<const Vec3*>(args.boundary) + ib, ni);
    const std::vector<Vec3> Sfi = hostRange(m.Sf + ip.start, ni);
    const std::vector<scalar> rhoI = rhoB ? hostRange(rhoB + ib, ni) : std::vector<scalar>();
    double q = 0;
    for (label i = 0; i < ni; ++i) q += (rhoB ? rhoI[i] : scalar(1)) * dot(Sfi[i], Ui[i]);
    const scalar flowRate = -parallel::sum(static_cast<scalar>(q));
    // Cell velocities split into tangential and (outflow) normal parts.
    std::vector<Vec3> Up(static_cast<std::size_t>(n));
    std::vector<scalar> nUp(static_cast<std::size_t>(n));
    const std::vector<Vec3> Sf = hostRange(m.Sf + start_, n);
    const std::vector<scalar> magSf = hostRange(m.magSf + start_, n);
    const std::vector<label> owner = hostRange(m.owner + start_, n);
    const std::vector<scalar> rhoO = rhoB ? hostRange(rhoB + bstart_, n) : std::vector<scalar>();
    const Vec3* cellU = static_cast<const Vec3*>(args.internal);
    double est = 0, rhoA = 0;
    for (label i = 0; i < n; ++i) {
        Vec3 u;
        mem::copyBackendToHost(&u, cellU + owner[i], sizeof(Vec3));
        const Vec3 nf = Sf[i] / magSf[i];
        const scalar un = dot(nf, u);
        Up[i] = u - un * nf;
        nUp[i] = std::max(un, scalar(0));
        const scalar r = rhoB ? rhoO[i] : scalar(1);
        est += r * magSf[i] * nUp[i];
        rhoA += r * magSf[i];
    }
    const scalar estimated = parallel::sum(static_cast<scalar>(est));
    const scalar sumRhoA = parallel::sum(static_cast<scalar>(rhoA));
    const bool scale = estimated / flowRate > scalar(0.5);
    std::vector<Vec3> out(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        scalar un = nUp[i];
        if (scale)
            un *= std::abs(flowRate) / std::abs(estimated);
        else
            un += (flowRate - estimated) / sumRhoA;
        out[i] = Up[i] + un * (Sf[i] / magSf[i]);
    }
    if (n > 0) refValue().assign(out);
}

// --------------------------------------------- inletOutletTotalTemperature
namespace {
PatchFieldSpec<scalar> ioTotalTemperatureSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s) {
    const io::Dictionary& d = *needDict(ctx, patchi, s.dict, "inletOutletTotalTemperature");
    if (!d.found("T0"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": inletOutletTotalTemperature needs T0");
    if (!d.found("gamma"))
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": inletOutletTotalTemperature needs gamma");
    const std::vector<scalar> T0 = readPatchValues<scalar>(d, "T0", ctx.patches()[patchi].size);
    if (s.value.empty()) s.value = T0;
    s.inletValue = T0;
    return s;
}
}  // namespace

InletOutletTotalTemperaturePatchField::InletOutletTotalTemperaturePatchField(const FvContext& ctx, label patchi,
                                                                             const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::inletOutlet, ioTotalTemperatureSpec(ctx, patchi, spec),
                              "inletOutletTotalTemperature") {
    const io::Dictionary& d = *spec.dict;
    toDevice(T0_, readPatchValues<scalar>(d, "T0", size_), size_);
    UName_ = word(d, "U", "U");
    psiName_ = word(d, "psi", "thermo:psi");
    gamma_ = static_cast<scalar>(d.get<double>("gamma"));
    if (const io::Entry* e = d.findEntry("patchType")) e->markUsed();
}

void InletOutletTotalTemperaturePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0) return;
    if (!args.phiBoundary && !ctx_.registry().surfaceScalar(phiName())) {
        updated_ = false;
        return;
    }
    totalTemperatureKernel(size_, T0_.data(), patchFlux(args, phiName()), patchVectorValues(UName_),
                           patchValues(psiName_), (gamma_ - 1) / gamma_, refValue().data());
    MixedPatchField<scalar>::updateCoeffs(args);
}

// ---------------------------------------------------------- syringePressure
SyringePressurePatchField::SyringePressurePatchField(const FvContext& ctx, label patchi,
                                                     const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, withValue(spec), "syringePressure") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "syringePressure");
    Ap_ = d.get<double>("Ap");
    Sp_ = d.get<double>("Sp");
    VsI_ = d.get<double>("VsI");
    tas_ = d.get<double>("tas");
    tae_ = d.get<double>("tae");
    tds_ = d.get<double>("tds");
    tde_ = d.get<double>("tde");
    psI_ = d.get<double>("psI");
    psi_ = d.get<double>("psi");
    ams_ = ams0_ = d.get<double>("ams");
    phiName_ = word(d, "phi", "phi");
    // As v1912, the value is the syringe pressure at the start time (the
    // file's value is not used).
    if (size_ > 0)
        fillArray(refValue(), size_, static_cast<scalar>((psI_ * VsI_ + ams_ / psi_) / Vs(ctx.registry().time())));
}

double SyringePressurePatchField::Vs(double t) const {
    const double a = Ap_ * Sp_;
    if (t < tas_) return VsI_;
    if (t < tae_) return VsI_ + 0.5 * a * (t - tas_) * (t - tas_) / (tae_ - tas_);
    if (t < tds_) return VsI_ + 0.5 * a * (tae_ - tas_) + a * (t - tae_);
    if (t < tde_)
        return VsI_ + 0.5 * a * (tae_ - tas_) + a * (tds_ - tae_) + a * (t - tds_) -
               0.5 * a * (t - tds_) * (t - tds_) / (tde_ - tds_);
    return VsI_ + 0.5 * a * (tae_ - tas_) + a * (tds_ - tae_) + 0.5 * a * (tde_ - tds_);
}

void SyringePressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    const FieldRegistry& reg = ctx_.registry();
    if (timeIndex_ != reg.timeIndex()) {
        ams0_ = ams_;
        timeIndex_ = reg.timeIndex();
    }
    const double t = reg.time(), dt = reg.deltaT();
    if (!args.phiBoundary && !reg.surfaceScalar(phiName_)) {
        updated_ = false;
        return;
    }
    // sum (not gSum), as v1912: the local faces only.
    double sum = 0;
    if (size_ > 0) {
        const std::vector<scalar> phi = hostRange(patchFlux(args, phiName_), size_);
        if (reg.massFlux(phiName_)) {
            for (scalar x : phi) sum += x;
        } else {
            const std::vector<scalar> p = refValue().toHost();
            for (label i = 0; i < size_; ++i) sum += p[i] * psi_ * phi[i];
        }
    }
    ams_ = ams0_ + dt * sum;
    if (size_ > 0) fillArray(refValue(), size_, static_cast<scalar>((psI_ * VsI_ + ams_ / psi_) / Vs(t)));
}

std::vector<std::pair<std::string, std::string>> SyringePressurePatchField::stateEntries() const {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", ams_);
    return {{"ams", buf}};
}

// --------------------------------------- externalCoupled(Temperature)
namespace {

PatchFieldSpec<scalar> externalCoupledSpec(const FvContext& ctx, label patchi, PatchFieldSpec<scalar> s,
                                           const std::string& type) {
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    if (type == "externalCoupledTemperature" && s.refValue.empty()) {
        // v1912: the value (else the cells' values), zero gradient, value
        // fraction 1.
        if (s.value.empty() && p.size > 0)
            io::refuse("externalCoupledTemperature",
                       "patch " + p.name + ": externalCoupledTemperature without a value or refValue entry");
        s.refValue = s.value.empty() ? std::vector<scalar>(1, scalar(0)) : s.value;
        s.refGradient = {scalar(0)};
        s.valueFraction = {scalar(1)};
    }
    return s;
}

std::string coefficientText(const std::vector<scalar>& v) {
    char buf[64];
    bool same = true;
    for (std::size_t k = 1; k < v.size(); ++k) same = same && v[k] == v[0];
    if (v.empty() || same) {
        std::snprintf(buf, sizeof(buf), "uniform %.17g", v.empty() ? 0.0 : static_cast<double>(v[0]));
        return buf;
    }
    std::string text = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
    for (std::size_t k = 0; k < v.size(); ++k) {
        std::snprintf(buf, sizeof(buf), k ? " %.17g" : "%.17g", static_cast<double>(v[k]));
        text += buf;
    }
    return text + ")";
}

}  // namespace

ExternalCoupledMixedPatchField::ExternalCoupledMixedPatchField(const FvContext& ctx, label patchi,
                                                               const PatchFieldSpec<scalar>& spec,
                                                               const std::string& type)
    : MixedPatchField<scalar>(ctx, patchi, Kind::mixed, externalCoupledSpec(ctx, patchi, spec, type), type),
      temperature_(type == "externalCoupledTemperature") {
    if (!temperature_ || !spec.dict) return;
    const io::Dictionary& d = *spec.dict;
    const Patch& p = ctx.patches()[static_cast<std::size_t>(patchi)];
    if (d.found("outputTemperature")) {
        const std::string o = d.get<std::string>("outputTemperature");
        if (o != "wall" && o != "fluid")
            throw std::runtime_error("patch " + p.name + ": outputTemperature " + o + " (expected wall or fluid)");
        fluidOutput_ = o == "fluid";
    }
    const std::string r = d.getOrDefault<std::string>("htcRefTemperature", "cell");
    if (r != "cell" && r != "user")
        throw std::runtime_error("patch " + p.name + ": htcRefTemperature " + r + " (expected cell or user)");
    userRef_ = r == "user";
    // v1912 reads Tref as a number; v2412 as a Function1 of the time
    // (evaluated at the time output value when the data are written). A
    // number reads the same in both.
    if (userRef_) {
        TrefFn_ = std::shared_ptr<Function1<scalar>>(Function1<scalar>::New("Tref", d));
        if (TrefFn_->isConstant()) {
            Tref_ = TrefFn_->value(0);
            TrefFn_.reset();
        }
    }
    for (const char* k : {"refValue", "refGradient", "valueFraction", "Tref"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
    if (io::foundationDialect() && d.found("commsDir")) {
        commsDir_ = d.get<std::string>("commsDir");
        file_ = d.get<std::string>("file");
        initByExternal_ = d.get<bool>("initByExternal");
        logExchange_ = d.getOrDefault<bool>("log", false);
    }
}

scalar ExternalCoupledMixedPatchField::Tref() const { return TrefFn_ ? TrefFn_->value(ctx_.registry().time()) : Tref_; }

std::vector<std::pair<std::string, std::string>> ExternalCoupledMixedPatchField::stateEntries() const {
    std::vector<std::pair<std::string, std::string>> out = {
        {"refValue", coefficientText(refValue().toHost())},
        {"refGradient", coefficientText(refGrad().toHost())},
        {"valueFraction", coefficientText(valueFraction().toHost())}};
    if (temperature_) {
        out.emplace_back("outputTemperature", fluidOutput_ ? "fluid" : "wall");
        out.emplace_back("htcRefTemperature", userRef_ ? "user" : "cell");
        if (userRef_ && !TrefFn_) {
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.17g", static_cast<double>(Tref_));
            out.emplace_back("Tref", buf);
        }
    }
    return out;
}

// --------------------------------------- fixedPressureCompressibleDensity
FixedPressureCompressibleDensityPatchField::FixedPressureCompressibleDensityPatchField(
    const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, withValue(spec), "fixedPressureCompressibleDensity") {
    if (spec.dict) pName_ = spec.dict->getOrDefault<std::string>("p", "p");
}

void FixedPressureCompressibleDensityPatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (!haveConstants_) {
        // v1912 looks the constants up in the registered
        // thermodynamicProperties (cavitatingFoam's).
        const std::string caseDir = io::notices().caseDir().empty() ? "." : io::notices().caseDir();
        const std::string file = caseDir + "/constant/thermodynamicProperties";
        if (!io::fileExists(file))
            io::refuse("fixedPressureCompressibleDensity",
                       "patch " + patchName(ctx_, patchi_) +
                           ": needs constant/thermodynamicProperties (rholSat, pSat, psil; cavitatingFoam)");
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary(file, po);
        const auto value = [&](const char* key) {
            const io::Entry* e = d.findEntry(key);
            if (!e || !e->isStream()) throw std::runtime_error(file + ": " + key + " not found");
            const io::TokenList& t = e->stream();
            for (auto it = t.rbegin(); it != t.rend(); ++it) {
                if (it->isNumber()) return static_cast<scalar>(it->number());
                if (it->isPunct(']')) break;
            }
            throw std::runtime_error(file + ": cannot read a value for " + key);
        };
        rholSat_ = value("rholSat");
        pSat_ = value("pSat");
        psil_ = value("psil");
        haveConstants_ = true;
    }
    if (size_ == 0) return;
    const VolField<scalar>* p = ctx_.registry().scalarField(pName_);
    if (!p) {
        // Before the solver has registered its pressure (construction).
        updated_ = false;
        return;
    }
    const scalar* pb = p->boundary().data() + p->patchField(patchi_).boundaryStart();
    const scalar rholSat = rholSat_, pSat = pSat_, psil = psil_;
    scalar* rv = refValue().data();
    parallel_for(size_, VELA_LAMBDA(label i) { rv[i] = rholSat + psil * (pb[i] - pSat); });
}

// --------------------------------------- uniformDensityHydrostaticPressure
UniformDensityHydrostaticPressurePatchField::UniformDensityHydrostaticPressurePatchField(
    const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, withValue(spec), "uniformDensityHydrostaticPressure") {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "uniformDensityHydrostaticPressure");
    rho_ = d.get<double>("rho");
    pRefValue_ = d.get<double>("pRefValue");
    pRefPoint_ = d.get<Vec3>("pRefPoint");
    fromFile_ = d.found("value");
}

void UniformDensityHydrostaticPressurePatchField::updateCoeffs(const PatchUpdateArgs&) {
    if (size_ == 0) return;
    if (!ctx_.registry().hasGravity()) {
        // At construction the solver may not have read g yet: evaluated again
        // once it has.
        if (ctx_.registry().timeIndex() == 0) {
            updated_ = false;
            return;
        }
        throw std::runtime_error("patch " + patchName(ctx_, patchi_) +
                                 ": uniformDensityHydrostaticPressure needs gravity (a solver with constant/g)");
    }
    const Vec3 g = ctx_.registry().gravity();
    const scalar ref = static_cast<scalar>(pRefValue_), rho = static_cast<scalar>(rho_);
    const scalar gRef = dot(g, pRefPoint_);
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    scalar* rv = refValue().data();
    parallel_for(size_, VELA_LAMBDA(label i) { rv[i] = ref + rho * (dot(g, m.Cf[start + i]) - gRef); });
}

template std::vector<scalar> readPatchValues<scalar>(const io::Dictionary&, const std::string&, label);
template std::vector<Vec3> readPatchValues<Vec3>(const io::Dictionary&, const std::string&, label);
template std::vector<Tensor> readPatchValues<Tensor>(const io::Dictionary&, const std::string&, label);
template std::vector<SymmTensor> readPatchValues<SymmTensor>(const io::Dictionary&, const std::string&, label);
template std::vector<SymmTensorGrad> readPatchValues<SymmTensorGrad>(const io::Dictionary&, const std::string&, label);
template class AtmBoundaryLayerInletPatchField<scalar>;
template class AtmBoundaryLayerInletPatchField<Vec3>;
template class UniformFixedValuePatchField<scalar>;
template class FreestreamBCPatchField<scalar>;
template class FreestreamBCPatchField<Vec3>;
template class UniformFixedValuePatchField<Vec3>;
template class FixedMeanPatchField<scalar>;
template class ScaledFixedValuePatchField<scalar>;
template class ScaledFixedValuePatchField<Vec3>;
template class FixedMeanPatchField<Vec3>;
template class UniformFixedGradientPatchField<scalar>;
template class UniformFixedGradientPatchField<Vec3>;
template class FixedProfilePatchField<scalar>;
template class FixedProfilePatchField<Vec3>;
template class OutletMappedUniformInletPatchField<scalar>;
template class OutletMappedUniformInletPatchField<Vec3>;
template class MappedPatchField<scalar>;
template class MappedPatchField<Vec3>;
template class AdvectivePatchField<scalar>;
template class AdvectivePatchField<Vec3>;
// ------------------------------------------------ movingWallSlipVelocity
MovingWallSlipVelocityPatchField::MovingWallSlipVelocityPatchField(const FvContext& ctx, label patchi,
                                                                   const PatchFieldSpec<Vec3>& spec)
    : PatchField<Vec3>(ctx, patchi) {
    std::vector<Vec3> v = spec.value;
    if (v.size() != static_cast<std::size_t>(size_)) v.assign(static_cast<std::size_t>(size_), Vec3{0, 0, 0});
    toDevice(refValue_, v, size_);
    if (size_ > 0) normalPartKernel(ctx.mesh().view(), start_, size_, refValue_.data());
}

void MovingWallSlipVelocityPatchField::setNormalVelocity(const std::vector<Vec3>& nUn) {
    if (size_ > 0) toDevice(refValue_, nUn, size_);
}

void MovingWallSlipVelocityPatchField::evaluate(const Vec3* internal, Vec3* boundary) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* b = boundary + bstart_;
    const Vec3* rv = refValue_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            b[i] = mwsValue(m.Sf[f] / m.magSf[f], rv[i], internal[m.owner[f]]);
        });
}

void MovingWallSlipVelocityPatchField::snGrad(const Vec3* internal, Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const Vec3* rv = refValue_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 pif = internal[m.owner[f]];
            o[i] = (mwsValue(m.Sf[f] / m.magSf[f], rv[i], pif) - pif) * m.deltaCoeffs[f];
        });
}

void MovingWallSlipVelocityPatchField::assign(const Vec3* values, Vec3* boundary) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_, b0 = bstart_;
    const Vec3* rv = refValue_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            boundary[b0 + i] = mwsValue(m.Sf[f] / m.magSf[f], rv[i], values[b0 + i]);
        });
}

void MovingWallSlipVelocityPatchField::valueInternalCoeffs(Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            o[i] = Vec3{1, 1, 1} - mwsDiag(m.Sf[f] / m.magSf[f]);
        });
}

void MovingWallSlipVelocityPatchField::valueBoundaryCoeffs(const Vec3* internal, const Vec3*, Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const Vec3* rv = refValue_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 iF = internal[m.owner[f]];
            o[i] = mwsValue(nf, rv[i], iF) - cmptMultiply(Vec3{1, 1, 1} - mwsDiag(nf), iF);
        });
}

void MovingWallSlipVelocityPatchField::gradientInternalCoeffs(Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            o[i] = -m.deltaCoeffs[f] * mwsDiag(m.Sf[f] / m.magSf[f]);
        });
}

void MovingWallSlipVelocityPatchField::gradientBoundaryCoeffs(const Vec3* internal, const Vec3*, Vec3* out) const {
    const FvMeshView m = ctx_.mesh().view();
    const label start = start_;
    Vec3* o = out + bstart_;
    const Vec3* rv = refValue_.data();
    parallel_for(
        size_, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 nf = m.Sf[f] / m.magSf[f];
            const Vec3 iF = internal[m.owner[f]];
            const scalar dc = m.deltaCoeffs[f];
            o[i] = (mwsValue(nf, rv[i], iF) - iF) * dc + cmptMultiply(dc * mwsDiag(nf), iF);
        });
}

// ------------------------------------------- rotatingPressureInletOutletVelocity

RotatingPressureInletOutletVelocityPatchField::RotatingPressureInletOutletVelocityPatchField(
    const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec)
    : PressureInletOutletVelocityPatchField(ctx, patchi, spec) {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "rotatingPressureInletOutletVelocity");
    const auto omega = Function1<Vec3>::New("omega", d);
    const Vec3 om = omega->value(ctx.registry().time());
    if (size_ > 0) {
        rotatingTangentialKernel(ctx.mesh().view(), start_, size_, om, refValue().data());
        tangentialKernel(ctx.mesh().view(), start_, size_, refValue().data());
    }
}

// ------------------------------------------------- pressureInletVelocity family
namespace {
const char* pressureInletName(PressureInletVelocityPatchField::Mode m) {
    using M = PressureInletVelocityPatchField::Mode;
    switch (m) {
        case M::inlet:
            return "pressureInletVelocity";
        case M::uniformInlet:
            return "pressureInletUniformVelocity";
        case M::directedInlet:
            return "pressureDirectedInletVelocity";
        case M::directedInletOutlet:
            return "pressureDirectedInletOutletVelocity";
        case M::normalInletOutlet:
            return "pressureNormalInletOutletVelocity";
    }
    return "";
}
PatchFieldSpec<Vec3> pressureInletSpec(const FvContext& ctx, label patchi, PatchFieldSpec<Vec3> s,
                                       PressureInletVelocityPatchField::Mode m) {
    using M = PressureInletVelocityPatchField::Mode;
    if (s.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + pressureInletName(m) +
                                 " needs a value entry");
    if (m == M::directedInletOutlet || m == M::normalInletOutlet) {
        // OpenFOAM starts these with valueFraction 0 and the patch values
        // read from `value`, kept until the first evaluation
        // (initialValueFromFile): the initial flux and the first explicit
        // gradients see them.
        s.refValue = s.value;
        s.refGradient = {Vec3{0, 0, 0}};
        s.valueFraction = {scalar(0)};
    }
    return s;
}
// refValue from the flux; directed: d phi/((n.d)|Sf|), else n phi/|Sf|; /rho
// for a mass flux. Mixed modes: valueFraction = 1 - pos0(phi).
void pressureInletKernel(const FvMeshView m, label start, label n, const scalar* phi, const scalar* rho,
                         const Vec3* dir, bool mixedMode, Vec3* rv, scalar* vf) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const scalar magS = m.magSf[f];
            const Vec3 nf = m.Sf[f] / magS;
            if (dir) {
                const scalar ndmagS = dot(nf, dir[i]) * magS;
                rv[i] = rho ? (dir[i] * phi[i]) / (rho[i] * ndmagS) : (dir[i] * phi[i]) / ndmagS;
            } else {
                rv[i] = rho ? (nf * phi[i]) / (rho[i] * magS) : (nf * phi[i]) / magS;
            }
            if (mixedMode) vf[i] = phi[i] >= 0 ? scalar(0) : scalar(1);
        });
}
// Sf . v per face (for the uniform mode's patch average).
void sfDotKernel(const FvMeshView m, label start, label n, const Vec3* v, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = dot(m.Sf[start + i], v[i]); });
}
void normalTimesKernel(const FvMeshView m, label start, label n, scalar a, Vec3* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            out[i] = (m.Sf[f] / m.magSf[f]) * a;
        });
}
// Assignment: the projection on d (or n); mixed modes blend with the value.
void pressureInletAssignKernel(const FvMeshView m, label start, label n, const Vec3* dir, const scalar* vf,
                               const Vec3* values, Vec3* b) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = start + i;
            const Vec3 d = dir ? dir[i] : m.Sf[f] / m.magSf[f];
            const Vec3 v = values[i];
            const Vec3 proj = d * dot(d, v);
            b[i] = vf ? proj * vf[i] + v * (1 - vf[i]) : proj;
        });
}
}  // namespace

PressureInletVelocityPatchField::PressureInletVelocityPatchField(const FvContext& ctx, label patchi,
                                                                 const PatchFieldSpec<Vec3>& spec, Mode mode)
    : MixedPatchField<Vec3>(
          ctx, patchi,
          mode == Mode::directedInletOutlet || mode == Mode::normalInletOutlet ? Kind::mixed : Kind::fixedValue,
          pressureInletSpec(ctx, patchi, spec, mode), pressureInletName(mode)),
      mode_(mode) {
    const std::string t = pressureInletName(mode);
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, t);
    phiName_ = word(d, "phi", "phi");
    rhoName_ = word(d, "rho", "rho");
    if (directed()) {
        if (!d.found("inletDirection"))
            throw std::runtime_error("patch " + patchName(ctx, patchi) + ": " + t + " needs inletDirection");
        toDevice(dir_, readPatchValues<Vec3>(d, "inletDirection", size_), size_);
    }
}

void PressureInletVelocityPatchField::updateCoeffs(const PatchUpdateArgs& args) {
    if (size_ == 0 && mode_ != Mode::uniformInlet) return;
    if (!args.phiBoundary && !ctx_.registry().surfaceScalar(phiName_)) {
        updated_ = false;
        return;
    }
    const FvMeshView m = ctx_.mesh().view();
    const scalar* rho = ctx_.registry().massFlux(phiName_) ? patchValues(rhoName_) : nullptr;
    const scalar* phi = size_ > 0 ? patchFlux(args, phiName_) : nullptr;
    if (size_ > 0)
        pressureInletKernel(m, start_, size_, phi, rho, directed() ? dir_.data() : nullptr, mixed(), refValue().data(),
                            mixed() ? valueFraction().data() : nullptr);
    if (mixed()) markCoeffsSet();
    if (mode_ == Mode::uniformInlet) {
        // n gSum(Sf . U)/gSum(|Sf|) of the face values just set.
        double sSf = 0, sA = 0;
        if (size_ > 0) {
            Array<scalar> tmp(size_);
            sfDotKernel(m, start_, size_, refValue().data(), tmp.data());
            for (scalar x : tmp.toHost()) sSf += x;
            for (scalar x : hostRange(m.magSf + start_, size_)) sA += x;
        }
        const scalar avg = parallel::sum(static_cast<scalar>(sSf)) / parallel::sum(static_cast<scalar>(sA));
        if (size_ > 0) normalTimesKernel(m, start_, size_, avg, refValue().data());
    }
}

void PressureInletVelocityPatchField::assign(const Vec3* values, Vec3* boundary) const {
    const FvMeshView m = ctx_.mesh().view();
    auto& self = const_cast<PressureInletVelocityPatchField&>(*this);
    if (mode_ == Mode::uniformInlet) {
        // n gSum(Sf . v)/gSum(|Sf|).
        double sSf = 0, sA = 0;
        if (size_ > 0) {
            Array<scalar> tmp(size_);
            sfDotKernel(m, start_, size_, values + bstart_, tmp.data());
            for (scalar x : tmp.toHost()) sSf += x;
            for (scalar x : hostRange(m.magSf + start_, size_)) sA += x;
        }
        const scalar avg = parallel::sum(static_cast<scalar>(sSf)) / parallel::sum(static_cast<scalar>(sA));
        if (size_ == 0) return;
        normalTimesKernel(m, start_, size_, avg, self.refValue().data());
    } else {
        if (size_ == 0) return;
        if (mixed()) {
            pressureInletAssignKernel(m, start_, size_, directed() ? dir_.data() : nullptr, self.valueFraction().data(),
                                      values + bstart_, boundary + bstart_);
            return;
        }
        // Fixed value: the assigned projection stays the value until the
        // next update.
        pressureInletAssignKernel(m, start_, size_, directed() ? dir_.data() : nullptr, nullptr, values + bstart_,
                                  self.refValue().data());
    }
    mem::copyBackendToBackend(boundary + bstart_, self.refValue().data(), sizeof(Vec3) * size_);
}

// --------------------------------------------------------- plenumPressure
PlenumPressurePatchField::PlenumPressurePatchField(const FvContext& ctx, label patchi,
                                                   const PatchFieldSpec<scalar>& spec)
    : MixedPatchField<scalar>(ctx, patchi, Kind::fixedValue, spec, "plenumPressure"), fieldName_(spec.fieldName) {
    const io::Dictionary& d = *needDict(ctx, patchi, spec.dict, "plenumPressure");
    if (spec.value.empty() && ctx.patches()[patchi].size > 0)
        throw std::runtime_error("patch " + patchName(ctx, patchi) + ": plenumPressure needs a value entry");
    const auto g = [&](const char* k) { return static_cast<scalar>(d.get<double>(k)); };
    gamma_ = g("gamma");
    R_ = g("R");
    supplyMassFlowRate_ = g("supplyMassFlowRate");
    supplyTotalTemperature_ = g("supplyTotalTemperature");
    plenumVolume_ = g("plenumVolume");
    rho_ = g("plenumDensity");
    T_ = g("plenumTemperature");
    inletAreaRatio_ = g("inletAreaRatio");
    inletDischargeCoefficient_ = g("inletDischargeCoefficient");
    timeScale_ = static_cast<scalar>(d.getOrDefault<double>("timeScale", 0));
    phiName_ = word(d, "phi", "phi");
    UName_ = word(d, "U", "U");
    if (d.found("rho")) {
        hasRho_ = true;
        rhoFixed_ = g("rho");
    }
}

void PlenumPressurePatchField::updateCoeffs(const PatchUpdateArgs& args) {
    (void)args;
    const FieldRegistry& reg = ctx_.registry();
    const SurfaceField<scalar>* phiF = reg.surfaceScalar(phiName_);
    const VolField<Vec3>* U = reg.vectorField(UName_);
    if (!phiF || !U) return;  // before the solver has set up its fields
    const std::string t = "patch " + patchName(ctx_, patchi_) + ": plenumPressure";
    const auto* pOld = static_cast<const scalar*>(reg.oldTimeBoundary(fieldName_));
    if (!pOld) throw std::runtime_error(t + " needs the old-time pressure of a compressible solver");
    const scalar dt = static_cast<scalar>(reg.deltaT());
    if (timeIndex_ != reg.timeIndex()) {
        timeIndex_ = reg.timeIndex();
        rhoOld_ = rho_;
        TOld_ = T_;
    }
    const label n = size_, b0 = bstart_;
    const std::vector<scalar> phi = hostRange(phiF->boundaryData() + b0, n);
    double sum = 0;
    if (reg.massFlux(phiName_)) {
        if (hasRho_) throw std::runtime_error(t + ": the density must not be specified when using a mass flux");
        for (scalar x : phi) sum += x;
    } else {
        if (!hasRho_) throw std::runtime_error(t + ": the density must be specified when using a volumetric flux");
        for (scalar x : phi) sum += rhoFixed_ * x;
    }
    const scalar massFlowRate = -parallel::sum(static_cast<scalar>(sum));
    const scalar cv = R_ / (gamma_ - 1), cp = R_ * gamma_ / (gamma_ - 1);
    rho_ = rhoOld_ + (dt / plenumVolume_) * (supplyMassFlowRate_ - massFlowRate);
    T_ = TOld_ + (dt / (rho_ * cv * plenumVolume_)) *
                     (supplyMassFlowRate_ * (cp * supplyTotalTemperature_ - cv * T_) - massFlowRate * R_ * T_);
    const scalar plenumP = rho_ * R_ * T_;
    if (n == 0) return;
    const std::vector<Vec3> Ub = hostRange(U->boundary().data() + b0, n);
    const std::vector<scalar> pb0 = hostRange(pOld + b0, n);
    // The current value (fixed value: the last update's).
    const std::vector<scalar> p = refValue().toHost();
    const scalar oneByFraction = timeScale_ / dt;
    const scalar fraction = oneByFraction < 1 ? scalar(1) : 1 / oneByFraction;
    std::vector<scalar> out(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const scalar Ue = magSqr(Ub[i] / inletAreaRatio_);
        const scalar r = 1 - (gamma_ - 1) * Ue / (2 * gamma_ * R_ * T_);
        const scalar a = (1 - r) / (r * r * inletDischargeCoefficient_ * inletDischargeCoefficient_);
        const scalar sv = 2 / (1 + std::sqrt(1 + 4 * a));
        const scalar tv = std::pow(sv, gamma_ / (gamma_ - 1));
        const scalar pos = phi[i] >= 0 ? scalar(1) : scalar(0);
        const scalar pNew = (1 - pos) * tv * plenumP + pos * std::max(p[i], plenumP);
        out[i] = (1 - fraction) * pb0[i] + fraction * pNew;
    }
    refValue().assign(out);
}

template class WedgePatchField<scalar>;
template class WedgePatchField<Vec3>;
template class WedgePatchField<Tensor>;
template class WedgePatchField<SymmTensor>;

}  // namespace vela::fv
