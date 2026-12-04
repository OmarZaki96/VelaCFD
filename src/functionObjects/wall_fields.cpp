// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// yPlus and wallShearStress on wall patches.
#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

enum YPlusMode : int { kGeneric = 0, kNutk = 1, kNutU = 2 };

// yPlus on the faces [b0, b0+n) of one patch (boundary-face indices).
// nub (generalised-Newtonian wall viscosity) overrides the constant nu when given.
void yPlusPatch(const fv::FvView v, label b0, label n, int mode, scalar nu0, scalar Cmu25, const scalar* y,
                const Vec3* Ui, const Vec3* Ub, const scalar* nuEffb, const scalar* nutb, const scalar* ki,
                const scalar* nub, scalar* out) {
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
            } else {
                const scalar magGradU = mag(Ub[b] - Ui[c]) * v.m.deltaCoeffs[f];
                const scalar nuW = mode == kNutU ? nutb[b] + nu : nuEffb[b];
                yp = y[b] * std::sqrt(nuW * magGradU) / nu;
            }
            out[b] = yp;
        });
}

// wallShearStress = -(Sf/|Sf|) & devReff, devReff = -nuEff dev(twoSymm(grad(U))).
void wallShearPatch(const fv::FvView v, label b0, label n, const Tensor* gradUb, const scalar* nuEffb, Vec3* out) {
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
    if (host.compressible())
        io::refuse("functionObjects", "wallShearStress and yPlus in a compressible solver are not implemented yet");
    const fv::FvContext& ctx = host.context();
    if (kind_ == Kind::wallShearStress && dict.found("patches")) {
        patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    } else {
        patches_ = wallPatches();
    }
    if (kind_ == Kind::yPlus) {
        y_.assign(models::nearWallDistance(host.polyMesh(), ctx.mesh().hostGeometry().cellCentres));
        yPlus_ = std::make_unique<fv::volScalarField>(ctx, "yPlus", scalar(0), "calculated");
        host.log() << "yPlus " << name_ << ":\n    processing all wall patches\n\n";
    } else {
        tau_ = std::make_unique<fv::volVectorField>(ctx, "wallShearStress", Vec3{}, "calculated");
        host.log() << "wallShearStress " << name_ << ":\n    processing "
                   << (dict.found("patches") ? "selected" : "all wall") << " patches\n\n";
    }
}

void WallFunctionObject::execute() {}

void WallFunctionObject::computeYPlus() {
    const fv::FvContext& ctx = host_.context();
    const auto& pl = ctx.patches();
    const fv::volVectorField& U = host_.U();
    const fv::volScalarField& nuEff = host_.turbulence().nuEff();
    const fv::volScalarField* nut = host_.findScalarField("nut");
    const fv::volScalarField* k = host_.findScalarField("k");
    const fv::volScalarField* nuF = host_.nuIsField() ? host_.findScalarField("nu") : nullptr;
    const scalar nu = host_.nu();
    const scalar Cmu25 = std::pow(scalar(0.09), scalar(0.25));
    const label nInt = ctx.nInternalFaces();
    for (label i : patches_) {
        int mode = kGeneric;
        if (nut) {
            const std::string& t = nut->patchField(i).type();
            if (t == "nutkWallFunction" && k) mode = kNutk;
            if (t == "nutUBlendedWallFunction") mode = kNutU;
        }
        yPlusPatch(ctx.view(), pl[i].start - nInt, pl[i].size, mode, nu, Cmu25, y_.data(), U.internal().data(),
                   U.boundary().data(), nuEff.boundary().data(), nut ? nut->boundary().data() : nullptr,
                   k ? k->internal().data() : nullptr, nuF ? nuF->boundary().data() : nullptr,
                   yPlus_->boundary().data());
    }
}

void WallFunctionObject::computeWallShearStress() {
    const fv::FvContext& ctx = host_.context();
    const auto& pl = ctx.patches();
    const fv::volVectorField& U = host_.U();
    const auto gradU = fv::fvc::grad(U, host_.schemes().grad("grad(" + U.name() + ")"));
    const fv::volScalarField& nuEff = host_.turbulence().nuEff();
    const label nInt = ctx.nInternalFaces();
    for (label i : patches_) {
        wallShearPatch(ctx.view(), pl[i].start - nInt, pl[i].size, gradU.boundary().data(), nuEff.boundary().data(),
                       tau_->boundary().data());
    }
}

void WallFunctionObject::write() {
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    std::ostream& log = host_.log();
    if (kind_ == Kind::yPlus) {
        computeYPlus();
        writeField(solvers::toFieldData(*yPlus_, solvers::dimensions(0, 0, 0)));
        const std::vector<scalar> yb = yPlus_->boundaryToHost();
        DatFile& f = file("yPlus");
        if (!headerWritten_) {
            f.header("y+ ()");
            f.columns({"patch", "min", "max", "average"});
            headerWritten_ = true;
        }
        if (log_) log << "yPlus " << name_ << " write:\n    writing field yPlus\n";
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
    } else {
        computeWallShearStress();
        writeField(solvers::toFieldData(*tau_, solvers::dimensions(0, 2, -2)));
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
            f.time(host_.timeName());
            f.word(pl[i].name) << s.mn << s.mx;
            f.endRow();
        }
    }
    if (log_) log << "\n";
}

}  // namespace vela::functionObjects
