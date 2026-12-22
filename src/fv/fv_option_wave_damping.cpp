// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's wave-library forcing fvModels (translated to types
// foundationIsotropicDamping and foundationVerticalDamping). Their common
// forcing base: a coefficient lambda (lambdaBoundary in the cells next to
// non-coupled boundaries, when given) times scale, the largest over the
// (origin, direction) pairs of the Function1 `scale` of the distance
// x = (C - origin) & direction along the normalised direction:
//   isotropicDamping: S = -c (U - value)           (implicit in U)
//   verticalDamping:  S = -forceCoeff (gg & rho U)  (explicit; gg = g g/|g|^2)
// with c = rho forceCoeff in density-weighted momentum equations.

#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/wave13.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::fv {

namespace {

class FoundationForcing : public FvOption {
public:
    FoundationForcing(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        UName_ = c.getOrDefault<std::string>("U", "U");
        setFieldNames({UName_});
        if (c.found("lambdaCoeff"))
            io::refuse("fvModels", name_ + ": lambdaCoeff (a forcing rate from the wave speed) is not supported yet");
        lambda_ = c.get<double>("lambda");
        lambdaBoundary_ = c.getOrDefault<double>("lambdaBoundary", 0.0);
        const bool sc = c.found("scale"), og = c.found("origin"), di = c.found("direction"), ogs = c.found("origins"),
                   dis = c.found("directions");
        const bool all = sc && ((og && di && !ogs && !dis) || (!og && !di && ogs && dis));
        if (!all)
            io::refuse("fvModels", name_ + ": needs scale with origin and direction (or origins and directions)" +
                                       " (OpenFOAM 13 then warns and applies no forcing)");
        std::vector<Vec3> origins, dirs;
        if (og) {
            origins = {readVec(c, "origin")};
            dirs = {readVec(c, "direction")};
        } else {
            c.readIfPresent("origins", origins);
            c.readIfPresent("directions", dirs);
            if (origins.empty() || origins.size() != dirs.size())
                io::refuse("fvModels", name_ + ": the same, non-zero number of origins and directions is needed");
        }
        const auto scale = Function1<scalar>::New("scale", c);
        const auto& C = host_.ctx.mesh().hostGeometry().cellCentres;
        const label nc = host_.ctx.nCells();
        std::vector<scalar> s(static_cast<std::size_t>(nc), 0);
        for (std::size_t i = 0; i < origins.size(); ++i) {
            const double m = std::sqrt(double(dirs[i].x) * dirs[i].x + double(dirs[i].y) * dirs[i].y +
                                       double(dirs[i].z) * dirs[i].z);
            const Vec3 d{scalar(dirs[i].x / m), scalar(dirs[i].y / m), scalar(dirs[i].z / m)};
            for (label k = 0; k < nc; ++k) {
                const Vec3 r = C[static_cast<std::size_t>(k)] - origins[i];
                const scalar x = r.x * d.x + r.y * d.y + r.z * d.z;
                const scalar v = scale->value(x);
                if (s[static_cast<std::size_t>(k)] < v) s[static_cast<std::size_t>(k)] = v;
            }
        }
        std::vector<scalar> fc(s.size());
        for (std::size_t k = 0; k < s.size(); ++k) fc[k] = static_cast<scalar>(lambda_) * s[k];
        if (lambdaBoundary_ > 0) {
            const PolyMesh& pm = host_.polyMesh;
            for (const Patch& p : pm.patches) {
                if (p.type == "empty" || p.type.rfind("cyclic", 0) == 0 || p.type.rfind("processor", 0) == 0 ||
                    p.type.rfind("nonConformal", 0) == 0)
                    continue;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const auto o = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)]);
                    fc[o] = static_cast<scalar>(lambdaBoundary_) * s[o];
                }
            }
        }
        forceCoeff_.assign(fc);
        scale_.assign(s);
    }

protected:
    static Vec3 readVec(const io::Dictionary& d, const char* key) {
        std::vector<double> v;
        d.readIfPresent(key, v);
        if (v.size() != 3) io::refuse("fvModels", d.path() + "/" + key + ": expected a vector");
        return Vec3{scalar(v[0]), scalar(v[1]), scalar(v[2])};
    }
    std::string UName_;
    double lambda_ = 0, lambdaBoundary_ = 0;
    Array<scalar> forceCoeff_, scale_;
};

class FoundationIsotropicDamping final : public FoundationForcing {
public:
    FoundationIsotropicDamping(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FoundationForcing(std::move(name), std::move(type), dict, host), value_(readVec(coeffs(), "value")) {}
    void addSup(fvVectorMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    // eqn == -fvm::Sp(c, U) + c value
    void apply(fvVectorMatrix& eqn, const scalar* rho) {
        const FvView v = eqn.context().view();
        scalar* diag = eqn.ldu().diag().data();
        Vec3* src = eqn.source().data();
        const scalar* k = forceCoeff_.data();
        const Vec3 val = value_;
        parallel_for(
            eqn.context().nCells(), VELA_LAMBDA(label c) {
                const scalar fc = rho ? rho[c] * k[c] : k[c];
                const scalar V = v.m.V[c];
                diag[c] += V * fc;
                src[c] += V * (fc * val);
            });
    }
    Vec3 value_;
};

class FoundationVerticalDamping final : public FoundationForcing {
public:
    FoundationVerticalDamping(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FoundationForcing(std::move(name), std::move(type), dict, host) {
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        const std::filesystem::path gp = std::filesystem::path(host.caseDir) / "constant" / "g";
        if (!std::filesystem::exists(gp)) io::refuse("fvModels", name_ + ": verticalDamping needs constant/g");
        const Vec3 g = options_detail::readDimensionedVector(io::readDictionary(gp.string(), po), "value");
        const scalar m2 = g.x * g.x + g.y * g.y + g.z * g.z;
        // sqr(g)/magSqr(g), symmetric: xx xy xz yy yz zz.
        gg_[0] = g.x * g.x / m2;
        gg_[1] = g.x * g.y / m2;
        gg_[2] = g.x * g.z / m2;
        gg_[3] = g.y * g.y / m2;
        gg_[4] = g.y * g.z / m2;
        gg_[5] = g.z * g.z / m2;
    }
    void addSup(fvVectorMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

private:
    // eqn == -forceCoeff (gg & rho U)
    void apply(fvVectorMatrix& eqn, const scalar* rho) {
        const FvView v = eqn.context().view();
        Vec3* src = eqn.source().data();
        const Vec3* U = eqn.psi().internal().data();
        const scalar* k = forceCoeff_.data();
        const scalar xx = gg_[0], xy = gg_[1], xz = gg_[2], yy = gg_[3], yz = gg_[4], zz = gg_[5];
        parallel_for(
            eqn.context().nCells(), VELA_LAMBDA(label c) {
                const Vec3 a = rho ? rho[c] * U[c] : U[c];
                const Vec3 ga{xx * a.x + xy * a.y + xz * a.z, xy * a.x + yy * a.y + yz * a.z,
                              xz * a.x + yz * a.y + zz * a.z};
                src[c] -= v.m.V[c] * (k[c] * ga);
            });
    }
    scalar gg_[6] = {0, 0, 0, 0, 0, 0};
};

// OpenFOAM 13 waveForcing: forces the liquid fraction and the velocity
// toward the wave solution (alphaWaves, Uwaves: the level-set fraction and
// average of the waves at the cells, at the start of each PIMPLE iteration):
//   alpha: S = -fc alpha + fc alphaWaves
//   U:     S = -rho fc U + rho fc Uwaves + scale (ddt(rho) + div(rhoPhi)) U
class FoundationWaveForcing final : public FoundationForcing, public VoFPhaseSource {
public:
    FoundationWaveForcing(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FoundationForcing(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        alphaName_ = "alpha." + c.get<std::string>("liquidPhase");
        setFieldNames({alphaName_, UName_});
        if (c.getOrDefault<bool>("writeForceFields", false))
            io::refuse("fvModels", name_ + ": writeForceFields is not supported");
        if (host_.ctx.mesh().moving())
            io::refuse("fvModels", name_ + ": waveForcing on a moving mesh is not supported yet");
    }
    const std::string& phaseFraction() const override { return alphaName_; }
    void correctVoF() override {
        const double t = host_.ctx.registry().time();
        const std::vector<double> a = waves13::cellFraction(host_.ctx, t);
        const std::vector<waves13::P3> u = waves13::cellVelocity(host_.ctx, t);
        std::vector<scalar> as(a.size());
        std::vector<Vec3> us(u.size());
        for (std::size_t i = 0; i < a.size(); ++i) {
            as[i] = static_cast<scalar>(a[i]);
            us[i] = Vec3{static_cast<scalar>(u[i].x), static_cast<scalar>(u[i].y), static_cast<scalar>(u[i].z)};
        }
        alphaWaves_.assign(as);
        Uwaves_.assign(us);
        corrected_ = true;
    }
    // Su = fc alphaWaves, Sp = -fc.
    void phaseSuSp(Array<scalar>& Su, Array<scalar>& Sp) override {
        needCorrected();
        const label nc = host_.ctx.nCells();
        Su = Array<scalar>(nc);
        Sp = Array<scalar>(nc);
        scalar* su = Su.data();
        scalar* sp = Sp.data();
        const scalar* k = forceCoeff_.data();
        const scalar* aw = alphaWaves_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                su[c] = k[c] * aw[c];
                sp[c] = -k[c];
            });
    }
    void addSup(fvVectorMatrix&, label) override {
        io::refuse("fvModels", name_ + ": waveForcing needs the density-weighted momentum equation");
    }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        needCorrected();
        if (!host_.vofMixture) io::refuse("fvModels", name_ + ": waveForcing needs a two-phase VoF solver");
        const OptionsHost::VoFMixture mix = host_.vofMixture();
        if (!mix.continuity) io::refuse("fvModels", name_ + ": this solver does not provide ddt(rho) + div(rhoPhi)");
        const Array<scalar> contErr = mix.continuity();
        const FvView v = eqn.context().view();
        scalar* diag = eqn.ldu().diag().data();
        Vec3* src = eqn.source().data();
        const scalar* r = rho.internal().data();
        const scalar* k = forceCoeff_.data();
        const scalar* sc = scale_.data();
        const scalar* ce = contErr.data();
        const Vec3* uw = Uwaves_.data();
        parallel_for(
            eqn.context().nCells(), VELA_LAMBDA(label c) {
                const scalar fc = r[c] * k[c];
                const scalar V = v.m.V[c];
                diag[c] += V * fc;
                src[c] += V * (fc * uw[c]);
                diag[c] -= V * (sc[c] * ce[c]);
            });
    }

private:
    void needCorrected() const {
        if (!corrected_) throw std::logic_error("waveForcing: sources asked for before correct()");
    }
    std::string alphaName_;
    Array<scalar> alphaWaves_;
    Array<Vec3> Uwaves_;
    bool corrected_ = false;
};

}  // namespace

std::unique_ptr<FvOption> makeWaveDampingOption(const std::string& name, const std::string& type,
                                                const io::Dictionary& dict, const OptionsHost& host) {
    if (type == "foundationIsotropicDamping")
        return std::make_unique<FoundationIsotropicDamping>(name, type, dict, host);
    if (type == "foundationVerticalDamping") return std::make_unique<FoundationVerticalDamping>(name, type, dict, host);
    if (type == "foundationWaveForcing") return std::make_unique<FoundationWaveForcing>(name, type, dict, host);
    return nullptr;
}

}  // namespace vela::fv
