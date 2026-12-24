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

#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/wave13.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::fv {

namespace {

class FoundationForcing : public FvOption {
public:
    FoundationForcing(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& c = coeffs();
        UName_ = c.getOrDefault<std::string>("U", "U");
        setFieldNames({UName_});
        const bool sc = c.found("scale"), og = c.found("origin"), di = c.found("direction"), ogs = c.found("origins"),
                   dis = c.found("directions");
        const bool all = sc && ((og && di && !ogs && !dis) || (!og && !di && ogs && dis));
        if (!all)
            io::refuse("fvModels", name_ + ": needs scale with origin and direction (or origins and directions)" +
                                       " (OpenFOAM 13 then warns and applies no forcing)");
        std::vector<Vec3> dirs;
        if (og) {
            origins_ = {readVec(c, "origin")};
            dirs = {readVec(c, "direction")};
        } else {
            c.readIfPresent("origins", origins_);
            c.readIfPresent("directions", dirs);
            if (origins_.empty() || origins_.size() != dirs.size())
                io::refuse("fvModels", name_ + ": the same, non-zero number of origins and directions is needed");
        }
        for (const Vec3& d : dirs) {
            const double m = std::sqrt(double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z);
            directions_.push_back(Vec3{scalar(d.x / m), scalar(d.y / m), scalar(d.z / m)});
        }
        scaleFn_ = Function1<scalar>::New("scale", c);
        // The cells next to non-coupled boundaries (lambdaBoundary).
        const PolyMesh& pm = host_.polyMesh;
        for (const Patch& p : pm.patches) {
            if (p.type == "empty" || p.type.rfind("cyclic", 0) == 0 || p.type.rfind("processor", 0) == 0 ||
                p.type.rfind("nonConformal", 0) == 0)
                continue;
            for (label f = p.start; f < p.start + p.size; ++f)
                boundaryCells_.push_back(pm.owner[static_cast<std::size_t>(f)]);
        }
    }

protected:
    static Vec3 readVec(const io::Dictionary& d, const char* key) {
        std::vector<double> v;
        d.readIfPresent(key, v);
        if (v.size() != 3) io::refuse("fvModels", d.path() + "/" + key + ": expected a vector");
        return Vec3{scalar(v[0]), scalar(v[1]), scalar(v[2])};
    }
    void readLambda() {
        lambda_ = coeffs().get<double>("lambda");
        lambdaBoundary_ = coeffs().getOrDefault<double>("lambdaBoundary", 0.0);
    }
    // forcing::scale(): the largest scale(x) over the (origin, direction)
    // pairs, x = (C - origin) & direction at the current cell centres.
    std::vector<scalar> cellScale(const std::vector<Vec3>& C) const {
        const label nc = host_.ctx.nCells();
        std::vector<scalar> s(static_cast<std::size_t>(nc), 0);
        for (std::size_t i = 0; i < origins_.size(); ++i) {
            const Vec3 d = directions_[i];
            for (label k = 0; k < nc; ++k) {
                const Vec3 r = C[static_cast<std::size_t>(k)] - origins_[i];
                const scalar v = scaleFn_->value(r.x * d.x + r.y * d.y + r.z * d.z);
                if (s[static_cast<std::size_t>(k)] < v) s[static_cast<std::size_t>(k)] = v;
            }
        }
        return s;
    }
    // The scale at the current cell centres (again after a move) and
    // forceCoeff = lambda scale (lambdaBoundary scale next to boundaries).
    virtual bool scaleFollowsMesh() const { return true; }
    // The centres are looked at again only after the mesh geometry changed.
    void refresh() {
        const FvMesh& fm = host_.ctx.mesh();
        bool moved = false;
        if (fm.geometryVersion() != scaleGeometry_ || scaleCentres_.empty()) {
            scaleGeometry_ = fm.geometryVersion();
            std::vector<Vec3> C = fm.cellCentresHost();
            moved = C.size() != scaleCentres_.size();
            for (std::size_t i = 0; !moved && i < C.size(); ++i)
                moved = C[i].x != scaleCentres_[i].x || C[i].y != scaleCentres_[i].y || C[i].z != scaleCentres_[i].z;
            if (moved && (scaleCentres_.empty() || scaleFollowsMesh())) {
                scaleHost_ = cellScale(C);
                scale_.assign(scaleHost_);
                scaleCentres_ = std::move(C);
                ++scaleVersion_;
            }
        }
        updateLambda();
        if (!moved && lambda_ == coefLambda_ && lambdaBoundary_ == coefLambdaBoundary_ && forceCoeff_.size() > 0)
            return;
        std::vector<scalar> fc(scaleHost_.size());
        for (std::size_t k = 0; k < fc.size(); ++k) fc[k] = static_cast<scalar>(lambda_) * scaleHost_[k];
        if (lambdaBoundary_ > 0)
            for (label o : boundaryCells_)
                fc[static_cast<std::size_t>(o)] =
                    static_cast<scalar>(lambdaBoundary_) * scaleHost_[static_cast<std::size_t>(o)];
        forceCoeff_.assign(fc);
        coefLambda_ = lambda_;
        coefLambdaBoundary_ = lambdaBoundary_;
    }
    virtual void updateLambda() {}
    // writeForceFields (OpenFOAM 13 forcing::writeForceFields, called once
    // by the constructors): <type>:scale and <type>:forceCoeff as
    // volScalarField::Internal files in the start time directory.
    void writeForceFields() {
        if (!coeffs().getOrDefault<bool>("writeForceFields", false)) return;
        host_.log << "    Writing forcing fields: forcing:scale, forcing:forceCoeff\n";
        refresh();
        // The solver's write format (controlDict read again without notices).
        io::WriteOptions opts;
        {
            io::ParseOptions po;
            po.caseDir = host_.caseDir;
            const io::Dictionary cd = io::readDictionary(host_.caseDir + "/system/controlDict", po);
            opts.binary = cd.getOrDefault<std::string>("writeFormat", "ascii") == "binary";
            opts.precision = cd.getOrDefault<int>("writePrecision", 6);
            const io::Entry* wc = cd.findEntry("writeCompression");
            if (wc && wc->isStream()) {
                const std::string v = io::toString(wc->stream());
                opts.compress = v == "on" || v == "yes" || v == "true" || v == "compressed";
            }
        }
        // OpenFOAM 13's type name (foundationWaveForcing -> waveForcing).
        std::string ofType = type_.rfind("foundation", 0) == 0 ? type_.substr(10) : type_;
        if (!ofType.empty()) ofType[0] = static_cast<char>(std::tolower(static_cast<unsigned char>(ofType[0])));
        auto write = [&](const std::string& field, const std::vector<scalar>& v, std::array<double, 7> dims) {
            io::FieldData out;
            out.name = ofType + ":" + field;
            out.className = "volScalarField::Internal";
            out.nComponents = 1;
            out.dimensions.exponents = dims;
            bool uniform = !v.empty();
            for (scalar x : v) uniform = uniform && x == v.front();
            out.internalUniform = uniform;
            if (uniform)
                out.internal.push_back(static_cast<double>(v.front()));
            else
                for (scalar x : v) out.internal.push_back(static_cast<double>(x));
            io::writeField(host_.dir(host_.startTime) + "/" + out.name, out, host_.startTime, opts);
        };
        write("scale", scaleHost_, {0, 0, 0, 0, 0, 0, 0});
        write("forceCoeff", forceCoeff_.toHost(), {0, 0, -1, 0, 0, 0, 0});
    }
    std::string UName_;
    double lambda_ = 0, lambdaBoundary_ = 0, coefLambda_ = -1, coefLambdaBoundary_ = -1;
    std::vector<Vec3> origins_, directions_, scaleCentres_;
    std::uint64_t scaleGeometry_ = 0;  // FvMesh::geometryVersion of scaleCentres_
    std::uint64_t scaleVersion_ = 0;   // counts the scaleHost_ updates
    std::unique_ptr<Function1<scalar>> scaleFn_;
    std::vector<label> boundaryCells_;
    std::vector<scalar> scaleHost_;
    Array<scalar> forceCoeff_, scale_;
};

class FoundationIsotropicDamping final : public FoundationForcing {
public:
    FoundationIsotropicDamping(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FoundationForcing(std::move(name), std::move(type), dict, host), value_(readVec(coeffs(), "value")) {
        readLambda();
        writeForceFields();
    }
    void addSup(fvVectorMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

    // eqn == -fvm::Sp(c, U) + c value (public: it launches a device lambda)
    void apply(fvVectorMatrix& eqn, const scalar* rho) {
        refresh();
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

private:
    Vec3 value_;
};

class FoundationVerticalDamping final : public FoundationForcing {
public:
    FoundationVerticalDamping(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FoundationForcing(std::move(name), std::move(type), dict, host) {
        readLambda();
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
        writeForceFields();
    }
    void addSup(fvVectorMatrix& eqn, label) override { apply(eqn, nullptr); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override { apply(eqn, rho.internal().data()); }

    // eqn == -forceCoeff (gg & rho U) (public: it launches a device lambda)
    void apply(fvVectorMatrix& eqn, const scalar* rho) {
        refresh();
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

private:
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
        if (c.found("lambdaCoeff")) {
            lambdaCoeff_ = c.get<double>("lambdaCoeff");
            lambdaBoundaryCoeff_ = c.getOrDefault<double>("lambdaBoundaryCoeff", 0.0);
            regionLength_ = regionLength();
            std::ostringstream os;
            os.precision(17);
            os << "    Volume average region length " << regionLength_ << "\n";
            host_.log << os.str();
        } else {
            readLambda();
        }
        writeForceFields();
    }
    const std::string& phaseFraction() const override { return alphaName_; }
    // alphaWaves and Uwaves only enter multiplied by forceCoeff: they are
    // computed (on the host) at the forced cells only, zero elsewhere, and
    // again only when the time, the points or the forced cells changed.
    void correctVoF() override {
        const double t = host_.ctx.registry().time();
        refresh();
        const std::uint64_t gen = waves13::pointsGeneration(host_.ctx);
        if (corrected_ && t == wavesTime_ && gen == wavesGeneration_ && scaleVersion_ == wavesScale_) return;
        const label nc = host_.ctx.nCells();
        if (wavesScale_ != scaleVersion_ || !corrected_) {
            std::vector<label> cells;
            for (label c = 0; c < nc; ++c)
                if (scaleHost_[static_cast<std::size_t>(c)] != 0) cells.push_back(c);
            forcedCells_ = std::move(cells);
            forcedCellsDev_.assign(forcedCells_);
        }
        const waves13::CellWaves w = waves13::cellWaves(host_.ctx, t, forcedCells_);
        const label n = static_cast<label>(forcedCells_.size());
        std::vector<scalar> as(static_cast<std::size_t>(n));
        std::vector<Vec3> us(static_cast<std::size_t>(n));
        for (std::size_t i = 0; i < as.size(); ++i) {
            as[i] = static_cast<scalar>(w.alpha[i]);
            us[i] = Vec3{static_cast<scalar>(w.U[i].x), static_cast<scalar>(w.U[i].y), static_cast<scalar>(w.U[i].z)};
        }
        if (alphaWaves_.size() != nc) {
            alphaWaves_ = Array<scalar>(nc);
            Uwaves_ = Array<Vec3>(nc);
        }
        fillArray(alphaWaves_, nc, scalar(0));
        fillArray(Uwaves_, nc, Vec3{0, 0, 0});
        if (n > 0) {
            Array<scalar> ad(as);
            Array<Vec3> ud(us);
            const label* idx = forcedCellsDev_.data();
            const scalar* a = ad.data();
            const Vec3* u = ud.data();
            scalar* ao = alphaWaves_.data();
            Vec3* uo = Uwaves_.data();
            parallel_for(
                n, VELA_LAMBDA(label i) {
                    ao[idx[i]] = a[i];
                    uo[idx[i]] = u[i];
                });
        }
        corrected_ = true;
        wavesTime_ = t;
        wavesGeneration_ = gen;
        wavesScale_ = scaleVersion_;
    }
    // Su = fc alphaWaves, Sp = -fc.
    void phaseSuSp(Array<scalar>& Su, Array<scalar>& Sp) override {
        needCorrected();
        refresh();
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
        refresh();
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
    // lambdaCoeff: lambda = lambdaCoeff maxWaveSpeed / regionLength (OpenFOAM
    // 13 evaluates the wave speed at the time deltaT).
    void updateLambda() override {
        if (lambdaCoeff_ <= 0) return;
        const double ws = waves13::superposition(host_.ctx).maxWaveSpeed(host_.deltaT ? host_.deltaT() : 0);
        lambda_ = lambdaCoeff_ * ws / regionLength_;
        lambdaBoundary_ = lambdaBoundaryCoeff_ * ws / regionLength_;
    }
    // forcing::regionLength: sum domainIntegrate(scale) over sum
    // domainIntegrate(direction & grad(scale)), Gauss linear on the start
    // mesh, the boundary values scale(x) at the face centres.
    double regionLength() const {
        const PolyMesh& pm = host_.polyMesh;
        for (const Patch& p : pm.patches)
            if (p.size > 0 && (p.type.rfind("cyclic", 0) == 0 || p.type.rfind("processor", 0) == 0 ||
                               p.type.rfind("nonConformal", 0) == 0))
                io::refuse("fvModels", name_ + ": lambdaCoeff with coupled patches is not supported");
        const MeshGeometry g = computeGeometry(pm);
        const std::size_t nc = g.cellVolumes.size();
        const label nif = pm.nInternalFaces();
        double vs = 0, vgrads = 0;
        for (std::size_t i = 0; i < origins_.size(); ++i) {
            const Vec3 d = directions_[i];
            const auto xOf = [&](const Vec3& c) {
                const Vec3 r = c - origins_[i];
                return r.x * d.x + r.y * d.y + r.z * d.z;
            };
            std::vector<double> sc(nc);
            for (std::size_t k = 0; k < nc; ++k) sc[k] = scaleFn_->value(xOf(g.cellCentres[k]));
            std::vector<Vec3> gr(nc, Vec3{0, 0, 0});
            for (label f = 0; f < nif; ++f) {
                const auto o = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)]);
                const auto n = static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)]);
                const Vec3& Sf = g.faceAreas[static_cast<std::size_t>(f)];
                const Vec3& Cf = g.faceCentres[static_cast<std::size_t>(f)];
                const Vec3 a = Cf - g.cellCentres[o], b = g.cellCentres[n] - Cf;
                const double SfdOwn = std::abs(Sf.x * a.x + Sf.y * a.y + Sf.z * a.z);
                const double SfdNei = std::abs(Sf.x * b.x + Sf.y * b.y + Sf.z * b.z);
                const double w = SfdNei / (SfdOwn + SfdNei);
                const double sf = w * (sc[o] - sc[n]) + sc[n];
                gr[o] = gr[o] + scalar(sf) * Sf;
                gr[n] = gr[n] - scalar(sf) * Sf;
            }
            for (const Patch& p : pm.patches) {
                if (p.type == "empty") continue;
                for (label f = p.start; f < p.start + p.size; ++f) {
                    const auto o = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)]);
                    const double sf = scaleFn_->value(xOf(g.faceCentres[static_cast<std::size_t>(f)]));
                    gr[o] = gr[o] + scalar(sf) * g.faceAreas[static_cast<std::size_t>(f)];
                }
            }
            double a = 0, b = 0;
            for (std::size_t k = 0; k < nc; ++k) a += g.cellVolumes[k] * sc[k];
            for (std::size_t k = 0; k < nc; ++k) {
                const double V = g.cellVolumes[k];
                const Vec3 gk{scalar(gr[k].x / V), scalar(gr[k].y / V), scalar(gr[k].z / V)};
                b += V * (d.x * gk.x + d.y * gk.y + d.z * gk.z);
            }
            vs += a;
            vgrads += b;
        }
        return vs / vgrads;
    }
    double lambdaCoeff_ = 0, lambdaBoundaryCoeff_ = 0, regionLength_ = 0;
    void needCorrected() const {
        if (!corrected_) throw std::logic_error("waveForcing: sources asked for before correct()");
    }
    std::string alphaName_;
    Array<scalar> alphaWaves_;
    Array<Vec3> Uwaves_;
    bool corrected_ = false;
    double wavesTime_ = 0;
    std::uint64_t wavesGeneration_ = 0, wavesScale_ = 0;
    std::vector<label> forcedCells_;
    Array<label> forcedCellsDev_;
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
