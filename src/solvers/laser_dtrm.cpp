// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

// laserDTRM: a laser beam as discrete transfer rays (OpenFOAM v1912's
// radiation model of icoReactingMultiphaseInterFoam, also loadable with
// libs (laserDTRM) in the other solvers with radiation). Written from the
// documented behaviour of v1912:
//
//   - The beam (focalLaserPosition, laserDirection, focalLaserRadius:
//     Function1s of time) is cut into nr rings of nTheta sectors. Each
//     sector seeds one ray at its centre radius on a unit vector normal to
//     the beam (drawn once with Random(1234)), rotated about the beam axis,
//     aimed at the same point moved half the mesh's bounding-box diagonal
//     down the beam. Its intensity Ip(r, theta) follows `mode` (Gaussian,
//     GaussianPeak, uniform); its area is the sector's.
//   - The rays are seeded when the model is built and again after every
//     calculation, at the time of that moment: a calculation moves the rays
//     seeded by the previous one.
//   - A ray is tracked through the cells (barycentric tracking) to the
//     first boundary face. Over each cell segment ds, with the cell values
//     of the absorption a, emission e and E and T:
//       I1 = (I + ds (e sigma T^4/pi + E))/(1 + ds a),
//     and the cell gains (I - max(I1, 0)) dA. A ray below 1% of its initial
//     intensity stops.
//   - Q (W/m^3) = the gains per cell volume is the energy source (Ru); Rp
//     is zero. The rays seeded last are written as the DTRMCloud cloud.
//
// The absorption comes from constantAbsorptionEmission, none, or
// localDensityAbsorptionEmission (sum over phases of max(alpha, 0) times
// a coefficient, the phase fractions looked up by name).
//
// Reflection (reflectionModel ((from to to) { type ...; })): the cells of
// `to` (alpha.to > alphaCut) at the interface (|nHat| > 0.99, grad(from) .
// grad(to) < 0, nHat = (alpha.to grad(alpha.from) - alpha.from
// grad(alpha.to))/(|..| + 1e-7/cbrt(mean V))) reflect. A ray entering such
// a cell from elsewhere spawns a reflected ray (intensity rho I, specular
// direction about nHat interpolated cell-to-point onto the face it hit,
// started 0.1 cbrt(V) back along its path) and continues with (1 - rho) I.
// rho: FresnelLaser (epsilon) or Fresnel (nk1, nk2; v1912 passes the
// cosine as the angle), clipped to [0, 0.98]; noReflection.

#include "laser_dtrm.hpp"

#include <cmath>
#include <filesystem>
#include <sstream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2 * kPi;
constexpr double kSmall = 1e-15;

struct V3 {
    double x = 0, y = 0, z = 0;
};
V3 operator+(const V3& a, const V3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V3 operator-(const V3& a, const V3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V3 operator*(double s, const V3& a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
double mag(const V3& a) { return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z); }
V3 v3(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
Vec3 vec(const V3& v) { return {scalar(v.x), scalar(v.y), scalar(v.z)}; }

// Foam::normalised / vector::normalise: zero below ROOTVSMALL.
V3 normalised(const V3& v) {
    const double s = mag(v);
    if (s < 1e-150) return {};
    return {v.x / s, v.y / s, v.z / s};
}

// quaternion(d, theta).R() & v.
V3 rotate(const V3& d, double theta, const V3& v) {
    const double w = std::cos(0.5 * theta);
    const double f = std::sin(0.5 * theta) / mag(d);
    const double qx = f * d.x, qy = f * d.y, qz = f * d.z;
    const double w2 = w * w, x2 = qx * qx, y2 = qy * qy, z2 = qz * qz;
    const double txy = 2 * qx * qy, twz = 2 * w * qz, txz = 2 * qx * qz;
    const double twy = 2 * w * qy, tyz = 2 * qy * qz, twx = 2 * w * qx;
    const double r[9] = {w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz,        w2 - x2 + y2 - z2,
                         tyz - twx,         txz - twy, tyz + twx, w2 - x2 - y2 + z2};
    return {r[0] * v.x + r[1] * v.y + r[2] * v.z, r[3] * v.x + r[4] * v.y + r[5] * v.z,
            r[6] * v.x + r[7] * v.y + r[8] * v.z};
}

// E.source += V*Ru (an explicit energy source per cell, W/m^3).
void addCellSource(fv::fvScalarMatrix& E, const scalar* Ru) {
    const fv::FvView v = E.context().view();
    scalar* src = E.source().data();
    parallel_for(E.context().nCells(), VELA_LAMBDA(label c) { src[c] += v.m.V[c] * Ru[c]; });
}

class LaserDTRM final : public Radiation {
public:
    LaserDTRM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, thermo::FluidThermo& thermo,
              std::ostream& log, const io::Dictionary& dict, long long solverFreq);

    // EEqn == Sh: Ru = Q, Rp = 0.
    void addSh(fv::fvScalarMatrix& E) const override { addCellSource(E, Q_->internal().data()); }
    std::vector<io::FieldData> modelWriteData() const override { return {toFieldData(*Q_, dimensions(1, -1, -3))}; }
    const fv::volScalarField& qr() const override { return *qrZero_; }
    void writeFiles(const std::string& timeDir, int precision) const override;

protected:
    void calculate(bool finalIter) override;

private:
    enum class Mode { gaussian, gaussianPeak, uniform };
    struct Ray {
        lagrangian::TrackState s;
        V3 p0, p1;
        double I0 = 0, I = 0, dA = 0;
        label origId = 0;
        label transmissiveId = -1;
    };
    struct Reflection {
        std::string from, to, type;
        double epsilon = 0;
        double nk1[2] = {0, 0}, nk2[2] = {0, 0};
        double rho(double cosTheta) const;
    };

    double calculateIp(double r, double t) const;
    void initialise(double t);
    void absorption(std::vector<double>& a, std::vector<double>& e, std::vector<double>& E) const;
    bool moveRay(Ray& p, const std::vector<double>& a, const std::vector<double>& e, const std::vector<double>& E,
                 const std::vector<double>& T, std::vector<double>& Q, std::vector<Ray>& work);
    const fv::volScalarField& phaseField(const std::string& name) const;
    void findReflectingCells();
    V3 faceInterpolateNHat(label cell, label face, const V3& pos) const;
    bool seed(const V3& p0, const V3& p1, double I, double dA, std::vector<Ray>& into);

    const fv::FvContext& ctx_;
    const fv::FvSchemes& schemes_;
    thermo::FluidThermo& thermo_;
    std::ostream& log_;
    Mode mode_ = Mode::gaussian;
    label nTheta_ = 0, nr_ = 0;
    double maxTrackLength_ = 0, focalRadius_ = 0, sigma_ = 0, I0_ = 0, sigmaSB_ = 0;
    std::unique_ptr<fv::Function1<Vec3>> position_, direction_;
    std::unique_ptr<fv::Function1<scalar>> power_;
    // Absorption/emission model.
    enum class AbsModel { none, constant, localDensity };
    AbsModel absModel_ = AbsModel::none;
    double aConst_ = 0, eConst_ = 0, EConst_ = 0;
    std::vector<std::string> alphaNames_;
    std::vector<double> aCoeff_, eCoeff_, ECoeff_;

    const PolyMesh& mesh_;
    MeshGeometry geometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    lagrangian::TrackMeshView view_;
    std::vector<char> patchKills_;  // per patch: the rays end there
    std::vector<Ray> rays_;
    std::vector<Reflection> reflections_;
    double alphaCut_ = 0.5;
    std::vector<label> reflecting_;  // per cell: the reflection model, -1 none
    std::vector<V3> nHatPoints_;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp_;
    label nextOrigId_ = 0;
    std::unique_ptr<fv::volScalarField> Q_, qrZero_;
};

LaserDTRM::LaserDTRM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes,
                     thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq)
    : Radiation(solverFreq), ctx_(ctx), schemes_(schemes), thermo_(thermo), log_(log), mesh_(c.polyMesh()) {
    log_ << "Selecting radiationModel laserDTRM\n";
    if (parallel::nRanks() > 1)
        io::refuse("radiation", "radiation model laserDTRM in a decomposed run (serial runs are supported)");
    const std::string mode = dict.get<std::string>("mode");
    if (mode == "Gaussian")
        mode_ = Mode::gaussian;
    else if (mode == "GaussianPeak")
        mode_ = Mode::gaussianPeak;
    else if (mode == "uniform")
        mode_ = Mode::uniform;
    else if (mode == "manual")
        io::refuse("radiation", "laserDTRM mode manual (Gaussian, GaussianPeak and uniform are supported)");
    else
        throw std::runtime_error("radiationProperties: unknown laserDTRM mode " + mode +
                                 " (Gaussian, manual, uniform, GaussianPeak)");
    nTheta_ = dict.get<label>("nTheta");
    nr_ = dict.get<label>("nr");
    position_ = fv::Function1<Vec3>::New("focalLaserPosition", dict);
    direction_ = fv::Function1<Vec3>::New("laserDirection", dict);
    focalRadius_ = dict.get<double>("focalLaserRadius");
    (void)dict.getOrDefault<double>("qualityBeamLaser", 0.0);
    power_ = fv::Function1<scalar>::New("laserPower", dict);
    if (const io::Entry* re = dict.findEntry("reflectionModel")) {
        // ((from to to) { type ...; } ...) or (a and b): first and second
        // as written.
        const io::TokenList& t = re->isStream() ? re->stream() : io::TokenList{};
        const auto bad = [&] {
            throw std::runtime_error(
                "radiationProperties: cannot read reflectionModel (expected ((phase1 to phase2) "
                "{ type ...; }) or (phase1 and phase2))");
        };
        std::size_t i = 0;
        if (t.empty() || !t[0].isPunct('(')) bad();
        ++i;
        while (i < t.size() && !t[i].isPunct(')')) {
            Reflection r;
            if (i + 4 >= t.size() || !t[i].isPunct('(') || !t[i + 1].isWord() || !t[i + 2].isWord() ||
                !t[i + 3].isWord() || !t[i + 4].isPunct(')'))
                bad();
            const std::string kind = t[i + 2].text;
            if (kind != "to" && kind != "and")
                throw std::runtime_error("radiationProperties: reflectionModel: phase pair type is not recognised (" +
                                         t[i + 1].text + " " + kind + " " + t[i + 3].text +
                                         "): use (dispersed to continuous) or (phase1 and phase2)");
            r.from = t[i + 1].text;
            r.to = t[i + 3].text;
            i += 5;
            if (i >= t.size() || !t[i].isPunct('{')) bad();
            std::size_t depth = 0, j = i;
            std::string text;
            for (; j < t.size(); ++j) {
                if (t[j].isPunct('{')) ++depth;
                if (t[j].isPunct('}') && --depth == 0) break;
                if (j > i) text += t[j].toString() + (t[j].isPunct(';') ? "\n" : " ");
            }
            if (j >= t.size()) bad();
            const io::Dictionary rd = io::parseDictionary(text, "radiationProperties: reflectionModel");
            r.type = rd.get<std::string>("type");
            log_ << "Selecting reflectionModel " << r.type << "\n";
            if (r.type == "FresnelLaser") {
                r.epsilon = rd.get<double>("epsilon");
            } else if (r.type == "Fresnel") {
                const io::Dictionary* fc = rd.findDict("FresnelCoeffs");
                if (!fc)
                    throw std::runtime_error("radiationProperties: reflectionModel Fresnel: FresnelCoeffs not found");
                const std::vector<double> n1 = fc->get<std::vector<double>>("nk1");
                const std::vector<double> n2 = fc->get<std::vector<double>>("nk2");
                if (n1.size() != 2 || n2.size() != 2)
                    throw std::runtime_error("radiationProperties: Fresnel nk1 and nk2 are pairs (n k)");
                r.nk1[0] = n1[0];
                r.nk1[1] = n1[1];
                r.nk2[0] = n2[0];
                r.nk2[1] = n2[1];
            } else if (r.type != "noReflection") {
                throw std::runtime_error("radiationProperties: unknown reflectionModel type " + r.type +
                                         " (Fresnel, FresnelLaser, noReflection)");
            }
            reflections_.push_back(r);
            i = j + 1;
        }
        re->markUsed();
        // v1912 keeps the models in a hash table whose order (the model
        // index of a cell in several interfaces) depends on the hash.
        if (reflections_.size() > 1)
            io::refuse("radiation", "laserDTRM with more than one reflectionModel phase pair (one is supported)");
    }
    alphaCut_ = dict.getOrDefault<double>("alphaCut", 0.5);
    if (mode_ == Mode::gaussianPeak) {
        I0_ = dict.get<double>("I0");
        sigma_ = dict.get<double>("sigma");
    } else if (mode_ == Mode::gaussian) {
        sigma_ = dict.get<double>("sigma");
    }
    sigmaSB_ = stefanBoltzmann();

    // Absorption and emission.
    const std::string ae = dict.getOrDefault<std::string>("absorptionEmissionModel", "none");
    if (ae == "none" || ae == "noAbsorptionEmission") {
        absModel_ = AbsModel::none;
    } else if (ae == "constantAbsorptionEmission") {
        const io::Dictionary* coeffs = dict.findDict("constantAbsorptionEmissionCoeffs");
        if (!coeffs) throw std::runtime_error("radiationProperties: constantAbsorptionEmissionCoeffs not found");
        absModel_ = AbsModel::constant;
        aConst_ = fv::options_detail::readDimensionedScalar(*coeffs, "absorptivity");
        eConst_ = fv::options_detail::readDimensionedScalar(*coeffs, "emissivity");
        EConst_ = fv::options_detail::readDimensionedScalar(*coeffs, "E");
    } else if (ae == "localDensityAbsorptionEmission") {
        const io::Dictionary* coeffs = dict.findDict("localDensityAbsorptionEmissionCoeffs");
        if (!coeffs) throw std::runtime_error("radiationProperties: localDensityAbsorptionEmissionCoeffs not found");
        absModel_ = AbsModel::localDensity;
        alphaNames_ = coeffs->get<std::vector<std::string>>("alphaNames");
        aCoeff_ = coeffs->get<std::vector<double>>("aCoeff");
        eCoeff_ = coeffs->get<std::vector<double>>("eCoeff");
        ECoeff_ = coeffs->get<std::vector<double>>("ECoeff");
        const std::size_t n = alphaNames_.size();
        if (aCoeff_.size() < n || eCoeff_.size() < n || ECoeff_.size() < n)
            throw std::runtime_error(
                "localDensityAbsorptionEmissionCoeffs: aCoeff, eCoeff and ECoeff need a value per alphaNames entry");
    } else {
        io::refuse("radiation", "absorptionEmissionModel " + ae +
                                    " with laserDTRM (none, constantAbsorptionEmission and "
                                    "localDensityAbsorptionEmission are supported)");
    }
    const std::string sc = dict.getOrDefault<std::string>("scatterModel", "none");
    if (sc != "none")
        io::refuse("radiation", "scatterModel " + sc + " with laserDTRM (the rays do not scatter; none is supported)");

    // The tracking mesh.
    geometry_ = computeGeometry(mesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(mesh_, geometry_);
    view_ = trackMesh_->hostView();
    if (trackMesh_->nGeometricD() != 3)
        throw std::runtime_error("radiation model laserDTRM: current functionality limited to 3-D cases");
    for (const Patch& p : mesh_.patches) {
        if (p.type == "wall" || p.type == "patch" || p.type == "mappedWall" || p.type == "mappedPatch") {
            patchKills_.push_back(1);
        } else {
            io::refuse("radiation", "laserDTRM rays on patch " + p.name + " of type " + p.type +
                                        " (wall and patch boundaries are supported)");
        }
    }
    // boundBox of the points: |max - min|.
    V3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (const Vec3& q : mesh_.points) {
        lo = {std::min(lo.x, double(q.x)), std::min(lo.y, double(q.y)), std::min(lo.z, double(q.z))};
        hi = {std::max(hi.x, double(q.x)), std::max(hi.y, double(q.y)), std::max(hi.z, double(q.z))};
    }
    maxTrackLength_ = mag(hi - lo);

    if (!reflections_.empty()) pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(mesh_, geometry_);
    Q_ = std::make_unique<fv::volScalarField>(ctx, "Q", scalar(0), "calculated");
    qrZero_ = std::make_unique<fv::volScalarField>(ctx, "qr", scalar(0), "calculated");
    initialise(ctx_.registry().time());
}

double LaserDTRM::calculateIp(double r, double t) const {
    switch (mode_) {
        case Mode::gaussianPeak:
            return I0_ * std::exp(-2.0 * (r * r) / (sigma_ * sigma_));
        case Mode::gaussian: {
            const double power = double(power_->value(t));
            const double I0 = power / (kTwoPi * (sigma_ * sigma_));
            return I0 * std::exp(-(r * r) / 2.0 / (sigma_ * sigma_));
        }
        case Mode::uniform: {
            const double power = double(power_->value(t));
            return power / (kPi * (focalRadius_ * focalRadius_));
        }
    }
    return 0;
}

void LaserDTRM::initialise(double t) {
    rays_.clear();
    const V3 lPosition = v3(position_->value(t));
    const V3 lDir = normalised(v3(direction_->value(t)));

    V3 rArea;
    double magr = 0;
    {
        lagrangian::CloudRandom rnd(1234);
        while (magr < 1e-300) {
            V3 v;
            v.x = rnd.sample01();
            v.y = rnd.sample01();
            v.z = rnd.sample01();
            rArea = v - dot(v, lDir) * lDir;
            magr = mag(rArea);
        }
    }
    rArea = normalised(rArea);

    const double dr = focalRadius_ / double(nr_);
    const double dTheta = kTwoPi / double(nTheta_);
    label nMissed = 0;
    for (label ri = 0; ri < nr_; ++ri) {
        const double r1 = kSmall + dr * double(ri);
        const double r2 = r1 + dr;
        const double rP = (r1 + r2) / 2;
        const V3 localR = ((r1 + r2) / 2) * rArea;
        const V3 finalR = rP * rArea;
        const double theta0 = 0.0;
        for (label ti = 0; ti < nTheta_; ++ti) {
            const double theta1 = theta0 + kSmall + dTheta * double(ti);
            const double theta2 = theta1 + dTheta;
            const double thetaP = (theta1 + theta2) / 2.0;
            const V3 initialPos = rotate(lDir, thetaP, localR);
            const V3 finalPos = rotate(lDir, thetaP, finalR);
            const V3 p0 = lPosition + initialPos;
            const V3 p1 = (lPosition + finalPos) + (0.5 * maxTrackLength_) * lDir;
            const double Ip = calculateIp(rP, t);
            const double dAi = ((r2 * r2) - (r1 * r1)) * (theta2 - theta1) / 2.0;
            if (!seed(p0, p1, Ip, dAi, rays_)) {
                ++nMissed;
                if (nMissed <= 10) {
                    std::ostringstream os;
                    os.precision(15);
                    os << "--> laserDTRM: cannot find owner cell for focalPoint at (" << p0.x << " " << p0.y << " "
                       << p0.z << ")\n";
                    log_ << os.str();
                }
            }
        }
    }
    if (nMissed) log_ << "Seeding missed " << nMissed << " locations\n";
}

bool LaserDTRM::seed(const V3& p0, const V3& p1, double I, double dA, std::vector<Ray>& into) {
    const label cell = trackMesh_->findCell(vec(p0));
    if (cell < 0) return false;
    Ray p;
    p.s = lagrangian::locateFromCellCentre(*trackMesh_, view_, vec(p0), cell);
    p.p0 = p0;
    p.p1 = p1;
    p.I0 = p.I = I;
    p.dA = dA;
    p.origId = nextOrigId_++;
    into.push_back(p);
    return true;
}

const fv::volScalarField& LaserDTRM::phaseField(const std::string& name) const {
    const fv::volScalarField* f = fieldLookup_ ? fieldLookup_(name) : nullptr;
    if (!f) f = ctx_.registry().scalarField(name);
    if (!f)
        io::refuse("radiation", "laserDTRM: field " + name +
                                    " (no such field in this run: a solver phase fraction or a readFields field)");
    return *f;
}

double LaserDTRM::Reflection::rho(double c) const {
    if (type == "FresnelLaser") {
        const double eps = epsilon;
        return 0.5 * ((1 + (1 - eps * c) * (1 - eps * c)) / (1 + (1 + eps * c) * (1 + eps * c)) +
                      (eps * eps - 2 * eps * c + 2 * (c * c)) / (eps * eps + 2 * eps * c + 2 * (c * c)));
    }
    if (type == "Fresnel") {
        // v1912 passes cos(theta) as the incident angle.
        const double angle = c;
        const double n1 = nk1[0] * nk1[0];
        const double n2 = nk2[0] * nk2[0];
        const double k2 = nk2[1] * nk2[1];
        const double s1 = std::sin(angle);
        const double base = n2 - k2 - n1 * (s1 * s1);
        const double root = std::sqrt(base * base + 4 * n2 * k2);
        const double sqrP = 0.5 * (root + base);
        const double sqrQ = 0.5 * (root - base);
        const double c1 = std::cos(angle), t1 = std::tan(angle);
        const double a = std::sqrt(n1) * c1 - std::sqrt(sqrP), b = std::sqrt(n1) * c1 + std::sqrt(sqrP);
        const double rhoP = ((a * a) + sqrQ) / ((b * b) + sqrQ);
        const double cN = std::sqrt(sqrP) - std::sqrt(n1) * s1 * t1, dN = std::sqrt(sqrP) + std::sqrt(n1) * s1 * t1;
        const double rhoN = (((cN * cN) + sqrQ) / ((dN * dN) + sqrQ)) * rhoP;
        return 0.5 * (rhoP + rhoN);
    }
    return 0;
}

void LaserDTRM::findReflectingCells() {
    const std::size_t n = static_cast<std::size_t>(mesh_.nCells);
    reflecting_.assign(n, -1);
    std::vector<V3> nHat(n);
    // deltaN = 1e-7/cbrt(average(V)).
    double sumV = 0;
    for (std::size_t c = 0; c < n; ++c) sumV += double(geometry_.cellVolumes[c]);
    const double deltaN = 1e-7 / std::cbrt(sumV / double(n));
    for (std::size_t m = 0; m < reflections_.size(); ++m) {
        const Reflection& r = reflections_[m];
        const fv::volScalarField& from = phaseField("alpha." + r.from);
        const fv::volScalarField& to = phaseField("alpha." + r.to);
        const std::vector<scalar> a1 = from.internal().toHost(), a2 = to.internal().toHost();
        const std::vector<Vec3> g1 =
            fv::fvc::grad(from, schemes_.grad("grad(" + from.name() + ")")).internal().toHost();
        const std::vector<Vec3> g2 = fv::fvc::grad(to, schemes_.grad("grad(" + to.name() + ")")).internal().toHost();
        for (std::size_t c = 0; c < n; ++c) {
            const V3 G1 = v3(g1[c]), G2 = v3(g2[c]);
            const V3 gA = double(a2[c]) * G1 - double(a1[c]) * G2;
            const double d = mag(gA) + deltaN;
            const V3 nP{gA.x / d, gA.y / d, gA.z / d};
            const double nearInterface = double(a2[c]) - alphaCut_ > 0 ? 1 : 0;
            const double mask = nearInterface * dot(G1, G2);
            if (nearInterface != 0 && mag(nP) > 0.99 && mask < 0) {
                reflecting_[c] = static_cast<label>(m);
                if (mag(nHat[c]) == 0.0) nHat[c] = nHat[c] + nP;
            }
        }
    }
    // interpolationCellPoint: nHat at the points (its boundary values are
    // zero).
    std::vector<Vec3> in(n);
    for (std::size_t c = 0; c < n; ++c) in[c] = vec(nHat[c]);
    Array<Vec3> internal(in),
        boundary(std::vector<Vec3>(static_cast<std::size_t>(mesh_.nFaces() - mesh_.nInternalFaces()), Vec3{}));
    Array<Vec3> pts(static_cast<std::size_t>(pointInterp_->nPoints()));
    pointInterp_->interpolate(internal, boundary, pts);
    const std::vector<Vec3> ph = pts.toHost();
    nHatPoints_.resize(ph.size());
    for (std::size_t i = 0; i < ph.size(); ++i) nHatPoints_[i] = v3(ph[i]);
}

// cellPointWeight(mesh, position, cell, face).interpolate with the
// particle on `face`: the owner's face triangle (tet base point fan) that
// contains the position, its barycentric weights on the point values.
V3 LaserDTRM::faceInterpolateNHat(label /*cell*/, label face, const V3& pos) const {
    const label own = view_.owner[face];
    const label nv = view_.faceOffsets[face + 1] - view_.faceOffsets[face];
    const V3 Sf = v3(geometry_.faceAreas[static_cast<std::size_t>(face)]);
    const double faceAreaSqr = dot(Sf, Sf);
    for (label tetPt = 1; tetPt <= nv - 2; ++tetPt) {
        label tri[3];
        lagrangian::faceTriIs(view_, own, face, tetPt, tri);
        const V3 a = v3(view_.points[tri[0]]), b = v3(view_.points[tri[1]]), c = v3(view_.points[tri[2]]);
        const V3 v0 = b - a, v1 = c - a, v2 = pos - a;
        const double d00 = dot(v0, v0), d01 = dot(v0, v1), d11 = dot(v1, v1), d20 = dot(v2, v0), d21 = dot(v2, v1);
        const double denom = d00 * d11 - d01 * d01;
        double w[3];
        if (std::fabs(denom) < kSmall) {
            w[0] = w[1] = w[2] = 1.0 / 3.0;
        } else {
            w[1] = (d11 * d20 - d01 * d21) / denom;
            w[2] = (d00 * d21 - d01 * d20) / denom;
            w[0] = 1.0 - w[1] - w[2];
        }
        if (0.25 * std::fabs(denom) / faceAreaSqr > kSmall && w[0] + kSmall > 0 && w[1] + kSmall > 0 &&
            w[0] + w[1] < 1 + kSmall) {
            const V3& p0 = nHatPoints_[static_cast<std::size_t>(tri[0])];
            const V3& p1 = nHatPoints_[static_cast<std::size_t>(tri[1])];
            const V3& p2 = nHatPoints_[static_cast<std::size_t>(tri[2])];
            // psi[cell]*0 + psip[v0] w0 + psip[v1] w1 + psip[v2] w2
            return {((0.0 + p0.x * w[0]) + p1.x * w[1]) + p2.x * w[2],
                    ((0.0 + p0.y * w[0]) + p1.y * w[1]) + p2.y * w[2],
                    ((0.0 + p0.z * w[0]) + p1.z * w[1]) + p2.z * w[2]};
        }
    }
    throw std::runtime_error(
        "laserDTRM: a ray hit a reflecting interface on a face none of whose triangles contains it (the nearest-"
        "triangle fallback is not supported)");
}

void LaserDTRM::absorption(std::vector<double>& a, std::vector<double>& e, std::vector<double>& E) const {
    const std::size_t n = static_cast<std::size_t>(mesh_.nCells);
    if (absModel_ == AbsModel::localDensity) {
        a.assign(n, 0.0);
        e.assign(n, 0.0);
        E.assign(n, 0.0);
        for (std::size_t i = 0; i < alphaNames_.size(); ++i) {
            const std::vector<scalar> al = phaseField(alphaNames_[i]).internal().toHost();
            for (std::size_t c = 0; c < n; ++c) {
                const double m = std::max(double(al[c]), 0.0);
                a[c] += m * aCoeff_[i];
                e[c] += m * eCoeff_[i];
                E[c] += m * ECoeff_[i];
            }
        }
        return;
    }
    a.assign(n, aConst_);
    e.assign(n, eConst_);
    E.assign(n, EConst_);
}

bool LaserDTRM::moveRay(Ray& p, const std::vector<double>& a, const std::vector<double>& e,
                        const std::vector<double>& E, const std::vector<double>& T, std::vector<double>& Q,
                        std::vector<Ray>& work) {
    bool keep = true;
    const V3 s = p.p1 - p.p0;  // deviationFromMeshCentre is zero on 3-D meshes
    // trackToAndHitFace: to the next face; a boundary face ends the ray
    // (wall and patch boundaries).
    auto trackAndHit = [&](double f) {
        bool ok = true;
        lagrangian::trackToFace(view_, p.s, vec(f * s), scalar(f), ok);
        if (!ok) throw std::runtime_error("laserDTRM: a ray could not be tracked (broken mesh topology)");
        if (lagrangian::onInternalFace(view_, p.s)) {
            lagrangian::changeCell(view_, p.s);
        } else if (lagrangian::onBoundaryFace(view_, p.s)) {
            keep = false;
        }
    };
    do {
        const V3 pos0 = v3(lagrangian::position(view_, p.s));
        const label cell1 = p.s.cell;
        const double f = 1 - double(p.s.stepFraction);
        trackAndHit(f);
        const V3 p1 = v3(lagrangian::position(view_, p.s));
        V3 dsv = p1 - pos0;
        double ds = mag(dsv);
        if (ds == 0) {
            trackAndHit(f);
            dsv = p1 - v3(lagrangian::position(view_, p.s));
            ds = mag(dsv);
        }
        const std::size_t c = static_cast<std::size_t>(cell1);
        const double T4 = (T[c] * T[c]) * (T[c] * T[c]);
        const label rz = reflecting_.empty() ? -1 : reflecting_[c];
        double rho = 0;
        if (rz > -1 && (p.transmissiveId == -1 || p.transmissiveId != rz)) {
            if (p.I > 0.01 * p.I0 && ds > 0) {
                const V3 pDir{dsv.x / ds, dsv.y / ds, dsv.z / ds};
                const V3 pos = v3(lagrangian::position(view_, p.s));
                if (p.s.face < 0)
                    throw std::runtime_error(
                        "laserDTRM: a ray ended inside a reflecting cell (cell-tetrahedron interpolation of the "
                        "interface normal is not supported)");
                V3 nHat = faceInterpolateNHat(cell1, p.s.face, pos);
                const double mn = mag(nHat) + 3.0e-8;  // ROOTSMALL
                nHat = {nHat.x / mn, nHat.y / mn, nHat.z / mn};
                const V3 mDir{-pDir.x, -pDir.y, -pDir.z};
                const double cosTheta = dot(mDir, nHat);
                if (cosTheta > kSmall) {
                    const Reflection& model = reflections_[static_cast<std::size_t>(rz)];
                    V3 newDir{};
                    if (model.type != "noReflection") newDir = pDir + (2.0 * dot(mDir, nHat)) * nHat;
                    rho = std::min(std::max(model.rho(cosTheta), 0.0), 0.98);
                    const double delaM = std::cbrt(double(geometry_.cellVolumes[c]));
                    const V3 back{(pDir.x * 0.1) * delaM, (pDir.y * 0.1) * delaM, (pDir.z * 0.1) * delaM};
                    const V3 insertP = pos - back;
                    const V3 target{insertP.x + newDir.x * maxTrackLength_, insertP.y + newDir.y * maxTrackLength_,
                                    insertP.z + newDir.z * maxTrackLength_};
                    seed(insertP, target, p.I * rho, p.dA, work);
                    work.back().transmissiveId = -1;
                }
            }
            p.transmissiveId = rz;
        }
        const double Itran = p.I * (1.0 - rho);
        const double I1 = (Itran + ds * (e[c] * sigmaSB_ * T4 / kPi + E[c])) / (1 + ds * a[c]);
        Q[c] += (Itran - std::max(I1, 0.0)) * p.dA;
        p.I = I1;
        if (p.I <= 0.01 * p.I0) {
            p.s.stepFraction = 1;
            break;
        }
    } while (keep && p.s.stepFraction < 1);
    return keep;
}

void LaserDTRM::calculate(bool /*finalIter*/) {
    const std::size_t n = static_cast<std::size_t>(mesh_.nCells);
    std::vector<double> a, e, E;
    absorption(a, e, E);
    const std::vector<scalar> Th = thermo_.T().internal().toHost();
    std::vector<double> T(Th.begin(), Th.end());
    std::vector<double> Q(n, 0.0);
    if (!reflections_.empty()) findReflectingCells();
    log_ << "Move particles..." << rays_.size() << "\n";
    for (Ray& p : rays_) p.s.stepFraction = 0;
    // Reflected rays join the end of the list and move in the same pass.
    std::vector<Ray> work;
    work.swap(rays_);
    std::vector<Ray> kept;
    for (std::size_t i = 0; i < work.size(); ++i) {
        Ray p = work[i];
        if (moveRay(p, a, e, E, T, Q, work)) kept.push_back(p);
    }
    rays_.swap(kept);
    std::vector<scalar> q(n);
    for (std::size_t c = 0; c < n; ++c) q[c] = static_cast<scalar>(Q[c] / double(geometry_.cellVolumes[c]));
    Q_->internal().assign(q);
    initialise(ctx_.registry().time());
}

void LaserDTRM::writeFiles(const std::string& timeDir, int prec) const {
    const std::string time = timeDir.substr(timeDir.find_last_of('/') + 1);
    const std::string cloud = "DTRMCloud";
    const std::string loc = time + "/lagrangian/" + cloud;
    const std::string out = timeDir + "/lagrangian/" + cloud;
    if (rays_.empty()) return;
    std::filesystem::create_directories(out);
    std::vector<std::string> pos, co, oid, opid;
    for (const Ray& p : rays_) {
        const Vec3 x = lagrangian::position(view_, p.s);
        pos.push_back("(" + lagrangian::cloudNumber(double(x.x), prec) + " " +
                      lagrangian::cloudNumber(double(x.y), prec) + " " + lagrangian::cloudNumber(double(x.z), prec) +
                      ") " + std::to_string(p.s.cell));
        co.push_back("(" + lagrangian::cloudNumber(double(p.s.y.a), prec) + " " +
                     lagrangian::cloudNumber(double(p.s.y.b), prec) + " " +
                     lagrangian::cloudNumber(double(p.s.y.c), prec) + " " +
                     lagrangian::cloudNumber(double(p.s.y.d), prec) + ") " + std::to_string(p.s.cell) + " " +
                     std::to_string(p.s.tetFace) + " " + std::to_string(p.s.tetPt));
        oid.push_back(std::to_string(p.origId));
        opid.push_back("0");
    }
    lagrangian::writeCloudList(out + "/positions", cloud, loc, "positions", pos);
    lagrangian::writeCloudList(out + "/coordinates", cloud, loc, "coordinates", co);
    lagrangian::writeCloudList(out + "/origId", "labelField", loc, "origId", oid);
    lagrangian::writeCloudList(out + "/origProcId", "labelField", loc, "origProcId", opid);
    lagrangian::writeCloudProperties(timeDir, cloud, nextOrigId_);
}

}  // namespace

std::unique_ptr<Radiation> makeLaserDTRM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes,
                                         thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict,
                                         long long solverFreq) {
    return std::make_unique<LaserDTRM>(ctx, c, schemes, thermo, log, dict, solverFreq);
}

}  // namespace vela::solvers
