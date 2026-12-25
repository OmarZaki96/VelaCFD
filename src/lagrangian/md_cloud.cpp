// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Molecular dynamics cloud (see md_cloud.hpp). Vector and tensor arithmetic
// follows OpenFOAM's operation order component by component, and the pairs
// are visited in OpenFOAM's order where it is known, so that the summation
// order of the forces stays close to OpenFOAM's.
#include "vela/lagrangian/md_cloud.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::lagrangian {

namespace {

// OpenFOAM v1912 constants.
constexpr double kBoltzmann = 1.38065e-23;
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2 * kPi;
constexpr double kSmall = 1e-15;
constexpr double kVSmall = 1e-300;
constexpr double kVGreat = 1e300;
constexpr double kRootVSmall = 1e-150;
// dampedCoulomb/coulomb: 1/(4 pi epsilon0) with their own epsilon0.
const double kOneOverFourPiEps0 = 1.0 / (4.0 * kPi * 8.854187817e-12);

using V = MdVec;
using T = MdTensor;

V operator+(const V& a, const V& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V operator-(const V& a, const V& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V operator-(const V& a) { return {-a.x, -a.y, -a.z}; }
V operator*(double s, const V& a) { return {s * a.x, s * a.y, s * a.z}; }
V operator*(const V& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
V operator/(const V& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
V& operator+=(V& a, const V& b) { return a = a + b; }
V& operator-=(V& a, const V& b) { return a = a - b; }
double dot(const V& a, const V& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
double magSqr(const V& a) { return a.x * a.x + a.y * a.y + a.z * a.z; }
double mag(const V& a) { return std::sqrt(magSqr(a)); }
V cross(const V& a, const V& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
V normalised(const V& a) {
    const double s = mag(a);
    return s < kRootVSmall ? V{} : a / s;
}
V toMd(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
Vec3 toVec3(const V& v) { return Vec3{static_cast<scalar>(v.x), static_cast<scalar>(v.y), static_cast<scalar>(v.z)}; }

// tensor & vector
V dotTV(const T& t, const V& v) {
    return {t.xx * v.x + t.xy * v.y + t.xz * v.z, t.yx * v.x + t.yy * v.y + t.yz * v.z,
            t.zx * v.x + t.zy * v.y + t.zz * v.z};
}
// vector & tensor
V dotVT(const V& v, const T& t) {
    return {v.x * t.xx + v.y * t.yx + v.z * t.zx, v.x * t.xy + v.y * t.yy + v.z * t.zy,
            v.x * t.xz + v.y * t.yz + v.z * t.zz};
}
// tensor & tensor
T dotTT(const T& a, const T& b) {
    return {a.xx * b.xx + a.xy * b.yx + a.xz * b.zx, a.xx * b.xy + a.xy * b.yy + a.xz * b.zy,
            a.xx * b.xz + a.xy * b.yz + a.xz * b.zz, a.yx * b.xx + a.yy * b.yx + a.yz * b.zx,
            a.yx * b.xy + a.yy * b.yy + a.yz * b.zy, a.yx * b.xz + a.yy * b.yz + a.yz * b.zz,
            a.zx * b.xx + a.zy * b.yx + a.zz * b.zx, a.zx * b.xy + a.zy * b.yy + a.zz * b.zy,
            a.zx * b.xz + a.zy * b.yz + a.zz * b.zz};
}
T transpose(const T& t) { return {t.xx, t.yx, t.zx, t.xy, t.yy, t.zy, t.xz, t.yz, t.zz}; }
T outer(const V& a, const V& b) {
    return {a.x * b.x, a.x * b.y, a.x * b.z, a.y * b.x, a.y * b.y, a.y * b.z, a.z * b.x, a.z * b.y, a.z * b.z};
}
T operator*(const T& t, double s) {
    return {t.xx * s, t.xy * s, t.xz * s, t.yx * s, t.yy * s, t.yz * s, t.zx * s, t.zy * s, t.zz * s};
}
T operator/(const T& t, double s) {
    return {t.xx / s, t.xy / s, t.xz / s, t.yx / s, t.yy / s, t.yz / s, t.zx / s, t.zy / s, t.zz / s};
}
T operator+(const T& a, const T& b) {
    return {a.xx + b.xx, a.xy + b.xy, a.xz + b.xz, a.yx + b.yx, a.yy + b.yy,
            a.yz + b.yz, a.zx + b.zx, a.zy + b.zy, a.zz + b.zz};
}
T identity() { return {1, 0, 0, 0, 1, 0, 0, 0, 1}; }
// Foam::rotationTensor(n1, n2): rotates unit vector n1 onto n2.
T rotationTensor(const V& n1, const V& n2) {
    const double s = dot(n1, n2);
    const V n3 = cross(n1, n2);
    const double magSqrN3 = magSqr(n3);
    if (magSqrN3 > kSmall) {
        // s*I + (1 - s)*sqr(n3)/magSqrN3 + (n2*n1 - n1*n2)
        T sI;
        sI.xx = sI.yy = sI.zz = s;
        const T q = outer(n3, n3);
        const double c = 1 - s;
        const T b =
            T{c * q.xx, c * q.xy, c * q.xz, c * q.yx, c * q.yy, c * q.yz, c * q.zx, c * q.zy, c * q.zz} / magSqrN3;
        const T a = outer(n2, n1), d = outer(n1, n2);
        const T e{a.xx - d.xx, a.xy - d.xy, a.xz - d.xz, a.yx - d.yx, a.yy - d.yy,
                  a.yz - d.yz, a.zx - d.zx, a.zy - d.zy, a.zz - d.zz};
        return (sI + b) + e;
    }
    if (s < 0) return identity() + outer(2 * n1, n2);
    return identity();
}

// Eigenvalues of a real tensor in ascending order (Foam::eigenValues; the
// roots of the characteristic cubic, all real for the symmetric inertia
// tensors used here).
V eigenValues(const T& t) {
    const double b = -t.xx - t.yy - t.zz;
    const double c = t.xx * t.yy + t.xx * t.zz + t.yy * t.zz - t.xy * t.yx - t.yz * t.zy - t.zx * t.xz;
    const double d = -t.xx * t.yy * t.zz - t.xy * t.yz * t.zx - t.xz * t.zy * t.yx + t.xx * t.yz * t.zy +
                     t.yy * t.zx * t.xz + t.zz * t.xy * t.yx;
    // Trigonometric solution of x^3 + b x^2 + c x + d = 0 (three real roots).
    const double p = (3 * c - b * b) / 9, q = (9 * b * c - 27 * d - 2 * b * b * b) / 54;
    double r[3];
    if (p > -kVSmall) {
        r[0] = r[1] = r[2] = -b / 3;
    } else {
        const double sp = std::sqrt(-p);
        double arg = q / (sp * sp * sp);
        arg = std::max(-1.0, std::min(1.0, arg));
        const double th = std::acos(arg);
        for (int k = 0; k < 3; ++k) r[k] = 2 * sp * std::cos((th + 2 * kPi * k) / 3) - b / 3;
    }
    V l{r[0], r[1], r[2]};
    if (l.x > l.y) std::swap(l.x, l.y);
    if (l.y > l.z) std::swap(l.y, l.z);
    if (l.x > l.y) std::swap(l.x, l.y);
    return l;
}

// Foam::eigenVector(T, lambda, direction1, direction2).
V eigenVector(const T& t, double lambda, const V& d1, const V& d2) {
    T A = t;
    A.xx -= lambda;
    A.yy -= lambda;
    A.zz -= lambda;
    double sd0 = A.yy * A.zz - A.yz * A.zy, sd1 = A.zz * A.xx - A.zx * A.xz, sd2 = A.xx * A.yy - A.xy * A.yx;
    double m0 = std::fabs(sd0), m1 = std::fabs(sd1), m2 = std::fabs(sd2);
    if (m0 >= m1 && m0 >= m2 && m0 > kSmall) {
        const V ev{1, (A.yz * A.zx - A.zz * A.yx) / sd0, (A.zy * A.yx - A.yy * A.zx) / sd0};
        return ev / mag(ev);
    } else if (m1 >= m2 && m1 > kSmall) {
        const V ev{(A.xz * A.zy - A.zz * A.xy) / sd1, 1, (A.zx * A.xy - A.xx * A.zy) / sd1};
        return ev / mag(ev);
    } else if (m2 > kSmall) {
        const V ev{(A.xy * A.yz - A.yy * A.xz) / sd2, (A.yx * A.xz - A.xx * A.yz) / sd2, 1};
        return ev / mag(ev);
    }
    sd0 = A.yy * d1.z - A.yz * d1.y;
    sd1 = A.zz * d1.x - A.zx * d1.z;
    sd2 = A.xx * d1.y - A.xy * d1.x;
    m0 = std::fabs(sd0);
    m1 = std::fabs(sd1);
    m2 = std::fabs(sd2);
    if (m0 >= m1 && m0 >= m2 && m0 > kSmall) {
        const V ev{1, (A.yz * d1.x - d1.z * A.yx) / sd0, (d1.y * A.yx - A.yy * d1.x) / sd0};
        return ev / mag(ev);
    } else if (m1 >= m2 && m1 > kSmall) {
        const V ev{(d1.z * A.zy - A.zz * d1.y) / sd1, 1, (A.zx * d1.y - d1.x * A.zy) / sd1};
        return ev / mag(ev);
    } else if (m2 > kSmall) {
        const V ev{(A.xy * d1.z - d1.y * A.xz) / sd2, (d1.x * A.xz - A.xx * d1.z) / sd2, 1};
        return ev / mag(ev);
    }
    return cross(d1, d2);
}

// Foam::eigenVectors(T): rows are the eigenvectors of the ascending
// eigenvalues.
T eigenVectors(const T& t) {
    const V l = eigenValues(t);
    V Ux{1, 0, 0}, Uy{0, 1, 0}, Uz{0, 0, 1};
    Ux = eigenVector(t, l.x, Uy, Uz);
    Uy = eigenVector(t, l.y, Uz, Ux);
    Uz = eigenVector(t, l.z, Ux, Uy);
    return {Ux.x, Ux.y, Ux.z, Uy.x, Uy.y, Uy.z, Uz.x, Uz.y, Uz.z};
}

T inertiaTensor(const std::vector<V>& p, const std::vector<double>& m) {
    T I;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const V& q = p[i];
        const T c{q.y * q.y + q.z * q.z, -q.x * q.y, -q.x * q.z, -q.y * q.x,
                  q.x * q.x + q.z * q.z, -q.y * q.z, -q.z * q.x, -q.z * q.y,
                  q.x * q.x + q.y * q.y};
        I = I + c * m[i];
    }
    // OpenFOAM forms siteMasses[i]*tensor(...): scalar times each component.
    return I;
}

T rotationX(double phi) { return {1, 0, 0, 0, std::cos(phi), -std::sin(phi), 0, std::sin(phi), std::cos(phi)}; }
T rotationY(double phi) { return {std::cos(phi), 0, std::sin(phi), 0, 1, 0, -std::sin(phi), 0, std::cos(phi)}; }
T rotationZ(double phi) { return {std::cos(phi), -std::sin(phi), 0, std::sin(phi), std::cos(phi), 0, 0, 0, 1}; }

// The rotation tensor of the Euler angles (phi, theta, psi) used by
// mdInitialise.
T eulerTensor(double phi, double theta, double psi) {
    return {std::cos(psi) * std::cos(phi) - std::cos(theta) * std::sin(phi) * std::sin(psi),
            std::cos(psi) * std::sin(phi) + std::cos(theta) * std::cos(phi) * std::sin(psi),
            std::sin(psi) * std::sin(theta),
            -std::sin(psi) * std::cos(phi) - std::cos(theta) * std::sin(phi) * std::cos(psi),
            -std::sin(psi) * std::sin(phi) + std::cos(theta) * std::cos(phi) * std::cos(psi),
            std::cos(psi) * std::sin(theta),
            std::sin(theta) * std::sin(phi),
            -std::sin(theta) * std::cos(phi),
            std::cos(theta)};
}

V readVec(const io::Dictionary& d, const std::string& key) {
    const Vec3 v = d.get<Vec3>(key);
    return toMd(v);
}

std::vector<std::string> readWords(const io::Dictionary& d, const std::string& key) {
    return d.get<std::vector<std::string>>(key);
}

std::vector<V> readVecList(const io::Dictionary& d, const std::string& key) {
    std::vector<V> out;
    for (const Vec3& v : d.get<std::vector<Vec3>>(key)) out.push_back(toMd(v));
    return out;
}

std::string listOfWords(const std::vector<std::string>& w) {
    std::string s = std::to_string(w.size()) + "(";
    for (std::size_t i = 0; i < w.size(); ++i) s += (i ? " " : "") + w[i];
    return s + ")";
}

io::Dictionary readCaseDict(const io::Case& c, const std::string& rel) {
    const std::string file = c.dir() + "/" + rel;
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = c.dir();
    return io::readDictionary(file, po);
}

}  // namespace

// ------------------------------------------------------------ potentials

MdPairPotential::MdPairPotential(const std::string& n, const io::Dictionary& d) : name(n) {
    type = d.get<std::string>("pairPotential");
    rCut = d.get<double>("rCut");
    rCutSqr = rCut * rCut;
    rMin = d.get<double>("rMin");
    dr = d.get<double>("dr");
    writeTablesFlag = d.get<bool>("writeTables");
    auto coeffs = [&](const char* key) { return d.subDict(type + "Coeffs").get<double>(key); };
    if (type == "lennardJones") {
        c_[0] = coeffs("sigma");
        c_[1] = coeffs("epsilon");
    } else if (type == "dampedCoulomb") {
        c_[0] = coeffs("alpha");
    } else if (type == "coulomb" || type == "noInteraction") {
    } else if (type == "maitlandSmith") {
        c_[0] = coeffs("m");
        c_[1] = coeffs("gamma");
        c_[2] = coeffs("rm");
        c_[3] = coeffs("epsilon");
    } else if (type == "exponentialRepulsion") {
        c_[0] = coeffs("rm");
        c_[1] = coeffs("epsilon");
    } else if (type == "azizChen") {
        const char* keys[] = {"epsilon", "rm", "A", "alpha", "C6", "C8", "C10", "D", "gamma"};
        for (int k = 0; k < 9; ++k) c_[k] = coeffs(keys[k]);
    } else {
        io::refuse("pairPotential",
                   "pair potential " + n + ": pairPotential " + type +
                       " (lennardJones, dampedCoulomb, coulomb, maitlandSmith, azizChen, exponentialRepulsion, "
                       "noInteraction)");
    }
    esf_ = d.get<std::string>("energyScalingFunction");
    if (esf_ == "sigmoid") {
        const io::Dictionary& e = d.subDict("sigmoidCoeffs");
        esfCoeffs_[0] = e.get<double>("shift");
        esfCoeffs_[1] = e.get<double>("scale");
    } else if (esf_ == "doubleSigmoid") {
        const io::Dictionary& e = d.subDict("doubleSigmoidCoeffs");
        esfCoeffs_[0] = e.get<double>("shift1");
        esfCoeffs_[1] = e.get<double>("scale1");
        esfCoeffs_[2] = e.get<double>("shift2");
        esfCoeffs_[3] = e.get<double>("scale2");
    } else if (esf_ != "noScaling" && esf_ != "shifted" && esf_ != "shiftedForce") {
        io::refuse("energyScalingFunction", "pair potential " + n + ": energyScalingFunction " + esf_ +
                                                " (noScaling, shifted, shiftedForce, sigmoid, doubleSigmoid)");
    }
    if (esf_ == "shifted" || esf_ == "shiftedForce") eAtRCut_ = unscaledEnergy(rCut);
    if (esf_ == "shiftedForce") deDrAtRCut_ = energyDerivative(rCut, false);
    // pairPotential::setLookupTables
    const label N = static_cast<label>((rCut - rMin) / dr) + 1;
    forceLookup_.resize(static_cast<std::size_t>(N));
    energyLookup_.resize(static_cast<std::size_t>(N));
    for (label k = 0; k < N; ++k) {
        energyLookup_[static_cast<std::size_t>(k)] = scaledEnergy(k * dr + rMin);
        forceLookup_[static_cast<std::size_t>(k)] = -energyDerivative((k * dr + rMin), true);
    }
}

double MdPairPotential::unscaledEnergy(double r) const {
    if (type == "lennardJones") {
        const double ir2 = (c_[0] / r) * (c_[0] / r);
        const double ir6 = ir2 * ir2 * ir2;
        return 4.0 * c_[1] * (ir6 * (ir6 - 1.0));
    }
    if (type == "dampedCoulomb") return kOneOverFourPiEps0 * std::erfc(c_[0] * r) / r;
    if (type == "coulomb") return kOneOverFourPiEps0 / r;
    if (type == "maitlandSmith") {
        const double m = c_[0], gamma = c_[1], rm = c_[2], eps = c_[3];
        const double nr = (m + gamma * (r / rm - 1.0));
        return eps * ((6.0 / (nr - 6.0)) * std::pow(r / rm, -nr) - (nr / (nr - 6.0)) * std::pow(r / rm, -6));
    }
    if (type == "exponentialRepulsion") return c_[1] * std::exp(-r / c_[0]);
    if (type == "azizChen") {
        const double eps = c_[0], rm = c_[1], A = c_[2], alpha = c_[3], C6 = c_[4], C8 = c_[5], C10 = c_[6], D = c_[7],
                     gamma = c_[8];
        const double x = r / rm;
        double F = 1.0;
        if (x < D) F = std::exp(-std::pow(((D / x) - 1.0), 2));
        return eps * (A * std::pow(x, gamma) * std::exp(-alpha * x) -
                      ((C6 / std::pow(x, 6)) + (C8 / std::pow(x, 8)) + (C10 / std::pow(x, 10))) * F);
    }
    return 0.0;
}

void MdPairPotential::scaleEnergy(double& e, double r) const {
    if (esf_ == "shifted") {
        e -= eAtRCut_;
    } else if (esf_ == "shiftedForce") {
        e -= (eAtRCut_ + deDrAtRCut_ * (r - rCut));
    } else if (esf_ == "sigmoid") {
        e *= 1.0 / (1.0 + std::exp(esfCoeffs_[1] * (r - esfCoeffs_[0])));
    } else if (esf_ == "doubleSigmoid") {
        e *= 1.0 / (1.0 + std::exp(esfCoeffs_[1] * (r - esfCoeffs_[0]))) *
             (1.0 / (1.0 + std::exp(esfCoeffs_[3] * (r - esfCoeffs_[2]))));
    }
}

double MdPairPotential::scaledEnergy(double r) const {
    double e = unscaledEnergy(r);
    scaleEnergy(e, r);
    return e;
}

double MdPairPotential::energyDerivative(double r, bool scaled) const {
    // Quadratic through the energies at r - dr, r, r + dr.
    const double ra = r - dr, rf = r, rb = r + dr;
    const double Ea = scaled ? scaledEnergy(ra) : unscaledEnergy(ra);
    const double Ef = scaled ? scaledEnergy(rf) : unscaledEnergy(rf);
    const double Eb = scaled ? scaledEnergy(rb) : unscaledEnergy(rb);
    const double denominator = (ra - rf) * (ra - rb) * (rf - rb);
    const double a1 = (rb * rb * (Ea - Ef) + ra * ra * (Ef - Eb) + rf * rf * (Eb - Ea)) / denominator;
    const double a2 = (rb * (Ef - Ea) + rf * (Ea - Eb) + ra * (Eb - Ef)) / denominator;
    return a1 + 2.0 * a2 * r;
}

double MdPairPotential::force(double r) const {
    const double k_rIJ = (r - rMin) / dr;
    const auto k = static_cast<label>(k_rIJ);
    if (k < 0) throw std::runtime_error("r less than rMin in pair potential " + name);
    const auto ku = static_cast<std::size_t>(k);
    if (ku + 1 >= forceLookup_.size()) return forceLookup_.back();
    return (k_rIJ - k) * forceLookup_[ku + 1] + (k + 1 - k_rIJ) * forceLookup_[ku];
}

double MdPairPotential::energy(double r) const {
    const double k_rIJ = (r - rMin) / dr;
    const auto k = static_cast<label>(k_rIJ);
    if (k < 0) throw std::runtime_error("r less than rMin in pair potential " + name);
    const auto ku = static_cast<std::size_t>(k);
    if (ku + 1 >= energyLookup_.size()) return energyLookup_.back();
    return (k_rIJ - k) * energyLookup_[ku + 1] + (k + 1 - k_rIJ) * energyLookup_[ku];
}

void MdPairPotential::writeTables(const std::string& path, int precision) const {
    std::ofstream os(path);
    for (std::size_t k = 0; k < energyLookup_.size(); ++k)
        os << cloudNumber(rMin + double(k) * dr, precision) << ' ' << cloudNumber(energyLookup_[k], precision) << ' '
           << cloudNumber(forceLookup_[k], precision) << '\n';
}

MdVec MdTether::force(const MdVec& r) const {
    if (type == "harmonicSpring") return -springConstant * r;
    if (type == "restrainedHarmonicSpring") {
        const double magR = mag(r);
        if (magR < rR) return -springConstant * r;
        return -springConstant * rR * r / magR;
    }
    // pitchForkRing
    const double p = std::sqrt(r.x * r.x + r.y * r.y);
    const double pMinusR = (p - rOrbit);
    return {(mu - pMinusR * pMinusR) * pMinusR * r.x / (p + kVSmall),
            (mu - pMinusR * pMinusR) * pMinusR * r.y / (p + kVSmall), -alpha * r.z};
}

double MdTether::energy(const MdVec& r) const {
    if (type == "harmonicSpring") return 0.5 * springConstant * magSqr(r);
    if (type == "restrainedHarmonicSpring") {
        const double magR = mag(r);
        if (magR < rR) return 0.5 * springConstant * magSqr(r);
        return 0.5 * springConstant * rR * rR + springConstant * rR * (magR - rR);
    }
    const double p = std::sqrt(r.x * r.x + r.y * r.y);
    const double pMinusRSqr = (p - rOrbit) * (p - rOrbit);
    return -0.5 * mu * pMinusRSqr + 0.25 * pMinusRSqr * pMinusRSqr + 0.5 * alpha * r.z * r.z;
}

void MdPotential::setSiteIdList(const io::Dictionary& moleculeProperties) {
    std::vector<std::string> sites, pairSites;
    for (const std::string& id : idList) {
        const io::Dictionary* mol = moleculeProperties.findDict(id);
        if (!mol) throw std::runtime_error("constant/moleculeProperties: " + id + " molecule subDict not found");
        const auto names = readWords(*mol, "siteIds");
        for (const auto& s : names)
            if (std::find(sites.begin(), sites.end(), s) == sites.end()) sites.push_back(s);
        for (const auto& s : readWords(*mol, "pairPotentialSiteIds")) {
            if (std::find(names.begin(), names.end(), s) == names.end())
                throw std::runtime_error("constant/moleculeProperties: " + s +
                                         " in pairPotentialSiteIds is not in siteIds of " + id);
            if (std::find(pairSites.begin(), pairSites.end(), s) == pairSites.end()) pairSites.push_back(s);
        }
    }
    nPairPotIds = static_cast<label>(pairSites.size());
    for (const auto& s : sites)
        if (std::find(pairSites.begin(), pairSites.end(), s) == pairSites.end()) pairSites.push_back(s);
    siteIdList = pairSites;
}

MdPotential::MdPotential(const io::Case& c, std::ostream& log) {
    log << "Reading potential dictionary:\n";
    const io::Dictionary idDict = readCaseDict(c, "constant/idList");
    idList = readWords(idDict, "idList");
    setSiteIdList(readCaseDict(c, "constant/moleculeProperties"));
    const std::vector<std::string> pairSiteIds(siteIdList.begin(), siteIdList.begin() + nPairPotIds);
    log << "Unique site ids found: " << listOfWords(siteIdList) << "\n";
    log << "Site Ids requiring a pair potential: " << listOfWords(pairSiteIds) << "\n";
    if (idDict.found("tetherSiteIdList")) tetherSiteIdList = readWords(idDict, "tetherSiteIdList");

    static thread_local io::Dictionary potentialDict;
    potentialDict = readCaseDict(c, "system/potentialDict");
    io::notices().watch(potentialDict, "system/potentialDict", {});
    potentialEnergyLimit = potentialDict.get<double>("potentialEnergyLimit");
    if (potentialDict.found("removalOrder")) {
        for (const auto& w : readWords(potentialDict, "removalOrder")) {
            const auto it = std::find(idList.begin(), idList.end(), w);
            if (it == idList.end())
                throw std::runtime_error("system/potentialDict: removalOrder entry " + w + " not found in idList");
            removalOrder.push_back(static_cast<label>(it - idList.begin()));
        }
    }
    const io::Dictionary* pairDict = potentialDict.findDict("pair");
    if (!pairDict) throw std::runtime_error("system/potentialDict: pair potential specification subDict not found");
    log << "\nBuilding pair potentials.\n";
    const int prec = c.control().writePrecision;
    const label n = nPairPotIds;
    pairs_.reserve(static_cast<std::size_t>(n * (n + 1) / 2));
    std::vector<MdPairPotential> built;
    std::vector<label> slot(static_cast<std::size_t>(n * (n + 1) / 2), -1);
    for (label a = 0; a < n; ++a) {
        const std::string& idA = siteIdList[static_cast<std::size_t>(a)];
        for (label b = a; b < n; ++b) {
            const std::string& idB = siteIdList[static_cast<std::size_t>(b)];
            std::string ppName;
            if (pairDict->found(idA + "-" + idB)) {
                ppName = idA + "-" + idB;
            } else if (a != b && pairDict->found(idB + "-" + idA)) {
                ppName = idB + "-" + idA;
            } else {
                throw std::runtime_error("system/potentialDict: pair potential specification subDict " + idA + "-" +
                                         idB + " not found");
            }
            if (a != b && pairDict->found(idA + "-" + idB) && pairDict->found(idB + "-" + idA))
                throw std::runtime_error("system/potentialDict: pair potential " + idA + "-" + idB + " and " + idB +
                                         "-" + idA + " both defined");
            const io::Dictionary& pd = pairDict->subDict(ppName);
            log << "\nSelecting intermolecular pair potential " << pd.get<std::string>("pairPotential") << " for "
                << ppName << " interaction.\n";
            log << "Selecting energy scaling function " << pd.get<std::string>("energyScalingFunction") << " for "
                << ppName << " potential energy.\n";
            built.emplace_back(ppName, pd);
            slot[static_cast<std::size_t>(pairIndex(a, b))] = static_cast<label>(built.size() - 1);
            rCutMax = std::max(rCutMax, built.back().rCut);
            if (built.back().writeTablesFlag) {
                log << "Writing energy and force tables to file for potential " << ppName << "\n";
                built.back().writeTables(c.dir() + "/" + ppName, prec);
            }
        }
    }
    for (const label s : slot) pairs_.push_back(built[static_cast<std::size_t>(s)]);
    const io::Dictionary* es = pairDict->findDict("electrostatic");
    if (!es)
        throw std::runtime_error("system/potentialDict: pair potential specification subDict electrostatic not found");
    log << "\nSelecting intermolecular pair potential " << es->get<std::string>("pairPotential")
        << " for electrostatic interaction.\n";
    log << "Selecting energy scaling function " << es->get<std::string>("energyScalingFunction")
        << " for electrostatic potential energy.\n";
    electrostatic_ = std::make_unique<MdPairPotential>("electrostatic", *es);
    rCutMax = std::max(rCutMax, electrostatic_->rCut);
    if (electrostatic_->writeTablesFlag) {
        log << "Writing energy and force tables to file for potential electrostatic\n";
        electrostatic_->writeTables(c.dir() + "/electrostatic", prec);
    }
    rCutMaxSqr = rCutMax * rCutMax;

    tetherIdMap_.assign(siteIdList.size(), -1);
    // Without tethered sites OpenFOAM does not read the tether potentials.
    if (tetherSiteIdList.empty())
        for (const io::Entry* e : potentialDict.entries())
            if (e->keyword() == "tether") markEntryTreeUsed(*e);
    if (!tetherSiteIdList.empty()) {
        const io::Dictionary* td = potentialDict.findDict("tether");
        if (!td) throw std::runtime_error("system/potentialDict: tether potential specification subDict not found");
        for (const std::string& t : tetherSiteIdList) {
            const auto it = std::find(siteIdList.begin(), siteIdList.end(), t);
            if (it == siteIdList.end()) throw std::runtime_error("tether site id " + t + " not found in siteIdList");
            const io::Dictionary* d = td->findDict(t);
            if (!d) throw std::runtime_error("system/potentialDict: tether potential " + t + " not found");
            MdTether tp;
            tp.type = d->get<std::string>("tetherPotential");
            const io::Dictionary& cd = d->subDict(tp.type + "Coeffs");
            if (tp.type == "harmonicSpring") {
                tp.springConstant = cd.get<double>("springConstant");
            } else if (tp.type == "restrainedHarmonicSpring") {
                tp.springConstant = cd.get<double>("springConstant");
                tp.rR = cd.get<double>("rR");
            } else if (tp.type == "pitchForkRing") {
                tp.mu = cd.get<double>("mu");
                tp.alpha = cd.get<double>("alpha");
                tp.rOrbit = cd.get<double>("rOrbit");
            } else {
                io::refuse("tetherPotential", "tether " + t + ": tetherPotential " + tp.type +
                                                  " (harmonicSpring, restrainedHarmonicSpring, pitchForkRing)");
            }
            log << "Selecting tether potential " << tp.type << " for " << t << "\n";
            tetherIdMap_[static_cast<std::size_t>(it - siteIdList.begin())] = static_cast<label>(tethers_.size());
            tethers_.push_back(tp);
        }
    }
    gravity = {};
    if (const io::Dictionary* ext = potentialDict.findDict("external"))
        if (ext->found("gravity")) gravity = readVec(*ext, "gravity");
}

MdPotential::MdPotential(const io::Case& c, const io::Dictionary& mdInitialiseDict) {
    const io::Dictionary props = readCaseDict(c, "constant/moleculeProperties");
    for (const io::Entry* e : mdInitialiseDict.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& zone = e->dict();
        const auto latticeIds = readWords(zone, "latticeIds");
        for (const auto& id : latticeIds) {
            if (!props.findDict(id))
                throw std::runtime_error("system/mdInitialiseDict: molecule type " + id +
                                         " not found in constant/moleculeProperties");
            if (std::find(idList.begin(), idList.end(), id) == idList.end()) idList.push_back(id);
        }
        for (const auto& t : readWords(zone, "tetherSiteIds")) {
            bool found = false;
            for (const auto& id : latticeIds) {
                const auto s = readWords(props.subDict(id), "siteIds");
                if (std::find(s.begin(), s.end(), t) != s.end()) {
                    found = true;
                    break;
                }
            }
            if (!found)
                throw std::runtime_error("system/mdInitialiseDict: tether site id " + t +
                                         " not found in the siteIds of the zone's latticeIds");
            tetherSiteIdList.push_back(t);
        }
    }
    setSiteIdList(props);
}

void MdPotential::writeIdList(const std::string& caseDir) const {
    std::ofstream os(caseDir + "/constant/idList");
    writeFoamHeader(os, "dictionary", "constant", "idList");
    auto list = [](const std::vector<std::string>& w) {
        std::string s = std::to_string(w.size()) + " (";
        for (const auto& x : w) s += " " + x;
        return s + " )";
    };
    os << "idList          " << list(idList) << ";\n\ntetherSiteIdList " << list(tetherSiteIdList)
       << ";\n\n\n// ************************************************************************* //\n";
}

label MdPotential::pairIndex(label a, label b) const {
    const label n = nPairPotIds;
    return a < b ? a * (2 * n - a - 1) / 2 + b : b * (2 * n - b - 1) / 2 + a;
}

const MdTether& MdPotential::tether(label id) const {
    const label i =
        id >= 0 && id < static_cast<label>(tetherIdMap_.size()) ? tetherIdMap_[static_cast<std::size_t>(id)] : -1;
    if (i < 0) throw std::runtime_error("Attempting to access an undefined tetherPotential");
    return tethers_[static_cast<std::size_t>(i)];
}

// ----------------------------------------------------------------- cloud

MdCloud::MdCloud(const io::Case& c, const TrackMesh& mesh, const MdPotential& pot,
                 const std::vector<io::Zone>& cellZones, const std::string& startTime, std::ostream& log,
                 bool initialise, std::vector<parallel::ProcessorPatch> procPatches)
    : case_(c),
      mesh_(mesh),
      view_(mesh.hostView()),
      pot_(pot),
      cellZones_(cellZones),
      log_(log),
      procPatches_(std::move(procPatches)) {
    const PolyMesh& pm = mesh_.mesh();
    for (const auto& p : pm.patches) {
        if (p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicSlip" ||
            (p.type == "processor" && !parallel::active()) || p.type == "processorCyclic")
            io::refuse("md " + p.type, "patch " + p.name + ": " + p.type +
                                           " patches are not supported yet by the molecular dynamics cloud "
                                           "(molecules and their interactions would cross it)");
        if (p.type == "wedge" || p.type == "symmetry" || p.type == "symmetryPlane")
            io::refuse("md " + p.type, "patch " + p.name + ": " + p.type +
                                           " patches are not supported yet by the molecular dynamics cloud");
    }
    // Translational cyclic patches: molecules cross to the neighbour patch,
    // and interact with the periodic images of the others (every
    // combination of -1, 0 or +1 times each distinct separation, as
    // globalIndexAndTransform's permutations).
    cyclicNbr_.assign(pm.patches.size(), -1);
    std::vector<V> seps;
    for (std::size_t i = 0; i < pm.patches.size(); ++i) {
        const auto& p = pm.patches[i];
        if (p.type != "cyclic") continue;
        label nbr = -1;
        for (std::size_t j = 0; j < pm.patches.size(); ++j)
            if (pm.patches[j].name == p.coupling.neighbourPatch) nbr = static_cast<label>(j);
        if (nbr < 0 || pm.patches[static_cast<std::size_t>(nbr)].size != p.size || p.size == 0)
            throw std::runtime_error("patch " + p.name + ": cyclic neighbour patch '" + p.coupling.neighbourPatch +
                                     "' not found or of another size");
        const auto& np = pm.patches[static_cast<std::size_t>(nbr)];
        bool identity = true;
        cyclicForwardTransform(pm, mesh_.geometry(), p, np, identity);
        if (!identity)
            io::refuse("md rotational cyclic", "patch " + p.name +
                                                   ": rotational cyclic patches are not supported by the molecular "
                                                   "dynamics cloud (only translational ones)");
        cyclicNbr_[i] = nbr;
        const auto& cf = mesh_.geometry().faceCentres;
        const V t = toMd(cf[static_cast<std::size_t>(np.start)]) - toMd(cf[static_cast<std::size_t>(p.start)]);
        bool known = false;
        for (const V& u : seps)
            if (mag(t - u) < 1e-4 * mag(t) || mag(t + u) < 1e-4 * mag(t)) known = true;
        if (!known && mag(t) > 0) seps.push_back(t);
    }
    if (!seps.empty()) {
        std::vector<int> k(seps.size(), -1);
        for (;;) {
            V t{};
            bool id = true;
            for (std::size_t j = 0; j < seps.size(); ++j) {
                t += double(k[j]) * seps[j];
                if (k[j] != 0) id = false;
            }
            if (!id) transforms_.push_back(t);
            std::size_t j = 0;
            while (j < k.size() && k[j] == 1) k[j++] = -1;
            if (j == k.size()) break;
            ++k[j];
        }
    }
    if (parallel::active() && !transforms_.empty())
        io::refuse("md parallel cyclic", "cyclic patches in a decomposed run are not supported yet by the molecular "
                                         "dynamics cloud (the periodic images would need the other processors' cells)");
    if (parallel::active()) rnd_.reset(static_cast<std::uint32_t>(parallel::myRank()));
    cellOccupancy_.resize(static_cast<std::size_t>(pm.nCells));
    if (initialise) {
        buildConstProps();
        return;
    }
    log_ << "Building InteractionLists with interaction distance " << cloudNumber(pot_.rCutMax, 6) << "\n";
    log_ << "    Building referred interaction lists\n";
    log_ << "    Building direct interaction lists\n";
    buildInteractionLists();
    readMolecules(case_.dataDir() + "/" + startTime);
    buildConstProps();
    for (Molecule& m : mols_) {
        const std::size_t n = constProps(m.id).nSites();
        m.sitePositions.assign(n, {});
        m.siteForces.assign(n, {});
        setSitePositions(m);
    }
    removeHighEnergyOverlaps();
    calculateForce();
}

void MdCloud::buildConstProps() {
    log_ << "\nReading moleculeProperties dictionary.\n";
    static thread_local io::Dictionary props;
    props = readCaseDict(case_, "constant/moleculeProperties");
    io::notices().watch(props, "constant/moleculeProperties", {});
    constProps_.clear();
    for (const std::string& id : pot_.idList) {
        const io::Dictionary& d = props.subDict(id);
        MdConstProps cp;
        const auto siteNames = readWords(d, "siteIds");
        const auto pairNames = readWords(d, "pairPotentialSiteIds");
        cp.siteReferencePositions = readVecList(d, "siteReferencePositions");
        cp.siteMasses = d.get<std::vector<double>>("siteMasses");
        cp.siteCharges = d.get<std::vector<double>>("siteCharges");
        if (siteNames.size() != cp.siteReferencePositions.size() || siteNames.size() != cp.siteCharges.size())
            throw std::runtime_error("constant/moleculeProperties: " + id +
                                     ": sizes of site id, charge and referencePositions are not the same");
        for (const auto& s : siteNames) {
            const auto it = std::find(pot_.siteIdList.begin(), pot_.siteIdList.end(), s);
            if (it == pot_.siteIdList.end()) throw std::runtime_error(s + " site not found");
            cp.siteIds.push_back(static_cast<label>(it - pot_.siteIdList.begin()));
            cp.pairPotentialSites.push_back(std::find(pairNames.begin(), pairNames.end(), s) != pairNames.end());
        }
        for (const double q : cp.siteCharges) cp.electrostaticSites.push_back(std::fabs(q) > kVSmall);
        auto& ref = cp.siteReferencePositions;
        cp.mass = 0;
        for (const double m : cp.siteMasses) cp.mass += m;
        auto centre = [&] {
            V com;
            for (std::size_t i = 0; i < ref.size(); ++i) com += ref[i] * cp.siteMasses[i];
            com = com / cp.mass;
            for (auto& r : ref) r -= com;
        };
        centre();
        auto linearTest = [&] {
            if (ref.size() == 2) return true;
            const V refDir = normalised(ref[1] - ref[0]);
            for (std::size_t i = 2; i < ref.size(); ++i) {
                const V dir = normalised(ref[i] - ref[i - 1]);
                if (std::fabs(dot(refDir, dir)) < 1 - kSmall) return false;
            }
            return true;
        };
        if (ref.size() == 1) {
            ref[0] = {};
            cp.momentOfInertia = {-1, -1, -1};
        } else if (linearTest()) {
            log_ << "\nLinear molecule.\n";
            const V dir = normalised(ref[1] - ref[0]);
            const T Q = rotationTensor(dir, {1, 0, 0});
            for (auto& r : ref) r = dotTV(Q, r);
            centre();
            double yy = 0, zz = 0;
            for (std::size_t i = 0; i < ref.size(); ++i) {
                const V& p = ref[i];
                yy += cp.siteMasses[i] * (p.x * p.x);
                zz += cp.siteMasses[i] * (p.x * p.x);
            }
            cp.momentOfInertia = {-1, yy, zz};
        } else {
            T I = inertiaTensor(ref, cp.siteMasses);
            const double l0 = eigenValues(I).x;
            if (l0 < kVSmall)
                throw std::runtime_error("constant/moleculeProperties: an eigenvalue of the inertia tensor of " + id +
                                         " is zero: not a valid 6DOF shape");
            I = I / l0;
            const T e = eigenVectors(I);
            // vector(1,0,0)*e.x() + ...: the rows of e.
            for (auto& r : ref) r = dotTV(e, r);
            centre();
            const T J = inertiaTensor(ref, cp.siteMasses);
            cp.momentOfInertia = {J.xx, J.yy, J.zz};
        }
        constProps_.push_back(std::move(cp));
    }
}

// ----------------------------------------------------------------- files

void MdCloud::readMolecules(const std::string& timeDir) {
    const std::string dir = timeDir + "/lagrangian/moleculeCloud";
    mols_.clear();
    nextOrigId_ = 0;
    // OpenFOAM 13 writes the barycentric coordinates as positions (class
    // IOPosition) and no coordinates file.
    std::string coordFile = dir + "/coordinates";
    if (!std::filesystem::exists(coordFile)) {
        if (!std::filesystem::exists(dir + "/positions")) return;
        if (!positionsAreBarycentric(dir + "/positions"))
            io::refuse("lagrangianPositions",
                       dir + ": a cloud in the pre-v1706 positions format (no coordinates file)");
        coordFile = dir + "/positions";
    }
    const auto tok = cloudListTokens(coordFile);
    const auto n = static_cast<std::size_t>(std::stoll(tok.at(0)));
    const auto co = readCloudNumbers(coordFile, n, 7);
    const auto Q = readCloudNumbers(dir + "/Q", n, 9);
    const auto v = readCloudNumbers(dir + "/v", n, 3);
    const auto a = readCloudNumbers(dir + "/a", n, 3);
    const auto pi = readCloudNumbers(dir + "/pi", n, 3);
    const auto tau = readCloudNumbers(dir + "/tau", n, 3);
    const auto sp = readCloudNumbers(dir + "/specialPosition", n, 3);
    const auto special = readCloudNumbers(dir + "/special", n, 1);
    const auto id = readCloudNumbers(dir + "/id", n, 1);
    std::vector<double> oid, opid;
    if (std::filesystem::exists(dir + "/origId")) oid = readCloudNumbers(dir + "/origId", n, 1);
    if (std::filesystem::exists(dir + "/origProcId")) opid = readCloudNumbers(dir + "/origProcId", n, 1);
    mols_.resize(n);
    auto vec = [](const std::vector<double>& x, std::size_t k) { return V{x[3 * k], x[3 * k + 1], x[3 * k + 2]}; };
    for (std::size_t k = 0; k < n; ++k) {
        Molecule& m = mols_[k];
        m.s.y = Bary{static_cast<scalar>(co[7 * k]), static_cast<scalar>(co[7 * k + 1]),
                     static_cast<scalar>(co[7 * k + 2]), static_cast<scalar>(co[7 * k + 3])};
        m.s.cell = static_cast<label>(co[7 * k + 4]);
        m.s.tetFace = static_cast<label>(co[7 * k + 5]);
        m.s.tetPt = static_cast<label>(co[7 * k + 6]);
        m.s.face = -1;
        m.s.stepFraction = 0;
        const double* q = &Q[9 * k];
        m.Q = {q[0], q[1], q[2], q[3], q[4], q[5], q[6], q[7], q[8]};
        m.v = vec(v, k);
        m.a = vec(a, k);
        m.pi = vec(pi, k);
        m.tau = vec(tau, k);
        m.specialPosition = vec(sp, k);
        m.special = static_cast<label>(special[k]);
        m.id = static_cast<label>(id[k]);
        m.origId = oid.empty() ? 0 : static_cast<label>(oid[k]);
        m.origProc = opid.empty() ? 0 : static_cast<label>(opid[k]);
        if (m.id < 0 || m.id >= static_cast<label>(pot_.idList.size()))
            throw std::runtime_error(dir + "/id: molecule id " + std::to_string(m.id) + " out of range");
    }
    nextOrigId_ = readParticleCount(case_.dir(), timeDir, "moleculeCloud");
    if (parallel::active()) {
        // Each processor's count under its own name.
        nextOrigId_ = 0;
        const std::string up = timeDir + "/uniform/lagrangian/moleculeCloud/cloudProperties";
        if (io::fileExists(up)) {
            io::ParseOptions po;
            po.caseDir = case_.dir();
            const io::Dictionary d = io::readDictionary(up, po);
            if (const io::Dictionary* pd = d.findDict("processor" + std::to_string(parallel::myRank())))
                nextOrigId_ = pd->getOrDefault<label>("particleCount", 0);
        }
    }
}

void MdCloud::write(const std::string& timeDir, int prec) const {
    const std::string time = timeDir.substr(timeDir.find_last_of('/') + 1);
    const std::string loc = time + "/lagrangian/moleculeCloud";
    const std::string out = timeDir + "/lagrangian/moleculeCloud";
    std::filesystem::create_directories(out);
    const std::string cls = "Cloud<molecule>";
    auto vec = [prec](const V& v) {
        return "(" + cloudNumber(v.x, prec) + " " + cloudNumber(v.y, prec) + " " + cloudNumber(v.z, prec) + ")";
    };
    auto ten = [prec](const T& t) {
        const double c[9] = {t.xx, t.xy, t.xz, t.yx, t.yy, t.yz, t.zx, t.zy, t.zz};
        std::string s = "(";
        for (int k = 0; k < 9; ++k) s += (k ? " " : "") + cloudNumber(c[k], prec);
        return s + ")";
    };
    std::vector<std::string> pos, co, Q, v, a, pi, tau, sp, special, id, piG, tauG, o1, o2, o3, oid, opid;
    for (const Molecule& m : mols_) {
        pos.push_back(vec(position(m)) + " " + std::to_string(m.s.cell));
        co.push_back("(" + cloudNumber(double(m.s.y.a), prec) + " " + cloudNumber(double(m.s.y.b), prec) + " " +
                     cloudNumber(double(m.s.y.c), prec) + " " + cloudNumber(double(m.s.y.d), prec) + ") " +
                     std::to_string(m.s.cell) + " " + std::to_string(m.s.tetFace) + " " + std::to_string(m.s.tetPt));
        Q.push_back(ten(m.Q));
        v.push_back(vec(m.v));
        a.push_back(vec(m.a));
        pi.push_back(vec(m.pi));
        tau.push_back(vec(m.tau));
        sp.push_back(vec(m.specialPosition));
        special.push_back(std::to_string(m.special));
        id.push_back(std::to_string(m.id));
        piG.push_back(vec(dotTV(m.Q, m.pi)));
        tauG.push_back(vec(dotTV(m.Q, m.tau)));
        o1.push_back(vec(dotTV(m.Q, {1, 0, 0})));
        o2.push_back(vec(dotTV(m.Q, {0, 1, 0})));
        o3.push_back(vec(dotTV(m.Q, {0, 0, 1})));
        oid.push_back(std::to_string(m.origId));
        opid.push_back(std::to_string(m.origProc));
    }
    if (io::foundationDialect()) {
        // OpenFOAM 13: the barycentric coordinates are the positions.
        writeCloudList(out + "/positions", "IOPosition", loc, "positions", co);
    } else {
        writeCloudList(out + "/positions", cls, loc, "positions", pos);
        writeCloudList(out + "/coordinates", cls, loc, "coordinates", co);
    }
    writeCloudList(out + "/origProcId", "labelField", loc, "origProcId", opid);
    writeCloudList(out + "/origId", "labelField", loc, "origId", oid);
    writeCloudList(out + "/Q", "tensorField", loc, "Q", Q);
    writeCloudList(out + "/v", "vectorField", loc, "v", v);
    writeCloudList(out + "/a", "vectorField", loc, "a", a);
    writeCloudList(out + "/pi", "vectorField", loc, "pi", pi);
    writeCloudList(out + "/tau", "vectorField", loc, "tau", tau);
    writeCloudList(out + "/specialPosition", "vectorField", loc, "specialPosition", sp);
    writeCloudList(out + "/special", "labelField", loc, "special", special);
    writeCloudList(out + "/id", "labelField", loc, "id", id);
    writeCloudList(out + "/piGlobal", "vectorField", loc, "piGlobal", piG);
    writeCloudList(out + "/tauGlobal", "vectorField", loc, "tauGlobal", tauG);
    writeCloudList(out + "/orientation1", "vectorField", loc, "orientation1", o1);
    writeCloudList(out + "/orientation2", "vectorField", loc, "orientation2", o2);
    writeCloudList(out + "/orientation3", "vectorField", loc, "orientation3", o3);
    if (!parallel::active()) {
        writeCloudProperties(timeDir, "moleculeCloud", nextOrigId_);
        return;
    }
    // Decomposed: every processor's count, in each processor's file.
    const std::vector<long long> counts = parallel::allGather(static_cast<long long>(nextOrigId_));
    const std::string udir = timeDir + "/uniform/lagrangian/moleculeCloud";
    std::filesystem::create_directories(udir);
    std::ofstream os(udir + "/cloudProperties");
    writeFoamHeader(os, "dictionary", time + "/uniform/lagrangian/moleculeCloud", "cloudProperties");
    for (std::size_t q = 0; q < counts.size(); ++q)
        os << (q ? "\n" : "") << "processor" << q << "\n{\n    particleCount   " << counts[q] << ";\n}\n";
    os << "\n\n// ************************************************************************* //\n";
}

// ---------------------------------------------------------- interactions

MdVec MdCloud::position(const Molecule& m) const {
    return m.referred ? m.referredPosition : toMd(lagrangian::position(view_, m.s));
}

void MdCloud::setSitePositions(Molecule& m) const {
    const MdConstProps& cp = constProps(m.id);
    const V p = position(m);
    for (std::size_t s = 0; s < cp.nSites(); ++s) m.sitePositions[s] = p + dotTV(m.Q, cp.siteReferencePositions[s]);
}

void MdCloud::cellBoundBoxes(std::vector<MdVec>& lo, std::vector<MdVec>& hi) const {
    // treeDataCell's cell bounding boxes: the points of the cell's faces.
    const PolyMesh& pm = mesh_.mesh();
    const auto nc = static_cast<std::size_t>(pm.nCells);
    const auto& co = mesh_.cellOffsets();
    const auto& cf = mesh_.cellFaces();
    lo.assign(nc, V{kVGreat, kVGreat, kVGreat});
    hi.assign(nc, V{-kVGreat, -kVGreat, -kVGreat});
    for (std::size_t c = 0; c < nc; ++c) {
        for (label k = co[c]; k < co[c + 1]; ++k) {
            const label f = cf[static_cast<std::size_t>(k)];
            const label* fv = pm.face(f);
            for (label j = 0; j < pm.faceSize(f); ++j) {
                const V p = toMd(pm.points[static_cast<std::size_t>(fv[j])]);
                lo[c] = {std::min(lo[c].x, p.x), std::min(lo[c].y, p.y), std::min(lo[c].z, p.z)};
                hi[c] = {std::max(hi[c].x, p.x), std::max(hi[c].y, p.y), std::max(hi[c].z, p.z)};
            }
        }
    }
}

void MdCloud::buildInteractionLists() {
    // InteractionLists: the higher-numbered cells whose bounding boxes
    // overlap a cell's box extended by rCutMax. OpenFOAM lists them in
    // octree/hash order; here ascending.
    const auto nc = static_cast<std::size_t>(mesh_.mesh().nCells);
    std::vector<V> lo, hi;
    cellBoundBoxes(lo, hi);
    const double r = pot_.rCutMax;
    // Sweep along x: cells sorted by their lower x bound.
    std::vector<std::size_t> order(nc);
    for (std::size_t c = 0; c < nc; ++c) order[c] = c;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return lo[a].x < lo[b].x; });
    dil_.assign(nc, {});
    for (std::size_t c = 0; c < nc; ++c) {
        const V eLo{lo[c].x - r, lo[c].y - r, lo[c].z - r}, eHi{hi[c].x + r, hi[c].y + r, hi[c].z + r};
        auto& list = dil_[c];
        for (std::size_t k = 0; k < nc; ++k) {
            const std::size_t o = order[k];
            if (lo[o].x > eHi.x) break;
            if (o <= c) continue;
            if (hi[o].x < eLo.x || hi[o].y < eLo.y || lo[o].y > eHi.y || hi[o].z < eLo.z || lo[o].z > eHi.z) continue;
            list.push_back(static_cast<label>(o));
        }
        std::sort(list.begin(), list.end());
    }
    buildReferredLists(lo, hi);
    if (parallel::active()) buildProcessorReferredLists(lo, hi);
}

namespace {
template <class X>
void putBytes(std::vector<unsigned char>& b, const X& v) {
    const auto* p = reinterpret_cast<const unsigned char*>(&v);
    b.insert(b.end(), p, p + sizeof(X));
}
template <class X>
X getBytes(const unsigned char*& p) {
    X v;
    std::memcpy(static_cast<void*>(&v), p, sizeof(X));
    p += sizeof(X);
    return v;
}
// Sizes, then the bytes, to and from the given ranks.
std::vector<std::vector<unsigned char>> exchangeBytes(const std::vector<std::vector<unsigned char>>& out,
                                                      const std::vector<char>& sendTo,
                                                      const std::vector<char>& recvFrom, int tag) {
    const auto nr = static_cast<std::size_t>(parallel::nRanks());
    std::vector<long long> nOut(nr), nIn(nr, 0);
    for (std::size_t q = 0; q < nr; ++q) nOut[q] = static_cast<long long>(out[q].size());
    {
        parallel::Exchange ex;
        for (std::size_t q = 0; q < nr; ++q)
            if (recvFrom[q]) ex.receive(static_cast<int>(q), tag, &nIn[q], sizeof(long long));
        for (std::size_t q = 0; q < nr; ++q)
            if (sendTo[q]) ex.send(static_cast<int>(q), tag, &nOut[q], sizeof(long long));
        ex.waitAll();
    }
    std::vector<std::vector<unsigned char>> in(nr);
    parallel::Exchange ex;
    for (std::size_t q = 0; q < nr; ++q) {
        in[q].resize(static_cast<std::size_t>(nIn[q]));
        if (nIn[q] > 0) ex.receive(static_cast<int>(q), tag + 1, in[q].data(), in[q].size());
    }
    for (std::size_t q = 0; q < nr; ++q)
        if (sendTo[q] && !out[q].empty()) ex.send(static_cast<int>(q), tag + 1, out[q].data(), out[q].size());
    ex.waitAll();
    return in;
}
struct CellBox {
    MdVec lo, hi;
};
// The cells (ascending) among b[base..] whose boxes overlap a's box
// extended by r, with the serial lists' test (order: by lower x bound).
void overlapping(const CellBox& a, const std::vector<CellBox>& b, const std::vector<std::size_t>& order, double r,
                 std::size_t base, std::vector<label>& found) {
    found.clear();
    const MdVec eLo{a.lo.x - r, a.lo.y - r, a.lo.z - r}, eHi{a.hi.x + r, a.hi.y + r, a.hi.z + r};
    for (const std::size_t o : order) {
        const CellBox& c = b[base + o];
        if (c.lo.x > eHi.x) break;
        if (c.hi.x < eLo.x || c.hi.y < eLo.y || c.lo.y > eHi.y || c.hi.z < eLo.z || c.lo.z > eHi.z) continue;
        found.push_back(static_cast<label>(o));
    }
    std::sort(found.begin(), found.end());
}
}  // namespace

void MdCloud::buildProcessorReferredLists(const std::vector<MdVec>& lo, const std::vector<MdVec>& hi) {
    // InteractionLists across processors: a cell of another processor is
    // referred here when its box extended by rCutMax overlaps cells here
    // (its real cells); that processor makes the same test with the same
    // boxes, so it knows which of its cells to send. Every processor's
    // cell boxes are gathered.
    using sz = std::size_t;
    const int nr = parallel::nRanks(), me = parallel::myRank();
    const sz nc = lo.size();
    std::vector<CellBox> mine(nc);
    for (sz c = 0; c < nc; ++c) mine[c] = {lo[c], hi[c]};
    std::vector<int> counts;
    const std::vector<CellBox> all = parallel::allGathervOf(mine, &counts);
    std::vector<sz> start(static_cast<sz>(nr) + 1, 0);
    for (int q = 0; q < nr; ++q)
        start[static_cast<sz>(q) + 1] = start[static_cast<sz>(q)] + static_cast<sz>(counts[static_cast<sz>(q)]);
    auto sorted = [&](sz base, sz n) {
        std::vector<sz> order(n);
        for (sz k = 0; k < n; ++k) order[k] = k;
        std::sort(order.begin(), order.end(),
                  [&](sz a, sz b) { return all[base + a].lo.x < all[base + b].lo.x; });
        return order;
    };
    const sz myBase = start[static_cast<sz>(me)];
    const std::vector<sz> myOrder = sorted(myBase, nc);
    const double r = pot_.rCutMax;
    sendCells_.assign(static_cast<sz>(nr), {});
    remoteRil_.clear();
    std::vector<label> found;
    for (int q = 0; q < nr; ++q) {
        if (q == me) continue;
        const sz qb = start[static_cast<sz>(q)], qn = start[static_cast<sz>(q) + 1] - qb;
        for (sz b = 0; b < qn; ++b) {
            overlapping(all[qb + b], all, myOrder, r, myBase, found);
            if (!found.empty()) remoteRil_.push_back({q, found});
        }
        const std::vector<sz> qOrder = sorted(qb, qn);
        for (sz c = 0; c < nc; ++c) {
            overlapping(mine[c], all, qOrder, r, qb, found);
            if (!found.empty()) sendCells_[static_cast<sz>(q)].push_back(static_cast<label>(c));
        }
    }
}

std::vector<std::vector<Molecule>> MdCloud::exchangeReferred() const {
    const auto nr = static_cast<std::size_t>(parallel::nRanks());
    std::vector<std::vector<unsigned char>> out(nr);
    std::vector<char> sendTo(nr, 0), recvFrom(nr, 0);
    for (std::size_t q = 0; q < nr; ++q) {
        if (sendCells_[q].empty()) continue;
        sendTo[q] = 1;
        auto& b = out[q];
        for (const label c : sendCells_[q]) {
            const auto& occ = cellOccupancy_[static_cast<std::size_t>(c)];
            putBytes(b, static_cast<long long>(occ.size()));
            for (const std::size_t k : occ) {
                const Molecule& m = mols_[k];
                putBytes(b, m.id);
                putBytes(b, m.origId);
                putBytes(b, m.origProc);
                putBytes(b, position(m));
                for (const MdVec& sp : m.sitePositions) putBytes(b, sp);
            }
        }
    }
    for (const RemoteReferred& rr : remoteRil_) recvFrom[static_cast<std::size_t>(rr.proc)] = 1;
    const auto in = exchangeBytes(out, sendTo, recvFrom, 7711);
    std::vector<const unsigned char*> cur(nr);
    for (std::size_t q = 0; q < nr; ++q) cur[q] = in[q].data();
    std::vector<std::vector<Molecule>> refs(remoteRil_.size());
    for (std::size_t r = 0; r < remoteRil_.size(); ++r) {
        const unsigned char*& p = cur[static_cast<std::size_t>(remoteRil_[r].proc)];
        const auto n = getBytes<long long>(p);
        refs[r].resize(static_cast<std::size_t>(n));
        for (Molecule& m : refs[r]) {
            m.referred = true;
            m.id = getBytes<label>(p);
            m.origId = getBytes<label>(p);
            m.origProc = getBytes<label>(p);
            m.referredPosition = getBytes<MdVec>(p);
            const std::size_t ns = constProps(m.id).nSites();
            m.sitePositions.resize(ns);
            for (MdVec& sp : m.sitePositions) sp = getBytes<MdVec>(p);
            m.siteForces.assign(ns, {});
        }
    }
    return refs;
}


void MdCloud::buildReferredLists(const std::vector<MdVec>& lo, const std::vector<MdVec>& hi) {
    // InteractionLists' referred cells: each cell's image under each
    // periodic translation (at bb - t), extended by rCutMax, with the real
    // cells whose boxes overlap it; images with none are dropped.
    ril_.clear();
    if (transforms_.empty()) return;
    const auto nc = lo.size();
    const double r = pot_.rCutMax;
    std::vector<std::size_t> order(nc);
    for (std::size_t c = 0; c < nc; ++c) order[c] = c;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return lo[a].x < lo[b].x; });
    for (const V& t : transforms_) {
        for (std::size_t b = 0; b < nc; ++b) {
            const V eLo{lo[b].x - t.x - r, lo[b].y - t.y - r, lo[b].z - t.z - r};
            const V eHi{hi[b].x - t.x + r, hi[b].y - t.y + r, hi[b].z - t.z + r};
            Referred ref;
            for (std::size_t k = 0; k < nc; ++k) {
                const std::size_t o = order[k];
                if (lo[o].x > eHi.x) break;
                if (hi[o].x < eLo.x || hi[o].y < eLo.y || lo[o].y > eHi.y || hi[o].z < eLo.z || lo[o].z > eHi.z)
                    continue;
                ref.real.push_back(static_cast<label>(o));
            }
            if (ref.real.empty()) continue;
            std::sort(ref.real.begin(), ref.real.end());
            ref.source = static_cast<label>(b);
            ref.t = t;
            ril_.push_back(std::move(ref));
        }
    }
}

Molecule MdCloud::referredImage(const Molecule& J, const MdVec& t) const {
    // particle::prepareForInteractionListReferral: position and sites at
    // x - t.
    Molecule img = J;
    for (auto& p : img.sitePositions) p -= t;
    return img;
}

void MdCloud::buildCellOccupancy() {
    for (auto& l : cellOccupancy_) l.clear();
    for (std::size_t k = 0; k < mols_.size(); ++k)
        cellOccupancy_[static_cast<std::size_t>(mols_[k].s.cell)].push_back(k);
}

void MdCloud::evaluatePair(Molecule& I, Molecule& J, const MdVec& tJ) {
    const MdConstProps& cI = constProps(I.id);
    const MdConstProps& cJ = constProps(J.id);
    const MdPairPotential& es = pot_.electrostatic();
    for (std::size_t sI = 0; sI < cI.nSites(); ++sI) {
        const label idsI = cI.siteIds[sI];
        for (std::size_t sJ = 0; sJ < cJ.nSites(); ++sJ) {
            const label idsJ = cJ.siteIds[sJ];
            if (cI.pairPotentialSites[sI] && cJ.pairPotentialSites[sJ]) {
                const V rsIsJ = I.sitePositions[sI] - J.sitePositions[sJ];
                const double rsIsJMagSq = magSqr(rsIsJ);
                const MdPairPotential& pp = pot_.pair(idsI, idsJ);
                if (rsIsJMagSq < pp.rCutSqr) {
                    const double rsIsJMag = std::sqrt(rsIsJMagSq);
                    const V fsIsJ = (rsIsJ / rsIsJMag) * pp.force(rsIsJMag);
                    I.siteForces[sI] += fsIsJ;
                    J.siteForces[sJ] += -fsIsJ;
                    const double pe = pp.energy(rsIsJMag);
                    I.potentialEnergy += 0.5 * pe;
                    J.potentialEnergy += 0.5 * pe;
                    const V rIJ = position(I) - (position(J) - tJ);
                    const T vc = outer(rsIsJ, fsIsJ) * dot(rsIsJ, rIJ) / rsIsJMagSq;
                    I.rf = I.rf + vc;
                    J.rf = J.rf + vc;
                }
            }
            if (cI.electrostaticSites[sI] && cJ.electrostaticSites[sJ]) {
                const V rsIsJ = I.sitePositions[sI] - J.sitePositions[sJ];
                const double rsIsJMagSq = magSqr(rsIsJ);
                if (rsIsJMagSq <= es.rCutSqr) {
                    const double rsIsJMag = std::sqrt(rsIsJMagSq);
                    const double qI = cI.siteCharges[sI], qJ = cJ.siteCharges[sJ];
                    const V fsIsJ = (rsIsJ / rsIsJMag) * qI * qJ * es.force(rsIsJMag);
                    I.siteForces[sI] += fsIsJ;
                    J.siteForces[sJ] += -fsIsJ;
                    const double pe = qI * qJ * es.energy(rsIsJMag);
                    I.potentialEnergy += 0.5 * pe;
                    J.potentialEnergy += 0.5 * pe;
                    const V rIJ = position(I) - (position(J) - tJ);
                    const T vc = outer(rsIsJ, fsIsJ) * dot(rsIsJ, rIJ) / rsIsJMagSq;
                    I.rf = I.rf + vc;
                    J.rf = J.rf + vc;
                }
            }
        }
    }
}

bool MdCloud::evaluatePotentialLimit(const Molecule& I, const Molecule& J) const {
    const MdConstProps& cI = constProps(I.id);
    const MdConstProps& cJ = constProps(J.id);
    const MdPairPotential& es = pot_.electrostatic();
    for (std::size_t sI = 0; sI < cI.nSites(); ++sI) {
        const label idsI = cI.siteIds[sI];
        for (std::size_t sJ = 0; sJ < cJ.nSites(); ++sJ) {
            const label idsJ = cJ.siteIds[sJ];
            if (cI.pairPotentialSites[sI] && cJ.pairPotentialSites[sJ]) {
                const V rsIsJ = I.sitePositions[sI] - J.sitePositions[sJ];
                const double rsIsJMagSq = magSqr(rsIsJ);
                const MdPairPotential& pp = pot_.pair(idsI, idsJ);
                if (rsIsJMagSq < pp.rCutSqr) {
                    const double rsIsJMag = std::sqrt(rsIsJMagSq);
                    if (rsIsJMag < kSmall) return true;
                    if (rsIsJMag < pp.rMin) return true;
                    if (std::fabs(pp.energy(rsIsJMag)) > pot_.potentialEnergyLimit) return true;
                }
            }
            if (cI.electrostaticSites[sI] && cJ.electrostaticSites[sJ]) {
                const V rsIsJ = I.sitePositions[sI] - J.sitePositions[sJ];
                const double rsIsJMagSq = magSqr(rsIsJ);
                if (rsIsJMagSq < pot_.rCutMaxSqr) {
                    const double rsIsJMag = std::sqrt(rsIsJMagSq);
                    if (rsIsJMag < kSmall) return true;
                    if (rsIsJMag < es.rMin) return true;
                    const double qI = cI.siteCharges[sI], qJ = cJ.siteCharges[sJ];
                    if (std::fabs(qI * qJ * es.energy(rsIsJMag)) > pot_.potentialEnergyLimit) return true;
                }
            }
        }
    }
    return false;
}

void MdCloud::removeHighEnergyOverlaps() {
    log_ << "\nRemoving high energy overlaps, limit = " << cloudNumber(pot_.potentialEnergyLimit, 6)
         << "\nRemoval order:";
    for (const label r : pot_.removalOrder) log_ << ' ' << pot_.idList[static_cast<std::size_t>(r)];
    log_ << "\n";
    const std::size_t initialSize = mols_.size();
    buildCellOccupancy();
    auto order = [&](label id) {
        const auto it = std::find(pot_.removalOrder.begin(), pot_.removalOrder.end(), id);
        return it == pot_.removalOrder.end() ? label(-1) : static_cast<label>(it - pot_.removalOrder.begin());
    };
    std::vector<std::size_t> toDelete;
    std::vector<char> marked(mols_.size(), 0);
    auto mark = [&](std::size_t k) {
        if (!marked[k]) {
            marked[k] = 1;
            toDelete.push_back(k);
        }
    };
    auto test = [&](std::size_t i, std::size_t j) {
        if (!evaluatePotentialLimit(mols_[i], mols_[j])) return;
        const label idI = mols_[i].id, idJ = mols_[j].id;
        if (idI == idJ || order(idJ) < order(idI))
            mark(j);
        else
            mark(i);
    };
    for (std::size_t d = 0; d < dil_.size(); ++d) {
        const auto& cellI = cellOccupancy_[d];
        std::size_t lastI = std::size_t(-1);
        for (const std::size_t i : cellI) {
            lastI = i;
            for (const label c : dil_[d])
                for (const std::size_t j : cellOccupancy_[static_cast<std::size_t>(c)]) test(i, j);
        }
        // OpenFOAM's loop over the other molecules of the cell sits outside
        // the loop over molI and so only uses the cell's last molecule.
        if (lastI != std::size_t(-1))
            for (const std::size_t j : cellI)
                if (j > lastI) test(lastI, j);
    }
    auto removeMarked = [&] {
        if (!toDelete.empty()) {
            std::vector<Molecule> kept;
            kept.reserve(mols_.size());
            for (std::size_t k = 0; k < mols_.size(); ++k)
                if (!marked[k]) kept.push_back(std::move(mols_[k]));
            mols_.swap(kept);
        }
        buildCellOccupancy();
    };
    removeMarked();
    // Real-referred pairs (periodic images): only the real molecule is ever
    // removed, the one earlier in removalOrder, or of equal order the one
    // with the larger origId, so that both sides of a pair agree.
    if (!ril_.empty()) {
        toDelete.clear();
        marked.assign(mols_.size(), 0);
        for (const Referred& ref : ril_) {
            for (const std::size_t j : cellOccupancy_[static_cast<std::size_t>(ref.source)]) {
                const Molecule img = referredImage(mols_[j], ref.t);
                for (const label c : ref.real)
                    for (const std::size_t i : cellOccupancy_[static_cast<std::size_t>(c)]) {
                        if (!evaluatePotentialLimit(mols_[i], img)) continue;
                        const label oI = order(mols_[i].id), oJ = order(img.id);
                        if (oI < oJ || (oI == oJ && mols_[i].origId > img.origId)) mark(i);
                    }
            }
        }
        removeMarked();
    }
    // Real-referred pairs with the molecules of other processors: the same
    // rule.
    if (parallel::active()) {
        const auto refs = exchangeReferred();
        toDelete.clear();
        marked.assign(mols_.size(), 0);
        for (std::size_t r = 0; r < remoteRil_.size(); ++r)
            for (const Molecule& J : refs[r])
                for (const label c : remoteRil_[r].real)
                    for (const std::size_t i : cellOccupancy_[static_cast<std::size_t>(c)]) {
                        if (!evaluatePotentialLimit(mols_[i], J)) continue;
                        const label oI = order(mols_[i].id), oJ = order(J.id);
                        if (oI < oJ || (oI == oJ && mols_[i].origId > J.origId)) mark(i);
                    }
        removeMarked();
    }
    long long removed = static_cast<long long>(initialSize - mols_.size());
    if (parallel::active()) removed = parallel::sum(removed);
    log_ << "\t" << removed << " molecules removed\n";
}

void MdCloud::calculateForce() {
    buildCellOccupancy();
    for (Molecule& m : mols_) {
        for (auto& f : m.siteForces) f = {};
        m.potentialEnergy = 0;
        m.rf = {};
    }
    // Real-real pairs: each molecule with those of the cells in its cell's
    // interaction list, then with the later molecules of its own cell.
    for (std::size_t d = 0; d < dil_.size(); ++d) {
        const auto& cellI = cellOccupancy_[d];
        for (const std::size_t i : cellI) {
            for (const label c : dil_[d])
                for (const std::size_t j : cellOccupancy_[static_cast<std::size_t>(c)])
                    evaluatePair(mols_[i], mols_[j]);
            for (const std::size_t j : cellI)
                if (j > i) evaluatePair(mols_[i], mols_[j]);
        }
    }
    // Real-referred pairs: each periodic image with the molecules of the
    // real cells it reaches; only the real molecule keeps the force (and
    // half the energy), the other side is done from the image of this one.
    for (const Referred& ref : ril_) {
        for (const std::size_t j : cellOccupancy_[static_cast<std::size_t>(ref.source)]) {
            Molecule img = referredImage(mols_[j], ref.t);
            for (const label c : ref.real)
                for (const std::size_t i : cellOccupancy_[static_cast<std::size_t>(c)])
                    evaluatePair(mols_[i], img, ref.t);
        }
    }
    // The molecules of other processors' cells (receiveReferredData).
    if (parallel::active()) {
        auto refs = exchangeReferred();
        for (std::size_t r = 0; r < remoteRil_.size(); ++r)
            for (Molecule& J : refs[r])
                for (const label c : remoteRil_[r].real)
                    for (const std::size_t i : cellOccupancy_[static_cast<std::size_t>(c)]) evaluatePair(mols_[i], J);
    }
    // Tethers and the external force act on `a` (which the last part of the
    // step then recomputes from the site forces).
    for (Molecule& m : mols_) {
        if (m.special != -1) continue;  // SPECIAL_TETHERED
        const V rIT = position(m) - m.specialPosition;
        const MdTether& t = pot_.tether(m.id);
        const double mass = constProps(m.id).mass;
        m.a += t.force(rIT) / mass;
        m.potentialEnergy += t.energy(rIT);
    }
    for (Molecule& m : mols_) m.a += pot_.gravity;
}

// ------------------------------------------------------------------ move

void MdCloud::move(int part, double trackTime) {
    if (part == 0) {
        for (Molecule& m : mols_) {
            m.v += 0.5 * trackTime * m.a;
            m.pi += 0.5 * trackTime * m.tau;
        }
    } else if (part == 1) {
        std::vector<Molecule> kept, onProcessorFaces;
        kept.reserve(mols_.size());
        for (Molecule& m : mols_) {
            m.s.stepFraction = 0;
            bool keep = true, transfer = false;
            track(m, trackTime, keep, transfer);
            if (transfer)
                onProcessorFaces.push_back(std::move(m));
            else if (keep)
                kept.push_back(std::move(m));
        }
        mols_.swap(kept);
        if (parallel::active()) transferMolecules(onProcessorFaces, trackTime);
    } else if (part == 2) {
        for (Molecule& m : mols_) {
            const MdConstProps& cp = constProps(m.id);
            if (!cp.pointMolecule()) {
                const V& I = cp.momentOfInertia;
                T R;
                if (!cp.linearMolecule()) {
                    R = rotationX(0.5 * trackTime * m.pi.x / I.x);
                    m.pi = dotVT(m.pi, R);
                    m.Q = dotTT(m.Q, R);
                }
                R = rotationY(0.5 * trackTime * m.pi.y / I.y);
                m.pi = dotVT(m.pi, R);
                m.Q = dotTT(m.Q, R);
                R = rotationZ(trackTime * m.pi.z / I.z);
                m.pi = dotVT(m.pi, R);
                m.Q = dotTT(m.Q, R);
                R = rotationY(0.5 * trackTime * m.pi.y / I.y);
                m.pi = dotVT(m.pi, R);
                m.Q = dotTT(m.Q, R);
                if (!cp.linearMolecule()) {
                    R = rotationX(0.5 * trackTime * m.pi.x / I.x);
                    m.pi = dotVT(m.pi, R);
                    m.Q = dotTT(m.Q, R);
                }
            }
            setSitePositions(m);
        }
    } else {
        for (Molecule& m : mols_) {
            const MdConstProps& cp = constProps(m.id);
            const double mass = cp.mass;
            m.a = {};
            m.tau = {};
            const T Qt = transpose(m.Q);
            for (std::size_t s = 0; s < m.siteForces.size(); ++s) {
                const V& f = m.siteForces[s];
                m.a += f / mass;
                m.tau += cross(cp.siteReferencePositions[s], dotTV(Qt, f));
            }
            m.v += 0.5 * trackTime * m.a;
            m.pi += 0.5 * trackTime * m.tau;
            if (cp.pointMolecule()) {
                m.tau = {};
                m.pi = {};
            }
            if (cp.linearMolecule()) {
                m.tau.x = 0;
                m.pi.x = 0;
            }
        }
    }
}

void MdCloud::track(Molecule& m, double trackTime, bool& keep, bool& transfer) {
    // The rest of the step (from stepFraction): faces between cells are
    // crossed, cyclic and wall patches act, a processor face hands the
    // molecule over (transfer) and other patches remove it.
    const PolyMesh& pm = mesh_.mesh();
    keep = true;
    transfer = false;
    bool ok = true;
    for (int iter = 0; keep && m.s.stepFraction < 1 && iter < 1000000; ++iter) {
        const double f = 1 - double(m.s.stepFraction);
        trackToFace(view_, m.s, toVec3((f * trackTime) * m.v), static_cast<scalar>(f), ok);
        if (!ok) break;
        if (!onFace(m.s)) continue;
        if (onInternalFace(view_, m.s)) {
            changeCell(view_, m.s);
            continue;
        }
        const auto patchi = static_cast<std::size_t>(view_.facePatch[m.s.face - view_.nInternalFaces]);
        if (pm.patches[patchi].type == "processor") {
            transfer = true;
            return;
        }
        if (cyclicNbr_[patchi] >= 0) {
            // particle::hitCyclicPatch: the matching face of the
            // neighbour patch (tet point counted from the other end,
            // reflected); a tethered molecule's anchor moves along.
            const auto& cp = pm.patches[patchi];
            const auto& np = pm.patches[static_cast<std::size_t>(cyclicNbr_[patchi])];
            const label face = m.s.face, nf = np.start + (face - cp.start);
            const auto& cf = mesh_.geometry().faceCentres;
            const V shift = toMd(cf[static_cast<std::size_t>(nf)]) - toMd(cf[static_cast<std::size_t>(face)]);
            m.s.face = m.s.tetFace = nf;
            m.s.cell = view_.owner[nf];
            m.s.tetPt = view_.faceOffsets[nf + 1] - view_.faceOffsets[nf] - 1 - m.s.tetPt;
            reflect(m.s);
            if (m.special == -1) m.specialPosition += shift;
            for (auto& sp : m.sitePositions) sp += shift;
        } else if (isWallPatchType(pm.patches[patchi].type)) {
            // molecule::hitWallPatch: specular reflection.
            const V nw = toMd(faceTriUnitNormal(view_, m.s));
            const double vn = dot(m.v, nw);
            if (vn > 0) m.v -= 2 * vn * nw;
        } else {
            keep = false;
        }
    }
    if (!ok) throw std::runtime_error("moleculeCloud: particle tracking failed (broken mesh topology)");
}

void MdCloud::transferMolecules(std::vector<Molecule>& onProcessorFaces, double trackTime) {
    // Cloud::move's transfers: the molecules on processor faces go to the
    // neighbouring processor (the face counted in the patch), which moves
    // them on and appends them; until no processor sends any.
    const PolyMesh& pm = mesh_.mesh();
    std::vector<std::size_t> order(procPatches_.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return procPatches_[a].neighbProcNo < procPatches_[b].neighbProcNo;
    });
    auto patchOfFace = [&](label face) -> std::size_t {
        for (std::size_t i = 0; i < procPatches_.size(); ++i)
            if (face >= procPatches_[i].start && face < procPatches_[i].start + procPatches_[i].size) return i;
        throw std::logic_error("moleculeCloud: a molecule left through a face of no processor patch");
    };
    std::vector<Molecule> sending;
    sending.swap(onProcessorFaces);
    for (int pass = 0;; ++pass) {
        if (pass > 100000) throw std::runtime_error("moleculeCloud: molecules keep changing processor");
        std::vector<std::vector<unsigned char>> out(procPatches_.size());
        std::vector<long long> nOut(procPatches_.size(), 0), nIn(procPatches_.size(), 0);
        for (Molecule& m : sending) {
            const std::size_t i = patchOfFace(m.s.face);
            m.s.face -= procPatches_[i].start;  // prepareForParallelTransfer
            auto& b = out[i];
            putBytes(b, m.s);
            putBytes(b, m.Q);
            putBytes(b, m.v);
            putBytes(b, m.a);
            putBytes(b, m.pi);
            putBytes(b, m.tau);
            putBytes(b, m.specialPosition);
            putBytes(b, m.potentialEnergy);
            putBytes(b, m.rf);
            putBytes(b, m.special);
            putBytes(b, m.id);
            putBytes(b, m.origProc);
            putBytes(b, m.origId);
            ++nOut[i];
        }
        sending.clear();
        long long sent = 0;
        for (long long c : nOut) sent += c;
        if (!parallel::any(sent > 0)) break;
        std::vector<std::vector<unsigned char>> in(procPatches_.size());
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                ex.receive(procPatches_[i].neighbProcNo, 7721, &nIn[i], sizeof(long long));
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                ex.send(procPatches_[i].neighbProcNo, 7721, &nOut[i], sizeof(long long));
            ex.waitAll();
        }
        {
            std::vector<long long> bytesIn(procPatches_.size(), 0), bytesOut(procPatches_.size(), 0);
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                bytesOut[i] = static_cast<long long>(out[i].size());
            parallel::Exchange ex;
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                ex.receive(procPatches_[i].neighbProcNo, 7723, &bytesIn[i], sizeof(long long));
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                ex.send(procPatches_[i].neighbProcNo, 7723, &bytesOut[i], sizeof(long long));
            ex.waitAll();
            parallel::Exchange ex2;
            for (std::size_t i = 0; i < procPatches_.size(); ++i) {
                in[i].resize(static_cast<std::size_t>(bytesIn[i]));
                if (bytesIn[i] > 0) ex2.receive(procPatches_[i].neighbProcNo, 7724, in[i].data(), in[i].size());
            }
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                if (!out[i].empty()) ex2.send(procPatches_[i].neighbProcNo, 7724, out[i].data(), out[i].size());
            ex2.waitAll();
        }
        // correctAfterParallelTransfer: the patch face, its cell, the tet
        // point counted from the other end of the (reversed) face,
        // reflected; then the rest of the step here.
        for (const std::size_t oi : order) {
            const unsigned char* p = in[oi].data();
            for (long long k = 0; k < nIn[oi]; ++k) {
                Molecule m;
                m.s = getBytes<TrackState>(p);
                m.Q = getBytes<MdTensor>(p);
                m.v = getBytes<MdVec>(p);
                m.a = getBytes<MdVec>(p);
                m.pi = getBytes<MdVec>(p);
                m.tau = getBytes<MdVec>(p);
                m.specialPosition = getBytes<MdVec>(p);
                m.potentialEnergy = getBytes<double>(p);
                m.rf = getBytes<MdTensor>(p);
                m.special = getBytes<label>(p);
                m.id = getBytes<label>(p);
                m.origProc = getBytes<label>(p);
                m.origId = getBytes<label>(p);
                const std::size_t ns = constProps(m.id).nSites();
                m.sitePositions.assign(ns, {});
                m.siteForces.assign(ns, {});
                const label face = procPatches_[oi].start + m.s.face;
                m.s.face = face;
                m.s.tetFace = face;
                m.s.cell = pm.owner[static_cast<std::size_t>(face)];
                m.s.tetPt = pm.faceSize(face) - 1 - m.s.tetPt;
                reflect(m.s);
                bool keep = true, transfer = false;
                track(m, trackTime, keep, transfer);
                if (transfer)
                    sending.push_back(std::move(m));
                else if (keep)
                    mols_.push_back(std::move(m));
            }
        }
    }
}

void MdCloud::evolve(double deltaT) {
    move(0, deltaT);
    move(1, deltaT);
    move(2, deltaT);
    calculateForce();
    move(3, deltaT);
}

void MdCloud::applyConstraintsAndThermostats(double targetTemperature, double measuredTemperature) {
    const double factor = std::sqrt(targetTemperature / std::max(kVSmall, measuredTemperature));
    const int prec = case_.control().writePrecision;
    log_ << "----------------------------------------\nTemperature equilibration\nTarget temperature = "
         << cloudNumber(targetTemperature, prec)
         << "\nMeasured temperature = " << cloudNumber(measuredTemperature, prec)
         << "\nTemperature correction factor = " << cloudNumber(factor, prec)
         << "\n----------------------------------------\n";
    for (Molecule& m : mols_) {
        m.v = m.v * factor;
        m.pi = m.pi * factor;
    }
}

// ------------------------------------------------------------ initialise

double MdCloud::gaussNormal() {
    if (hasGauss_) {
        hasGauss_ = false;
        return gauss_;
    }
    double rsq, v1, v2;
    do {
        v1 = 2 * rnd_.sample01() - 1;
        v2 = 2 * rnd_.sample01() - 1;
        rsq = v1 * v1 + v2 * v2;
    } while (rsq >= 1 || rsq == 0);
    const double fac = std::sqrt(-2 * std::log(rsq) / rsq);
    gauss_ = v1 * fac;
    hasGauss_ = true;
    return v2 * fac;
}

void MdCloud::createMolecule(const MdVec& pos, label cell, label id, bool tethered, double temperature,
                             const MdVec& bulkVelocity) {
    Molecule m;
    if (tethered) {
        m.specialPosition = pos;
        m.special = -1;  // SPECIAL_TETHERED
    }
    const MdConstProps& cp = constProps(id);
    // equipartitionLinearVelocity: GaussNormal<vector> draws x, y, z.
    const double sx = std::sqrt(kBoltzmann * temperature / cp.mass);
    const double gx = gaussNormal(), gy = gaussNormal(), gz = gaussNormal();
    m.v = V{sx * gx, sx * gy, sx * gz} + bulkVelocity;
    m.Q = identity();
    if (!cp.pointMolecule()) {
        const double sqrtKbT = std::sqrt(kBoltzmann * temperature);
        const V& I = cp.momentOfInertia;
        // vector(a(), b(), c()): the arguments are evaluated right to left.
        const double gzz = gaussNormal(), gyy = gaussNormal();
        const double gxx = cp.linearMolecule() ? 0.0 : gaussNormal();
        m.pi =
            sqrtKbT * V{cp.linearMolecule() ? 0.0 : std::sqrt(I.x) * gxx, std::sqrt(I.y) * gyy, std::sqrt(I.z) * gzz};
        const double phi = rnd_.sample01() * kTwoPi;
        const double theta = rnd_.sample01() * kTwoPi;
        const double psi = rnd_.sample01() * kTwoPi;
        m.Q = eulerTensor(phi, theta, psi);
    }
    m.id = id;
    m.s = locateFromCellCentre(mesh_, view_, toVec3(pos), cell);
    m.origProc = parallel::active() ? static_cast<label>(parallel::myRank()) : 0;
    m.origId = nextOrigId_++;
    m.sitePositions.assign(cp.nSites(), {});
    m.siteForces.assign(cp.nSites(), {});
    setSitePositions(m);
    mols_.push_back(std::move(m));
}

void MdCloud::initialiseMolecules(const io::Dictionary& dict) {
    log_ << "\nInitialising molecules in each zone specified in mdInitialiseDict.\n";
    if (cellZones_.empty()) throw std::runtime_error("No cellZones found in the mesh.");
    const auto& C = mesh_.geometry().cellCentres;
    const PolyMesh& pm = mesh_.mesh();
    V bbMin{kVGreat, kVGreat, kVGreat}, bbMax{-kVGreat, -kVGreat, -kVGreat};
    for (const Vec3& p : pm.points) {
        bbMin = {std::min(bbMin.x, double(p.x)), std::min(bbMin.y, double(p.y)), std::min(bbMin.z, double(p.z))};
        bbMax = {std::max(bbMax.x, double(p.x)), std::max(bbMax.y, double(p.y)), std::max(bbMax.z, double(p.z))};
    }
    if (parallel::active()) {
        // polyMesh::bounds(): the whole mesh's.
        bbMin = {double(parallel::min(scalar(bbMin.x))), double(parallel::min(scalar(bbMin.y))),
                 double(parallel::min(scalar(bbMin.z)))};
        bbMax = {double(parallel::max(scalar(bbMax.x))), double(parallel::max(scalar(bbMax.y))),
                 double(parallel::max(scalar(bbMax.z)))};
    }
    auto inBounds = [&](const V& p) {
        return p.x >= bbMin.x && p.x <= bbMax.x && p.y >= bbMin.y && p.y <= bbMax.y && p.z >= bbMin.z && p.z <= bbMax.z;
    };
    std::vector<label> cellZone(static_cast<std::size_t>(pm.nCells), -1);
    for (std::size_t z = 0; z < cellZones_.size(); ++z)
        for (const label c : cellZones_[z].labels) cellZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
    for (std::size_t z = 0; z < cellZones_.size(); ++z) {
        const io::Zone& zone = cellZones_[z];
        if (zone.labels.empty()) continue;
        const io::Dictionary* zd = dict.findDict(zone.name);
        if (!zd) {
            log_ << "No specification subDictionary for zone " << zone.name << " found, skipping.\n";
            continue;
        }
        const double temperature = zd->get<double>("temperature");
        const V bulkVelocity = readVec(*zd, "bulkVelocity");
        const auto latticeIds = readWords(*zd, "latticeIds");
        const auto latticePositions = readVecList(*zd, "latticePositions");
        if (latticeIds.size() != latticePositions.size())
            throw std::runtime_error("mdInitialiseDict: latticeIds and latticePositions must be the same size");
        V shape = readVec(*zd, "latticeCellShape");  // diagTensor
        double scale = 0;
        auto idOf = [&](const std::string& w) {
            return static_cast<label>(std::find(pot_.idList.begin(), pot_.idList.end(), w) - pot_.idList.begin());
        };
        if (zd->found("numberDensity")) {
            const double nd = zd->get<double>("numberDensity");
            if (nd < kVSmall) {
                log_ << "numberDensity too small, not filling zone " << zone.name << "\n";
                continue;
            }
            scale = std::pow(double(latticeIds.size()) / (shape.x * shape.y * shape.z * nd), (1.0 / 3.0));
        } else if (zd->found("massDensity")) {
            double unitCellMass = 0;
            for (const auto& w : latticeIds) unitCellMass += constProps(idOf(w)).mass;
            const double md = zd->get<double>("massDensity");
            if (md < kVSmall) {
                log_ << "massDensity too small, not filling zone " << zone.name << "\n";
                continue;
            }
            scale = std::pow(unitCellMass / (shape.x * shape.y * shape.z * md), (1.0 / 3.0));
        } else {
            throw std::runtime_error("mdInitialiseDict: massDensity or numberDensity not specified for zone " +
                                     zone.name);
        }
        shape = shape * scale;
        V anchor = readVec(*zd, "anchor");
        bool tethered = false;
        if (zd->found("tetherSiteIds")) tethered = !readWords(*zd, "tetherSiteIds").empty();
        const V angles = readVec(*zd, "orientationAngles");
        const double phi = angles.x * kPi / 180.0, theta = angles.y * kPi / 180.0, psi = angles.z * kPi / 180.0;
        const T R = eulerTensor(phi, theta, psi);
        V zMin{kVGreat, kVGreat, kVGreat}, zMax{-kVGreat, -kVGreat, -kVGreat};
        for (const label c : zone.labels) {
            const V cc = toMd(C[static_cast<std::size_t>(c)]);
            if (cc.x > zMax.x) zMax.x = cc.x;
            if (cc.x < zMin.x) zMin.x = cc.x;
            if (cc.y > zMax.y) zMax.y = cc.y;
            if (cc.y < zMin.y) zMin.y = cc.y;
            if (cc.z > zMax.z) zMax.z = cc.z;
            if (cc.z < zMin.z) zMin.z = cc.z;
        }
        const V zoneMid = 0.5 * (zMin + zMax);
        const V rel = dotTV(transpose(R), zoneMid - anchor);
        const V latticeMid{rel.x / shape.x, rel.y / shape.y, rel.z / shape.z};
        auto sgn = [](double s) { return s >= 0 ? 1.0 : -1.0; };
        const V latticeAnchor{double(static_cast<label>(latticeMid.x + 0.5 * sgn(latticeMid.x))),
                              double(static_cast<label>(latticeMid.y + 0.5 * sgn(latticeMid.y))),
                              double(static_cast<label>(latticeMid.z + 0.5 * sgn(latticeMid.z)))};
        anchor += dotTV(R, V{shape.x * latticeAnchor.x, shape.y * latticeAnchor.y, shape.z * latticeAnchor.z});

        bool partOfLayerInBounds = false;
        auto place = [&](label ux, label uy, label uz) {
            for (std::size_t p = 0; p < latticePositions.size(); ++p) {
                const label id = idOf(latticeIds[p]);
                const V lp = V{double(ux), double(uy), double(uz)} + latticePositions[p];
                const V gp = anchor + dotTV(R, V{shape.x * lp.x, shape.y * lp.y, shape.z * lp.z});
                partOfLayerInBounds = inBounds(gp);
                if (!partOfLayerInBounds) continue;
                // cellTree().findInside (TrackMesh::findCell matches its
                // choice for points on faces between cells).
                const label cell = mesh_.findCell(toVec3(gp), false);
                if (cell >= 0 && cellZone[static_cast<std::size_t>(cell)] == static_cast<label>(z))
                    createMolecule(gp, cell, id, tethered, temperature, bulkVelocity);
            }
        };
        label n = 0, totalZoneMols = 0, placedThisIteration = 0;
        while (placedThisIteration != 0 || totalZoneMols == 0) {
            const std::size_t sizeBefore = mols_.size();
            partOfLayerInBounds = false;
            if (n == 0) {
                place(0, 0, 0);
            } else {
                for (label uz = -n; uz <= n; uz += 2 * n)
                    for (label uy = -n; uy <= n; ++uy)
                        for (label ux = -n; ux <= n; ++ux) place(ux, uy, uz);
                for (label uz = -(n - 1); uz <= (n - 1); ++uz) {
                    for (label iR = 0; iR <= 2 * n - 1; ++iR) {
                        label ux = n, uy = -n + (iR + 1);
                        for (label iK = 0; iK < 4; ++iK) {
                            place(ux, uy, uz);
                            const label t = ux;
                            ux = -uy;
                            uy = t;
                        }
                    }
                }
            }
            if (totalZoneMols == 0 && !partOfLayerInBounds) {
                log_ << "A whole layer of unit cells was placed outside the bounds of the mesh, but no molecules "
                        "have been placed in zone '"
                     << zone.name << "'. Aborting filling this zone.\n";
                break;
            }
            placedThisIteration = static_cast<label>(mols_.size() - sizeBefore);
            totalZoneMols += placedThisIteration;
            ++n;
        }
    }
}

}  // namespace vela::lagrangian
