// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Volumetric B-splines morphing boxes of adjointOptimisationFoam (OpenFOAM
// v1912 NURBS3DVolume, cartesian) and deltaBoundary's face derivatives.
#include "vela/solvers/adjoint_parameterisation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::solvers::adjoint {

// ---- B-splines basis --------------------------------------------------------

BSplinesBasis::BSplinesBasis(label nCPs, label degree)
    : nCPs_(nCPs), degree_(degree), knots_(static_cast<std::size_t>(nCPs + degree + 1), scalar(0)) {
    if (degree_ > nCPs_ - 1)
        throw std::runtime_error("B-splines basis degree can be at most equal to the number of control points minus 1");
    // Clamped: degree+1 zeros, uniform interior knots, degree+1 ones.
    const label first = degree_ + 1;
    const label last = static_cast<label>(knots_.size()) - degree_ - 1;
    const label size = static_cast<label>(knots_.size()) - 2 * degree_ - 2;
    for (label k = 0; k < size; ++k) knots_[first + k] = scalar(k + 1) / scalar(size + 1);
    for (label k = 0; k < degree_ + 1; ++k) knots_[last + k] = scalar(1);
}

bool BSplinesBasis::inRange(scalar u, label i, label degree) const {
    const scalar lo = knots_[i], hi = knots_[i + degree + 1];
    return (u == scalar(1) && lo <= u && u <= hi) || (u != scalar(1) && lo <= u && u < hi);
}

scalar BSplinesBasis::value(label i, label degree, scalar u) const {
    scalar v = 0;
    if (!inRange(u, i, degree)) return v;
    if (degree == 0) {
        if (u >= knots_[i] && u < knots_[i + 1])
            v = 1;
        else if (u == 1 && knots_[i + 1] == 1)
            v = 1;
        return v;
    }
    const scalar d1 = knots_[i + degree] - knots_[i];
    const scalar d2 = knots_[i + degree + 1] - knots_[i + 1];
    if (d1 != 0) v += (u - knots_[i]) * value(i, degree - 1, u) / d1;
    if (d2 != 0) v += (knots_[i + degree + 1] - u) * value(i + 1, degree - 1, u) / d2;
    return v;
}

scalar BSplinesBasis::derivative(label i, label degree, scalar u) const {
    scalar d = 0;
    if (degree == 0 || !inRange(u, i, degree)) return d;
    const scalar d1 = knots_[i + degree] - knots_[i];
    const scalar d2 = knots_[i + degree + 1] - knots_[i + 1];
    if (d1 != 0) d += ((u - knots_[i]) * derivative(i, degree - 1, u) + value(i, degree - 1, u)) / d1;
    if (d2 != 0)
        d += ((knots_[i + degree + 1] - u) * derivative(i + 1, degree - 1, u) - value(i + 1, degree - 1, u)) / d2;
    return d;
}

// ---- morphing box -------------------------------------------------------------

VolBSplinesBox::VolBSplinesBox(const std::string& name, const io::Dictionary& d, const std::string& cpsFileDir,
                               const std::string& timeName)
    : name_(name),
      bu_(d.get<label>("nCPsU"), d.get<label>("degreeU")),
      bv_(d.get<label>("nCPsV"), d.get<label>("degreeV")),
      bw_(d.get<label>("nCPsW"), d.get<label>("degreeW")) {
    const std::string type = d.get<std::string>("type");
    if (type != "cartesian")
        io::refuse("NURBS3DVolume " + type, "morphing box " + name + " of type " + type + " (only cartesian)");
    maxIter_ = d.getOrDefault<label>("maxIterations", 10);
    tolerance_ = d.getOrDefault<scalar>("tolerance", 1e-10);
    nMaxBound_ = d.getOrDefault<scalar>("nMaxBoundIterations", 4);
    // OpenFOAM v2412 names (confineUMovement, confineUMinCPs, ...) with the
    // v1912 ones still read.
    const auto flag = [&](const char* key, const char* old) {
        return d.found(key) ? d.get<bool>(key) : d.getOrDefault<bool>(old, false);
    };
    const bool cX1 = flag("confineUMovement", "confineX1movement");
    const bool cX2 = flag("confineVMovement", "confineX2movement");
    const bool cX3 = flag("confineWMovement", "confineX3movement");
    const bool confineBoundary = d.getOrDefault<bool>("confineBoundaryControlPoints", true);
    using Slices = std::vector<std::array<bool, 3>>;
    const auto slices = [&](const char* key, const char* old) {
        return d.found(key) ? d.get<Slices>(key) : d.found(old) ? d.get<Slices>(old) : Slices{};
    };
    const Slices uMin = slices("confineUMinCPs", "boundUMinCPs"), uMax = slices("confineUMaxCPs", "boundUMaxCPs");
    const Slices vMin = slices("confineVMinCPs", "boundVMinCPs"), vMax = slices("confineVMaxCPs", "boundVMaxCPs");
    const Slices wMin = slices("confineWMinCPs", "boundWMinCPs"), wMax = slices("confineWMaxCPs", "boundWMaxCPs");
    (void)d.getOrDefault<bool>("readStoredData", true);
    const label nU = bu_.nCPs(), nV = bv_.nCPs(), nW = bw_.nCPs();
    if (static_cast<label>(uMin.size() + uMax.size()) >= nU || static_cast<label>(vMin.size() + vMax.size()) >= nV ||
        static_cast<label>(wMin.size() + wMax.size()) >= nW)
        throw std::runtime_error("morphing box " + name + ": number of control point slices kept frozen is invalid");

    const std::string def = d.get<std::string>("controlPointsDefinition");
    cps_.assign(static_cast<std::size_t>(nU * nV * nW), Vec3{});
    if (def == "axisAligned" || def == "transformBox") {
        const Vec3 lo = d.get<Vec3>("lowerCpBounds"), hi = d.get<Vec3>("upperCpBounds");
        for (label k = 0; k < nW; ++k)
            for (label j = 0; j < nV; ++j)
                for (label i = 0; i < nU; ++i)
                    cps_[cpId(i, j, k)] = (lo.x + scalar(i) / scalar(nU - 1) * (hi.x - lo.x)) * Vec3{1, 0, 0} +
                                          (lo.y + scalar(j) / scalar(nV - 1) * (hi.y - lo.y)) * Vec3{0, 1, 0} +
                                          (lo.z + scalar(k) / scalar(nW - 1) * (hi.z - lo.z)) * Vec3{0, 0, 1};
        if (def == "transformBox") {
            // v2412 transformBox: the axis-aligned lattice scaled per
            // component, rotated by Rz.Rx.Ry (angles in degrees), then
            // translated.
            const Vec3 position = d.get<Vec3>("translation");
            const Vec3 rot = d.get<Vec3>("rotation") * scalar(M_PI / 180.0);
            const Vec3 scale = d.get<Vec3>("scale");
            using M3 = std::array<std::array<scalar, 3>, 3>;
            const auto mul = [](const M3& a, const M3& b) {
                M3 c{};
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
                return c;
            };
            const scalar cx = std::cos(rot.x), sx = std::sin(rot.x), cy = std::cos(rot.y), sy = std::sin(rot.y),
                         cz = std::cos(rot.z), sz = std::sin(rot.z);
            const M3 Rx{{{1, 0, 0}, {0, cx, -sx}, {0, sx, cx}}};
            const M3 Ry{{{cy, 0, sy}, {0, 1, 0}, {-sy, 0, cy}}};
            const M3 Rz{{{cz, -sz, 0}, {sz, cz, 0}, {0, 0, 1}}};
            const M3 R = mul(mul(Rz, Rx), Ry);
            for (Vec3& c : cps_) {
                const Vec3 v{c.x * scale.x, c.y * scale.y, c.z * scale.z};
                c = Vec3{R[0][0] * v.x + R[0][1] * v.y + R[0][2] * v.z, R[1][0] * v.x + R[1][1] * v.y + R[1][2] * v.z,
                         R[2][0] * v.x + R[2][1] * v.y + R[2][2] * v.z} +
                    position;
            }
        }
    } else if (def == "fromFile") {
        const std::string path = cpsFileDir + "/" + name + "cpsBsplines" + timeName;
        const io::Dictionary f = io::readDictionary(path);
        const std::vector<Vec3> c = f.get<std::vector<Vec3>>("controlPoints");
        if (c.size() != cps_.size())
            throw std::runtime_error(path + ": number of control points does not agree with nCPsU*nCPsV*nCPsW");
        cps_ = c;
    } else {
        throw std::runtime_error("unknown controlPointsDefinition " + def +
                                 " (valid: axisAligned, fromFile, transformBox)");
    }

    // Active design variables: boundary control points, continuity slices,
    // confined directions.
    activeDV_.assign(3 * cps_.size(), 1);
    if (confineBoundary) {
        for (label k = 0; k < nW; k += nW - 1)
            for (label j = 0; j < nV; ++j)
                for (label i = 0; i < nU; ++i) confine(cpId(i, j, k));
        for (label k = 0; k < nW; ++k)
            for (label j = 0; j < nV; ++j)
                for (label i = 0; i < nU; i += nU - 1) confine(cpId(i, j, k));
        for (label k = 0; k < nW; ++k)
            for (label j = 0; j < nV; j += nV - 1)
                for (label i = 0; i < nU; ++i) confine(cpId(i, j, k));
    }
    const auto dirs = [](const std::array<bool, 3>& a) { return std::vector<bool>{a[0], a[1], a[2]}; };
    for (std::size_t s = 0; s < uMin.size(); ++s)
        for (label k = 0; k < nW; ++k)
            for (label j = 0; j < nV; ++j) confine(cpId(static_cast<label>(s), j, k), dirs(uMin[s]));
    for (std::size_t s = 0; s < uMax.size(); ++s)
        for (label k = 0; k < nW; ++k)
            for (label j = 0; j < nV; ++j) confine(cpId(nU - 1 - static_cast<label>(s), j, k), dirs(uMax[s]));
    for (std::size_t s = 0; s < vMin.size(); ++s)
        for (label k = 0; k < nW; ++k)
            for (label i = 0; i < nU; ++i) confine(cpId(i, static_cast<label>(s), k), dirs(vMin[s]));
    for (std::size_t s = 0; s < vMax.size(); ++s)
        for (label k = 0; k < nW; ++k)
            for (label i = 0; i < nU; ++i) confine(cpId(i, nV - 1 - static_cast<label>(s), k), dirs(vMax[s]));
    for (std::size_t s = 0; s < wMin.size(); ++s)
        for (label j = 0; j < nV; ++j)
            for (label i = 0; i < nU; ++i) confine(cpId(i, j, static_cast<label>(s)), dirs(wMin[s]));
    for (std::size_t s = 0; s < wMax.size(); ++s)
        for (label j = 0; j < nV; ++j)
            for (label i = 0; i < nU; ++i) confine(cpId(i, j, nW - 1 - static_cast<label>(s)), dirs(wMax[s]));
    for (std::size_t cp = 0; cp < cps_.size(); ++cp) {
        if (cX1) activeDV_[3 * cp] = 0;
        if (cX2) activeDV_[3 * cp + 1] = 0;
        if (cX3) activeDV_[3 * cp + 2] = 0;
    }
}

void VolBSplinesBox::confine(label cp) { activeDV_[3 * cp] = activeDV_[3 * cp + 1] = activeDV_[3 * cp + 2] = 0; }

void VolBSplinesBox::confine(label cp, const std::vector<bool>& dirs) {
    for (int c = 0; c < 3; ++c)
        if (dirs[c]) activeDV_[3 * cp + c] = 0;
}

void VolBSplinesBox::boundMovement(Vec3* mv) const {
    for (label cp = 0; cp < nCPs(); ++cp) {
        if (!activeDV_[3 * cp]) mv[cp].x = 0;
        if (!activeDV_[3 * cp + 1]) mv[cp].y = 0;
        if (!activeDV_[3 * cp + 2]) mv[cp].z = 0;
    }
}

// NURBS3DVolume::coordinates and volumeDerivativeU/V/W, with OpenFOAM's
// product order so that the Newton mapping onto the box rounds the same
// way: v2412 cp * basisU * (basisW * basisV), v1912 ((cp * basisU) *
// basisV) * basisW.
Vec3 VolBSplinesBox::coordinates(const Vec3& u) const {
    Vec3 x{};
    if (!io::v2412Dialect()) {
        for (label k = 0; k < bw_.nCPs(); ++k)
            for (label j = 0; j < bv_.nCPs(); ++j)
                for (label i = 0; i < bu_.nCPs(); ++i)
                    x += cps_[cpId(i, j, k)] * bu_.value(i, bu_.degree(), u.x) * bv_.value(j, bv_.degree(), u.y) *
                         bw_.value(k, bw_.degree(), u.z);
        return x;
    }
    for (label k = 0; k < bw_.nCPs(); ++k) {
        const scalar bw = bw_.value(k, bw_.degree(), u.z);
        for (label j = 0; j < bv_.nCPs(); ++j) {
            const scalar bvw = bw * bv_.value(j, bv_.degree(), u.y);
            for (label i = 0; i < bu_.nCPs(); ++i) x += cps_[cpId(i, j, k)] * bu_.value(i, bu_.degree(), u.x) * bvw;
        }
    }
    return x;
}

Tensor VolBSplinesBox::jacobian(const Vec3& u) const {
    Vec3 du{}, dv{}, dw{};
    const label nU = bu_.nCPs(), nV = bv_.nCPs(), nW = bw_.nCPs();
    const label pU = bu_.degree(), pV = bv_.degree(), pW = bw_.degree();
    if (!io::v2412Dialect()) {
        for (label k = 0; k < nW; ++k)
            for (label j = 0; j < nV; ++j)
                for (label i = 0; i < nU; ++i) {
                    const Vec3& c = cps_[cpId(i, j, k)];
                    const scalar bu = bu_.value(i, pU, u.x), bv = bv_.value(j, pV, u.y), bw = bw_.value(k, pW, u.z);
                    du += c * bu_.derivative(i, pU, u.x) * bv * bw;
                    dv += c * bu * bv_.derivative(j, pV, u.y) * bw;
                    dw += c * bu * bv * bw_.derivative(k, pW, u.z);
                }
        return Tensor{du.x, dv.x, dw.x, du.y, dv.y, dw.y, du.z, dv.z, dw.z};
    }
    for (label k = 0; k < nW; ++k) {
        const scalar bw = bw_.value(k, pW, u.z), dbw = bw_.derivative(k, pW, u.z);
        for (label j = 0; j < nV; ++j) {
            const scalar bvw = bw * bv_.value(j, pV, u.y);
            const scalar dvw = bw * bv_.derivative(j, pV, u.y);
            const scalar wvd = dbw * bv_.value(j, pV, u.y);
            for (label i = 0; i < nU; ++i) {
                const Vec3& c = cps_[cpId(i, j, k)];
                const scalar bu = bu_.value(i, pU, u.x);
                du += c * bu_.derivative(i, pU, u.x) * bvw;
                dv += c * bu * dvw;
                dw += c * bu * wvd;
            }
        }
    }
    return Tensor{du.x, dv.x, dw.x, du.y, dv.y, dw.y, du.z, dv.z, dw.z};
}

scalar VolBSplinesBox::cpDerivative(const Vec3& u, label cp) const {
    const label nU = bu_.nCPs(), nV = bv_.nCPs();
    const label k = cp / (nU * nV);
    const label j = (cp - k * nU * nV) / nU;
    const label i = cp - k * nU * nV - j * nU;
    return bu_.value(i, bu_.degree(), u.x) * bv_.value(j, bv_.degree(), u.y) * bw_.value(k, bw_.degree(), u.z);
}

namespace {
// NURBS3DVolume::bound: values below 0 become 1e-7 and values above 1
// become 0.999999 (not 0 and 1: a point on the box's face keeps being
// clipped, so it is dropped after nMaxBoundIterations); true when clipped.
bool boundParametric(Vec3& v) {
    constexpr scalar lo = scalar(1e-7), hi = scalar(0.999999);
    bool b = false;
    if (v.x < 0) v.x = lo, b = true;
    if (v.y < 0) v.y = lo, b = true;
    if (v.z < 0) v.z = lo, b = true;
    if (v.x > 1) v.x = hi, b = true;
    if (v.y > 1) v.y = hi, b = true;
    if (v.z > 1) v.z = hi, b = true;
    return b;
}
}  // namespace

void VolBSplinesBox::computeParametricCoordinates(const std::vector<Vec3>& points, const std::vector<Vec3>* stored,
                                                  std::ostream& log, const NumberFormat& num) {
    const label np = static_cast<label>(points.size());
    scalar lo[3], hi[3];
    for (int c = 0; c < 3; ++c) {
        lo[c] = std::numeric_limits<scalar>::max();
        hi[c] = -std::numeric_limits<scalar>::max();
        for (const Vec3& p : cps_) {
            const scalar v = c == 0 ? p.x : (c == 1 ? p.y : p.z);
            lo[c] = std::min(lo[c], v);
            hi[c] = std::max(hi[c], v);
        }
    }
    log << "Control Points bounds \n\tX1 : (" << num(lo[0]) << " " << num(hi[0]) << ")\n\tX2 : (" << num(lo[1]) << " "
        << num(hi[1]) << ")\n\tX3 : (" << num(lo[2]) << " " << num(hi[2]) << ")\n\n";
    map_.clear();
    reverseMap_.assign(static_cast<std::size_t>(np), -1);
    for (label p = 0; p < np; ++p) {
        const Vec3& x = points[p];
        if (x.x >= lo[0] && x.x <= hi[0] && x.y >= lo[1] && x.y <= hi[1] && x.z >= lo[2] && x.z <= hi[2]) {
            reverseMap_[p] = static_cast<label>(map_.size());
            map_.push_back(p);
        }
    }
    log << "Initially found " << map_.size() << " points inside control boxes\n";
    paramCoords_.assign(static_cast<std::size_t>(np), Vec3{});

    if (stored) {
        log << "Reading parametric coordinates from file\n";
        std::vector<label> actual;
        for (label p : map_) {
            const Vec3& s = (*stored)[p];
            paramCoords_[p] = s;
            if (!(s.x == 0 && s.y == 0 && s.z == 0)) {
                reverseMap_[p] = static_cast<label>(actual.size());
                actual.push_back(p);
            } else {
                reverseMap_[p] = -1;
            }
        }
        map_ = actual;
        log << "Read non-zero parametric coordinates for " << map_.size() << " points\n";
        return;
    }

    const scalar ox = 1. / (hi[0] - lo[0]), oy = 1. / (hi[1] - lo[1]), oz = 1. / (hi[2] - lo[2]);
    const label n = static_cast<label>(map_.size());
    for (label i = 0; i < n; ++i) {
        const Vec3& x = points[map_[i]];
        paramCoords_[map_[i]] = Vec3{(x.x - lo[0]) * ox, (x.y - lo[1]) * oy, (x.z - lo[2]) * oz};
    }
    std::vector<char> dropped(static_cast<std::size_t>(n), 0);
    label nDropped = 0, maxIterNeeded = 0;
    log << "Mapping of mesh points to parametric space for box " << name_ << " ...\n";
    for (label i = 0; i < n; ++i) {
        const Vec3& target = points[map_[i]];
        Vec3& u = paramCoords_[map_[i]];
        Vec3 x = coordinates(u);
        label iter = 0, nBound = 0;
        Vec3 res{std::numeric_limits<scalar>::max(), std::numeric_limits<scalar>::max(),
                 std::numeric_limits<scalar>::max()};
        do {
            u += dot(inv(jacobian(u)), target - x);
            if (boundParametric(u)) ++nBound;
            if (nBound > nMaxBound_) {
                dropped[i] = 1;
                ++nDropped;
                break;
            }
            x = coordinates(u);
            const Vec3 r = target - x;
            res = Vec3{std::abs(r.x), std::abs(r.y), std::abs(r.z)};
        } while (iter++ < maxIter_ && (res.x > tolerance_ || res.y > tolerance_ || res.z > tolerance_));
        if (iter > maxIter_)
            log << "--> VelaCFD warning: mapping to parametric space for point " << i << " failed (residual "
                << num(std::max({res.x, res.y, res.z})) << ")\n";
        maxIterNeeded = std::max(maxIterNeeded, iter);
    }
    std::vector<label> kept;
    kept.reserve(static_cast<std::size_t>(n - nDropped));
    for (label i = 0; i < n; ++i) {
        const label p = map_[i];
        if (!dropped[i]) {
            reverseMap_[p] = static_cast<label>(kept.size());
            kept.push_back(p);
        } else {
            paramCoords_[p] = Vec3{};
            reverseMap_[p] = -1;
        }
    }
    map_ = kept;
    log << "Found " << nDropped << " to discard from morphing boxes\n";
    log << "Keeping " << map_.size() << " parameterized points in boxes\n";
    scalar maxDiff = -std::numeric_limits<scalar>::max();
    for (label p : map_) maxDiff = std::max(maxDiff, mag(coordinates(paramCoords_[p]) - points[p]));
    log << "\tMax iterations per point needed to compute parametric coordinates : " << maxIterNeeded << "\n";
    log << "\tMax difference between original mesh points and parameterized ones " << num(maxDiff) << "\n";
}

std::string VolBSplinesBox::cpsCsv(const NumberFormat& num, bool activeFlags) const {
    std::ostringstream s;
    s << "\"Points : 0\", \"Points : 1\", \"Points : 2\",\"u\", \"v\", \"w\",\"active : 0\", \"active : 1\", "
         "\"active : 2\"\n";
    const label nU = bu_.nCPs(), nV = bv_.nCPs();
    for (label cp = 0; cp < nCPs(); ++cp) {
        const label k = cp / (nU * nV);
        const label j = (cp - k * nU * nV) / nU;
        const label i = cp - k * nU * nV - j * nU;
        s << num(cps_[cp].x) << ", " << num(cps_[cp].y) << ", " << num(cps_[cp].z) << ", " << i << ", " << j << ", "
          << k << ", " << int(activeFlags && activeDV_[3 * cp]) << ", " << int(activeFlags && activeDV_[3 * cp + 1])
          << ", " << int(activeFlags && activeDV_[3 * cp + 2]) << "\n";
    }
    return s.str();
}

// ---- deltaBoundary ------------------------------------------------------------

namespace {
// Columns of T crossed with v (deltaBoundary::tensorCrossVector).
Tensor tensorCrossVector(const Tensor& T, const Vec3& v) {
    const Vec3 r1 = cross(Vec3{T.xx, T.yx, T.zx}, v);
    const Vec3 r2 = cross(Vec3{T.xy, T.yy, T.zy}, v);
    const Vec3 r3 = cross(Vec3{T.xz, T.yz, T.zz}, v);
    return {r1.x, r2.x, r3.x, r1.y, r2.y, r3.y, r1.z, r2.z, r3.z};
}
}  // namespace

void faceCentreAndAreaDerivatives(const std::vector<Vec3>& p, const std::vector<Tensor>& pd, Tensor& dCf, Tensor& dSf,
                                  Tensor& dnf) {
    const std::size_t n = p.size();
    Vec3 fAreas;
    Tensor fAreas_d{};
    if (n == 3) {
        fAreas = scalar(0.5) * cross(p[1] - p[0], p[2] - p[0]);
        dCf = (scalar(1) / 3) * (pd[0] + pd[1] + pd[2]);
        fAreas_d = scalar(0.5) * tensorCrossVector(pd[1] - pd[0], p[2] - p[0]) -
                   scalar(0.5) * tensorCrossVector(pd[2] - pd[0], p[1] - p[0]);
    } else {
        Vec3 sumN{};
        Tensor sumN_d{};
        scalar sumA = 0;
        Vec3 sumA_d{};
        Vec3 sumAc{};
        Tensor sumAc_d{};
        Vec3 fCentre = p[0];
        Tensor fCentre_d = pd[0];
        for (std::size_t i = 1; i < n; ++i) {
            fCentre += p[i];
            fCentre_d += pd[i];
        }
        fCentre = fCentre / scalar(n);
        fCentre_d = fCentre_d / scalar(n);
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3& next = p[(i + 1) % n];
            const Tensor& next_d = pd[(i + 1) % n];
            const Vec3 c = p[i] + next + fCentre;
            const Tensor c_d = pd[i] + next_d + fCentre_d;
            const Vec3 nn = cross(next - p[i], fCentre - p[i]);
            const Tensor n_d =
                tensorCrossVector(next_d - pd[i], fCentre - p[i]) - tensorCrossVector(fCentre_d - pd[i], next - p[i]);
            const scalar a = mag(nn);
            if (a < scalar(1e-300)) continue;
            const Vec3 a_d = dot(nn, n_d) / a;
            sumN += nn;
            sumN_d += n_d;
            sumA += a;
            sumA_d += a_d;
            sumAc += a * c;
            sumAc_d += outer(c, a_d) + a * c_d;
        }
        fAreas = scalar(0.5) * sumN;
        dCf = (scalar(1) / 3) * (sumAc_d / sumA - outer(sumAc, sumA_d) / (sumA * sumA));
        fAreas_d = scalar(0.5) * sumN_d;
    }
    const scalar ds = mag(fAreas);
    dSf = fAreas_d;
    dnf = fAreas_d / ds - outer(fAreas, dot(fAreas, fAreas_d)) / ds / ds / ds;
}

// ---- output files -----------------------------------------------------------

void writeControlPoints(const std::string& caseDir, const VolBSplinesBox& box, const std::string& timeName,
                        const NumberFormat& num, const io::WriteOptions& o, bool initial) {
    if (!parallel::master()) return;
    const std::string cpsDir = caseDir + "/constant/controlPoints";
    std::filesystem::create_directories(caseDir + "/optimisation/controlPoints");
    const std::string file = box.name() + "cpsBsplines" + timeName;
    // v2412 writes the initial csv before it determines the active
    // design variables: zeros in the active columns.
    std::string csv = box.cpsCsv(num, !(initial && io::v2412Dialect()));
    if (io::v2412Dialect()) {
        // v2412: i, j, k columns; the control points go to
        // <time>/uniform/volumetricBSplines with each time directory.
        const std::string uvw = "\"u\", \"v\", \"w\"";
        const std::size_t at = csv.find(uvw);
        if (at != std::string::npos) csv.replace(at, uvw.size(), "\"i\", \"j\", \"k\"");
        io::writeFileContents(caseDir + "/optimisation/controlPoints/" + file + ".csv", csv, false);
        return;
    }
    io::writeFileContents(caseDir + "/optimisation/controlPoints/" + file + ".csv", csv, false);
    std::filesystem::create_directories(cpsDir);
    std::string out = io::fileHeader("dictionary", "constant/controlPoints", file, o);
    out += "controlPoints   " + std::to_string(box.nCPs()) + " (";
    for (const Vec3& c : box.controlPoints()) out += " ( " + num(c.x) + " " + num(c.y) + " " + num(c.z) + " )";
    out += " );\n" + io::fileFooter();
    io::writeFileContents(cpsDir + "/" + file, out, o.compress);
}

void writePointField(const std::string& timeDir, const std::string& timeName, const std::string& name,
                     const std::vector<double>& values, int nComponents,
                     const std::vector<std::pair<std::string, std::string>>& patches, const io::WriteOptions& o) {
    const bool vec = nComponents == 3;
    std::string out = io::fileHeader(vec ? "pointVectorField" : "pointScalarField", timeName, name, o);
    out += std::string("dimensions      [0 0 0 0 0 0 0];\n\n\ninternalField   nonuniform List<") +
           (vec ? "vector" : "scalar") + "> \n";
    io::appendScalarList(out, values.data(), values.size() / static_cast<std::size_t>(nComponents), nComponents, o);
    out += ";\n\nboundaryField\n{\n";
    for (const auto& [pname, ptype] : patches)
        out += "    " + pname + "\n    {\n        type            " +
               std::string(ptype == "empty" ? "empty" : "calculated") + ";\n    }\n";
    out += "}\n\n\n" + io::fileFooter();
    io::writeFileContents(timeDir + "/" + name, out, o.compress);
}

void faceCentreAndAreaDerivatives(const std::vector<Vec3>& p, const std::vector<Vec3>& pd, Vec3& dCf, Vec3& dSf,
                                  Vec3& dnf) {
    const std::size_t n = p.size();
    Vec3 fAreas, fAreas_d;
    if (n == 3) {
        fAreas = scalar(0.5) * cross(p[1] - p[0], p[2] - p[0]);
        dCf = (scalar(1) / 3) * (pd[0] + pd[1] + pd[2]);
        fAreas_d = scalar(0.5) * cross(pd[1] - pd[0], p[2] - p[0]) + scalar(0.5) * cross(p[1] - p[0], pd[2] - pd[0]);
    } else {
        Vec3 sumN{}, sumN_d{}, sumAc{}, sumAc_d{};
        scalar sumA = 0, sumA_d = 0;
        Vec3 fCentre = p[0], fCentre_d = pd[0];
        for (std::size_t i = 1; i < n; ++i) {
            fCentre += p[i];
            fCentre_d += pd[i];
        }
        fCentre = fCentre / scalar(n);
        fCentre_d = fCentre_d / scalar(n);
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3& next = p[(i + 1) % n];
            const Vec3& next_d = pd[(i + 1) % n];
            const Vec3 c = p[i] + next + fCentre;
            const Vec3 c_d = pd[i] + next_d + fCentre_d;
            const Vec3 nn = cross(next - p[i], fCentre - p[i]);
            const Vec3 n_d = cross(next_d - pd[i], fCentre - p[i]) + cross(next - p[i], fCentre_d - pd[i]);
            const scalar a = mag(nn);
            if (a < scalar(1e-300)) continue;
            const scalar a_d = dot(nn, n_d) / mag(nn);
            sumN += nn;
            sumN_d += n_d;
            sumA += a;
            sumA_d += a_d;
            sumAc += a * c;
            sumAc_d += a_d * c + a * c_d;
        }
        fAreas = scalar(0.5) * sumN;
        dCf = (scalar(1) / 3) * (sumAc_d * sumA - sumAc * sumA_d) / sumA / sumA;
        fAreas_d = scalar(0.5) * sumN_d;
    }
    const scalar ds = mag(fAreas);
    dSf = fAreas_d;
    dnf = fAreas_d / ds - (fAreas * dot(fAreas, fAreas_d)) / ds / ds / ds;
}

}  // namespace vela::solvers::adjoint
