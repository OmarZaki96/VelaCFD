// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

// propellerInfo (OpenFOAM v2412): propeller performance (advance, thrust
// and torque coefficients, open-water efficiency) from the forces on the
// propeller patches, and the wake sampled on a disk normal to the axis.
//
// The v2412 behaviour this follows:
// - A cylindrical coordinate system at `origin` about `axis` (both from
//   the dictionary, rotationMode specified), its angle measured from
//   `alphaAxis`, by default axis ^ (the global axis least aligned with
//   axis, the first of equals). The forces and moments are taken about
//   `origin` (the moment is not about CofR).
// - J = -URef/|n|/D, KT = (F.e3)/(rhoInf n^2 D^4),
//   KQ = -sign(n)(M.e3)/(rhoInf n^2 D^5), eta0 = KT J/(2 pi KQ), with
//   v2412's ROOTVSMALL guards; written every execution.
// - The disk: nRadial+1 rings of nTheta points from r1 to r2 (the origin
//   alone when r1 < SMALL), quads between rings. Each point takes the cell
//   that holds it among the cells with a point in the disk's bounding box
//   grown by 5% of its diagonal; points outside the mesh are left out.
// - Values are cell values (interpolationScheme cell: the entry at the top
//   level of the dictionary; the sampleDisk entry is never read).
// - The velocity is converted to the cylindrical frame as a position is
//   (v2412's localVector: (hypot, atan2, axial)), so "Utheta" is an angle.
// - Every execution sets the result UzMean, the area-weighted mean axial
//   velocity on the disk; URef may be functionObjectValue reading it back.
// - At write times: wake.dat, axialWake.dat and surfaces/<time>/disk.vtp
//   (with surfaceWriter vtk).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "types.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/notices.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vtp_surface.hpp"

namespace vela::functionObjects {

namespace {

constexpr double kSmall = 1e-15;
constexpr double kRootSmall = 3.1622776601683794e-08;  // sqrt(SMALL)
constexpr double kRootVSmall = 1e-150;
constexpr double kPi = 3.14159265358979323846;

struct V3 {
    double x = 0, y = 0, z = 0;
};

V3 operator-(const V3& a, const V3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
double dot3(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V3 cross3(const V3& a, const V3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag3(const V3& a) { return std::sqrt(dot3(a, a)); }
// Vector::normalise: zero below ROOTVSMALL, otherwise divided by its length.
V3 normalised(const V3& a) {
    const double s = mag3(a);
    if (s < kRootVSmall) return {};
    return {a.x / s, a.y / s, a.z / s};
}
V3 toV3(const Vec3& v) { return {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)}; }
Vec3 toVec3(const V3& v) { return Vec3{static_cast<scalar>(v.x), static_cast<scalar>(v.y), static_cast<scalar>(v.z)}; }

// coordSystem::cylindrical(origin, axis, alphaAxis): rotation columns
// (e1, e2, e3) = (alphaAxis less its axial part, e3 ^ e1, axis), as
// coordinateRotations::axes::rotation(axis, alphaAxis, E3_E1).
struct Cylindrical {
    V3 origin, c0, c1, c2;

    Cylindrical() = default;
    Cylindrical(const V3& o, const V3& axis, const V3& alphaAxis) : origin(o) {
        const double m1 = mag3(axis);
        if (m1 < kRootVSmall) throw std::runtime_error("propellerInfo: the axis has zero length");
        const V3 ax1{axis.x / m1, axis.y / m1, axis.z / m1};
        V3 ax2 = alphaAxis;
        const double d = dot3(ax2, ax1);
        ax2 = V3{ax2.x - d * ax1.x, ax2.y - d * ax1.y, ax2.z - d * ax1.z};
        const double m2 = mag3(ax2);
        if (m2 < kSmall) throw std::runtime_error("propellerInfo: axis and alphaAxis are co-linear");
        ax2 = V3{ax2.x / m2, ax2.y / m2, ax2.z / m2};
        c0 = ax2;
        c1 = cross3(ax1, ax2);
        c2 = ax1;
    }
    // R & v (rows of R are (c0.x c1.x c2.x), ...).
    V3 transform(const V3& v) const {
        return {c0.x * v.x + c1.x * v.y + c2.x * v.z, c0.y * v.x + c1.y * v.y + c2.y * v.z,
                c0.z * v.x + c1.z * v.y + c2.z * v.z};
    }
    // R.T() & v.
    V3 invTransform(const V3& v) const {
        return {c0.x * v.x + c0.y * v.y + c0.z * v.z, c1.x * v.x + c1.y * v.y + c1.z * v.z,
                c2.x * v.x + c2.y * v.y + c2.z * v.z};
    }
    static V3 fromCartesian(const V3& v) { return {std::hypot(v.x, v.y), std::atan2(v.y, v.x), v.z}; }
    static V3 toCartesian(const V3& v) { return {v.x * std::cos(v.y), v.x * std::sin(v.y), v.z}; }
    V3 globalPosition(const V3& local) const {
        const V3 t = transform(toCartesian(local));
        return {t.x + origin.x, t.y + origin.y, t.z + origin.z};
    }
    V3 localPosition(const V3& global) const { return fromCartesian(invTransform(global - origin)); }
    V3 localVector(const V3& global) const { return fromCartesian(invTransform(global)); }
    const V3& e3() const { return c2; }
};

class PropellerInfo : public FunctionObject {
public:
    PropellerInfo(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "propellerInfo"; }
    void execute() override;
    void write() override;
    std::string resultsEntry() const override;

private:
    void initialise();
    void findDiskCells();
    Vec3 cellCentre(const PolyMesh& mesh, label c) const;
    std::vector<V3> sampleU() const;  // cell values at the disk points (nanValue outside)
    double meanDisk(const std::vector<V3>& Ur) const;
    V3 areaNormal(const std::vector<label>& f) const;
    double URef() const;
    void setResult(const std::string& key, double v);
    std::string fmt(double v) const;
    std::string fmt(const V3& v) const;

    std::vector<label> patches_;
    scalar rhoInf_ = 1;
    double radius_ = 0, n_ = 0, nanValue_ = -1e300;
    V3 origin_, axis_, alphaAxis_;
    bool alphaAxisGiven_ = false;
    bool writePerformance_ = false, writeWake_ = false, vtk_ = false;
    double r1_ = 0, r2_ = 0;
    label nTheta_ = 0, nRadial_ = 0;
    // URef: a Function1, or functionObjectValue (another object's result).
    std::unique_ptr<fv::Function1<scalar>> URef_;
    std::string URefObject_, URefResult_;
    bool URefHasDefault_ = false;
    double URefDefault_ = 0;

    bool initialised_ = false;
    Cylindrical cs_;
    std::vector<V3> points_;
    std::vector<std::vector<label>> faces_;
    std::vector<label> cellIds_;
    std::vector<char> mask_;
    std::unique_ptr<MeshGeometry> geometry_;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh_;
    std::unique_ptr<PatchForces> forces_;
    DatFile *perfFile_ = nullptr, *wakeFile_ = nullptr, *axialWakeFile_ = nullptr;
    int precision_ = 6;  // the tables' writePrecision
    std::vector<std::pair<std::string, double>> state_;
};

PropellerInfo::PropellerInfo(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string scope = "functions/" + name_;
    if (parallel::nRanks() > 1) io::refuse("functionObjects", scope + ": propellerInfo in a decomposed run");
    patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"), true);
    if (dict.getOrDefault<bool>("directForceDensity", false))
        io::refuse("functionObjects", scope + ": propellerInfo with directForceDensity");
    if (dict.getOrDefault<bool>("porosity", false))
        io::refuse("functionObjects", scope + ": propellerInfo with porosity");
    if (dict.getOrDefault<scalar>("pRef", 0) != 0)
        io::refuse("functionObjects", scope + ": propellerInfo with a non-zero pRef");
    for (const char* key : {"p", "U"}) {
        if (dict.getOrDefault<std::string>(key, key) != key)
            io::refuse("functionObjects", scope + ": propellerInfo with " + key + " other than " + key);
    }
    if (dict.getOrDefault<std::string>("rho", "rho") != "rhoInf" || host.compressible())
        io::refuse("functionObjects",
                   scope + ": propellerInfo is supported for incompressible solvers with rho rhoInf only");
    rhoInf_ = dict.get<scalar>("rhoInf");
    // forces reads these; propellerInfo then takes the moments about origin.
    for (const char* key : {"CofR", "coordinateSystem", "libs"}) {
        if (const io::Entry* e = dict.findEntry(key)) e->markUsed();
    }

    radius_ = dict.get<scalar>("radius");
    const std::string mode = dict.get<std::string>("rotationMode");
    if (mode != "specified") io::refuse("functionObjects", scope + ": propellerInfo rotationMode " + mode);
    origin_ = toV3(dict.get<Vec3>("origin"));
    axis_ = normalised(toV3(dict.get<Vec3>("axis")));
    n_ = dict.get<scalar>("n");
    if (const io::Entry* e = dict.findEntry("alphaAxis")) {
        (void)e;
        alphaAxis_ = toV3(dict.get<Vec3>("alphaAxis"));
        alphaAxisGiven_ = true;
    }

    // URef
    const io::TokenList& ut = dict.lookupStream("URef");
    if (!ut.empty() && ut[0].isWord("functionObjectValue")) {
        const io::Dictionary* c = dict.findDict("URefCoeffs");
        const io::Dictionary& cd = c ? *c : dict;
        URefObject_ = cd.get<std::string>("functionObject");
        URefResult_ = cd.get<std::string>("functionObjectResult");
        if (cd.findEntry("defaultValue")) {
            URefDefault_ = cd.get<scalar>("defaultValue");
            URefHasDefault_ = true;
        }
    } else {
        URef_ = fv::Function1<scalar>::New("URef", dict);
    }

    writePerformance_ = dict.get<bool>("writePropellerPerformance");
    writeWake_ = dict.get<bool>("writeWakeFields");
    if (writeWake_) {
        const std::string scheme = dict.getOrDefault<std::string>("interpolationScheme", "cell");
        if (scheme != "cell")
            io::refuse("functionObjects",
                       scope + "/interpolationScheme: propellerInfo with " + scheme + " interpolation (only cell)");
        nanValue_ = dict.getOrDefault<scalar>("nanValue", static_cast<scalar>(-1e300));
        const io::Dictionary& sd = dict.subDict("sampleDisk");
        r1_ = sd.get<scalar>("r1");
        r2_ = sd.get<scalar>("r2");
        nTheta_ = sd.get<label>("nTheta");
        nRadial_ = sd.get<label>("nRadial");
        if (nTheta_ < 1 || nRadial_ < 1)
            throw std::runtime_error(scope + "/sampleDisk: nTheta and nRadial must be positive");
        if (sd.findEntry("surfaceWriter")) {
            const std::string w = sd.get<std::string>("surfaceWriter");
            if (w != "vtk") io::refuse("functionObjects", scope + "/sampleDisk: surfaceWriter " + w);
            if (sd.findEntry("writeOptions"))
                io::refuse("functionObjects", scope + "/sampleDisk: surfaceWriter writeOptions");
            vtk_ = true;
        }
        // v2412 never reads these.
        for (const char* key : {"interpolationScheme", "errorOnPointNotFound"}) {
            if (const io::Entry* e = sd.findEntry(key)) e->markUsed();
        }
    } else if (const io::Entry* e = dict.findEntry("sampleDisk")) {
        e->markUsed();
        for (const io::Entry* s : e->dict().entries()) s->markUsed();
    }

    forces_ = std::make_unique<PatchForces>(host_, patches_, "rhoInf", rhoInf_, nullptr);
}

std::string PropellerInfo::fmt(double v) const {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*e", precision_, v);
    return buf;
}

std::string PropellerInfo::fmt(const V3& v) const { return "(" + fmt(v.x) + " " + fmt(v.y) + " " + fmt(v.z) + ")"; }

void PropellerInfo::initialise() {
    V3 alpha = alphaAxis_;
    if (!alphaAxisGiven_) {
        V3 cand;
        double minDot = 1e300;
        for (int d = 0; d < 3; ++d) {
            V3 t;
            (d == 0 ? t.x : d == 1 ? t.y : t.z) = 1;
            const double dp = std::fabs(dot3(t, axis_));
            if (dp < minDot) {
                minDot = dp;
                cand = t;
            }
        }
        alpha = cross3(axis_, cand);
    }
    alpha = normalised(alpha);
    cs_ = Cylindrical(origin_, axis_, alpha);
    if (!writeWake_) return;

    // The disk.
    const label nPoint = nRadial_ * nTheta_ + (r1_ < kSmall ? 1 : nTheta_);
    points_.clear();
    points_.reserve(static_cast<std::size_t>(nPoint));
    for (label ri = 0; ri <= nRadial_; ++ri) {
        if (r1_ < kSmall && ri == 0) {
            points_.push_back(cs_.origin);
            continue;
        }
        const double r = r1_ + ri * (r2_ - r1_) / nRadial_;
        for (label i = 0; i < nTheta_; ++i) {
            points_.push_back(cs_.globalPosition(V3{r, (i / double(nTheta_)) * (2 * kPi), 0}));
        }
    }
    // UList::fcIndex: the next index, cyclically (fcIndex(-1) is 0).
    const auto fc = [this](label i) { return i == nTheta_ - 1 ? label(0) : i + 1; };
    faces_.clear();
    label pointOffset0 = 0, radiusOffset = 0;
    for (label ri = 0; ri < nRadial_; ++ri) {
        if (r1_ < kSmall && ri == 0) {
            radiusOffset = 1;
            pointOffset0 = 1;
            for (label t = 1; t <= nTheta_; ++t) faces_.push_back({0, t, 1 + fc(t - 1)});
        } else {
            for (label t = 0; t < nTheta_; ++t) {
                const label off = pointOffset0 + (ri - radiusOffset) * nTheta_;
                faces_.push_back({off + fc(t - 1), off + fc(t), off + nTheta_ + fc(t), off + nTheta_ + fc(t - 1)});
            }
        }
    }
    findDiskCells();
}

// computeGeometry's centre of one cell: pyramids from its faces (owned
// faces, then neighboured faces, each in face order) to the average of the
// face centres.
Vec3 PropellerInfo::cellCentre(const PolyMesh& mesh, label c) const {
    const auto& co = trackMesh_->cellOffsets();
    const auto& cf = trackMesh_->cellFaces();
    std::vector<label> own, nei;
    for (label k = co[static_cast<std::size_t>(c)]; k < co[static_cast<std::size_t>(c) + 1]; ++k) {
        const label f = cf[static_cast<std::size_t>(k)];
        (mesh.owner[static_cast<std::size_t>(f)] == c ? own : nei).push_back(f);
    }
    std::sort(own.begin(), own.end());
    std::sort(nei.begin(), nei.end());
    std::vector<Vec3> Cf, Sf;
    for (const auto* list : {&own, &nei}) {
        for (const label f : *list) {
            Vec3 x, a;
            faceCentreAndArea(mesh, f, x, a);
            Cf.push_back(x);
            Sf.push_back(a);
        }
    }
    Vec3 est{};
    for (const Vec3& x : Cf) est += x;
    est /= scalar(std::max<std::size_t>(Cf.size(), 1));
    Vec3 cc{};
    scalar vol = 0;
    for (std::size_t k = 0; k < Cf.size(); ++k) {
        const scalar pyr = k < own.size() ? dot(Sf[k], Cf[k] - est) : dot(Sf[k], est - Cf[k]);
        cc += pyr * (scalar(0.75) * Cf[k] + scalar(0.25) * est);
        vol += pyr;
    }
    const scalar vSmall = std::numeric_limits<scalar>::min() * 1e3;
    return std::abs(vol) > vSmall ? cc / vol : est;
}

void PropellerInfo::findDiskCells() {
    const PolyMesh& mesh = host_.polyMesh();
    // The tet base points are found once and kept when the mesh moves (as
    // v2412's polyMesh::tetBasePtIs); the cell centres follow the points.
    bool fresh = false;
    if (!trackMesh_) {
        geometry_ = std::make_unique<MeshGeometry>(computeGeometry(mesh));
        trackMesh_ = std::make_unique<lagrangian::TrackMesh>(mesh, *geometry_);
        fresh = true;
    }
    // Bounding box of the disk points, grown by 5% of its diagonal.
    V3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (const V3& p : points_) {
        lo = V3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = V3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    const double g = 0.05 * mag3(hi - lo);
    lo = V3{lo.x - g, lo.y - g, lo.z - g};
    hi = V3{hi.x + g, hi.y + g, hi.z + g};
    const auto inBox = [&](const Vec3& q) {
        return lo.x <= q.x && q.x <= hi.x && lo.y <= q.y && q.y <= hi.y && lo.z <= q.z && q.z <= hi.z;
    };
    const auto& co = trackMesh_->cellOffsets();
    const auto& cf = trackMesh_->cellFaces();
    std::vector<label> candidates;
    for (label c = 0; c < mesh.nCells; ++c) {
        bool found = false;
        for (label k = co[static_cast<std::size_t>(c)]; k < co[static_cast<std::size_t>(c) + 1] && !found; ++k) {
            const label f = cf[static_cast<std::size_t>(k)];
            const label* fv = mesh.face(f);
            for (label j = 0; j < mesh.faceSize(f); ++j) {
                if (inBox(mesh.points[static_cast<std::size_t>(fv[j])])) {
                    found = true;
                    break;
                }
            }
        }
        if (found) candidates.push_back(c);
    }
    // After a move only the candidates' centres are needed (computed as
    // computeGeometry does; with cyclicACMI the whole geometry, for the
    // face area scaling).
    if (!fresh) {
        bool acmi = false;
        for (const auto& pp : mesh.patches) acmi = acmi || pp.type == "cyclicACMI";
        if (acmi) {
            *geometry_ = computeGeometry(mesh);
        } else {
            for (const label c : candidates) geometry_->cellCentres[static_cast<std::size_t>(c)] = cellCentre(mesh, c);
        }
    }
    // Each candidate's bounding box (its points and centre, grown a little
    // for the tet test's tolerance) rules out most cells before the tets
    // are tried; the first holding cell in index order is kept.
    std::vector<V3> cLo(candidates.size()), cHi(candidates.size());
    for (std::size_t k = 0; k < candidates.size(); ++k) {
        const label c = candidates[k];
        V3 l = toV3(geometry_->cellCentres[static_cast<std::size_t>(c)]), h = l;
        for (label m = co[static_cast<std::size_t>(c)]; m < co[static_cast<std::size_t>(c) + 1]; ++m) {
            const label f = cf[static_cast<std::size_t>(m)];
            const label* fv = mesh.face(f);
            for (label j = 0; j < mesh.faceSize(f); ++j) {
                const V3 q = toV3(mesh.points[static_cast<std::size_t>(fv[j])]);
                l = V3{std::min(l.x, q.x), std::min(l.y, q.y), std::min(l.z, q.z)};
                h = V3{std::max(h.x, q.x), std::max(h.y, q.y), std::max(h.z, q.z)};
            }
        }
        const double e = 1e-9 * mag3(h - l) + 1e-12;
        cLo[k] = V3{l.x - e, l.y - e, l.z - e};
        cHi[k] = V3{h.x + e, h.y + e, h.z + e};
    }
    // v2412 resizes the cell list without clearing it: a point not found
    // now keeps the cell it had (its value is still sampled there for the
    // vtk surface), while the mask leaves it out of the means and tables.
    cellIds_.resize(points_.size(), -1);
    mask_.assign(points_.size(), 0);
    for (std::size_t i = 0; i < points_.size(); ++i) {
        const Vec3 p = toVec3(points_[i]);
        const V3& q = points_[i];
        for (std::size_t k = 0; k < candidates.size(); ++k) {
            if (q.x < cLo[k].x || q.x > cHi[k].x || q.y < cLo[k].y || q.y > cHi[k].y || q.z < cLo[k].z ||
                q.z > cHi[k].z)
                continue;
            const label c = candidates[k];
            if (trackMesh_->insideCellTets(c, p)) {
                cellIds_[i] = c;
                mask_[i] = 1;
                break;
            }
        }
    }
}

std::vector<V3> PropellerInfo::sampleU() const {
    const std::vector<Vec3> U = host_.U().internalToHost();
    std::vector<V3> out(points_.size(), V3{nanValue_, nanValue_, nanValue_});
    for (std::size_t i = 0; i < points_.size(); ++i) {
        if (cellIds_[i] >= 0) out[i] = toV3(U[static_cast<std::size_t>(cellIds_[i])]);
    }
    return out;
}

// meanSampleDiskField: per face (all of its points found) the mean of its
// point values times the face area, over the total area.
double PropellerInfo::meanDisk(const std::vector<V3>& Ur) const {
    double sumA = 0, sumFA = 0;
    for (const auto& f : faces_) {
        bool valid = true;
        double fv = 0;
        for (const label p : f) {
            if (!mask_[static_cast<std::size_t>(p)]) {
                valid = false;
                break;
            }
            fv += Ur[static_cast<std::size_t>(p)].z;
        }
        if (!valid) continue;
        // face::mag: the area of the triangle fan about the face centre
        // (face::areaNormal).
        const double a = mag3(areaNormal(f));
        sumA += a;
        sumFA += fv / double(f.size()) * a;
    }
    return sumFA / (sumA + kRootVSmall);
}

// face::areaNormal: one triangle directly, otherwise the triangles from
// each edge to the point average (taken last).
V3 PropellerInfo::areaNormal(const std::vector<label>& f) const {
    const auto tri = [](const V3& a, const V3& b, const V3& c) {
        const V3 n = cross3(b - a, c - a);
        return V3{0.5 * n.x, 0.5 * n.y, 0.5 * n.z};
    };
    const auto P = [&](std::size_t k) { return points_[static_cast<std::size_t>(f[k])]; };
    const std::size_t n = f.size();
    if (n == 3) return tri(P(0), P(1), P(2));
    V3 c;
    for (std::size_t k = 0; k < n; ++k) c = V3{c.x + P(k).x, c.y + P(k).y, c.z + P(k).z};
    c = V3{c.x / double(n), c.y / double(n), c.z / double(n)};
    V3 a;
    for (std::size_t k = 0; k < n; ++k) {
        const V3 t = tri(P(k), k + 1 < n ? P(k + 1) : P(0), c);
        a = V3{a.x + t.x, a.y + t.y, a.z + t.z};
    }
    return a;
}

void PropellerInfo::setResult(const std::string& key, double v) {
    namedResults_[key] = {v};
    for (auto& [k, x] : state_) {
        if (k == key) {
            x = v;
            return;
        }
    }
    state_.emplace_back(key, v);
}

double PropellerInfo::URef() const {
    const double t = host_.timeToUserTime(host_.time());
    if (URef_) return URef_->value(t);
    const auto it = host_.functionObjectsByName.find(URefObject_);
    if (it != host_.functionObjectsByName.end()) {
        const auto& r = it->second->namedResults();
        const auto v = r.find(URefResult_);
        if (v != r.end() && !v->second.empty()) return v->second[0];
    }
    if (URefHasDefault_) return URefDefault_;
    throw std::runtime_error("functions/" + name_ + "/URef: no result " + URefResult_ + " of function object " +
                             URefObject_);
}

void PropellerInfo::execute() {
    if (!initialised_) {
        initialise();
        initialised_ = true;
    } else if (writeWake_ && host_.meshMoving()) {
        findDiskCells();
    }
    Vec3 F, M;
    forces_->compute(toVec3(cs_.origin), F, M);

    if (!perfFile_ && writePerformance_) {
        perfFile_ = &file("propellerPerformance");
        precision_ = perfFile_->precision();
        perfFile_->header("Propeller performance");
        perfFile_->headerValue("CofR", fmt(cs_.origin));
        perfFile_->headerValue("Radius", fmt(radius_));
        perfFile_->headerValue("Axis", fmt(cs_.e3()));
        perfFile_->os() << "#\n";
        perfFile_->columns({"n", "URef", "J", "KT", "10*KQ", "eta0"});
    }
    if (writeWake_) {
        if (!wakeFile_) {
            wakeFile_ = &file("wake");
            axialWakeFile_ = &file("axialWake");
            precision_ = wakeFile_->precision();
        }
        const std::vector<V3> U = sampleU();
        std::vector<V3> Ur(U.size());
        for (std::size_t i = 0; i < U.size(); ++i) Ur[i] = cs_.localVector(U[i]);
        setResult("UzMean", meanDisk(Ur));
    }
    if (!writePerformance_) return;

    const double D = 2 * radius_;
    const double U = URef();
    const double j = -U / std::fabs(n_ + kRootVSmall) / D;
    const double denom = double(rhoInf_) * (n_ * n_) * ((D * D) * (D * D));
    const V3 f = toV3(F), m = toV3(M);
    const double kt = dot3(f, cs_.e3()) / denom;
    const double kq = -(n_ >= 0 ? 1.0 : -1.0) * dot3(m, cs_.e3()) / (denom * D);
    const double etaO = kt * j / (kq * (2 * kPi) + kRootVSmall);
    if (perfFile_) {
        perfFile_->time(host_.timeName());
        *perfFile_ << n_ << U << j << kt << 10 * kq << etaO;
        perfFile_->endRow();
    }
    if (log_) {
        std::ostream& os = host_.log();
        os << type() << " " << name_ << " output:\n"
           << "    Revolutions per second, n : " << host_.num(n_) << "\n"
           << "    Reference velocity, URef  : " << host_.num(U) << "\n"
           << "    Advance coefficient, J    : " << host_.num(j) << "\n"
           << "    Thrust coefficient, Kt    : " << host_.num(kt) << "\n"
           << "    Torque coefficient, 10*Kq : " << host_.num(10 * kq) << "\n"
           << "    Efficiency, etaO          : " << host_.num(etaO) << "\n\n";
    }
    setResult("n", n_);
    setResult("URef", U);
    setResult("Kt", kt);
    setResult("Kq", kq);
    setResult("J", j);
    setResult("etaO", etaO);
}

void PropellerInfo::write() {
    if (!writeWake_ || !initialised_) return;
    double U = URef();
    if (std::fabs(U) < kRootSmall) {
        host_.log() << "--> Warning: functions/" << name_
                    << ": the magnitude of the reference velocity should be greater than zero\n";
        U = kRootVSmall;
    }
    const std::vector<V3> Ud = sampleU();
    std::vector<V3> Ur(Ud.size());
    for (std::size_t i = 0; i < Ud.size(); ++i) Ur[i] = cs_.localVector(Ud[i]);
    if (!parallel::master()) return;

    if (vtk_) {
        std::vector<Vec3> pts;
        pts.reserve(points_.size());
        for (const V3& p : points_) pts.push_back(toVec3(p));
        std::vector<label> conn, offsets;
        for (const auto& f : faces_) {
            conn.insert(conn.end(), f.begin(), f.end());
            offsets.push_back(static_cast<label>(conn.size()));
        }
        // Float32 values, clamped to the float range as v2412 writes them
        // (the nanValue of points outside the mesh becomes -FLT_MAX).
        const auto narrow = [](double x) {
            const double m = static_cast<double>(std::numeric_limits<float>::max());
            return std::max(-m, std::min(m, x));
        };
        const auto arr = [&](const std::string& name, const std::vector<V3>& v, double s) {
            VtpArray a{name, 3, {}};
            a.values.reserve(3 * v.size());
            for (const V3& x : v) {
                a.values.push_back(narrow(x.x / s));
                a.values.push_back(narrow(x.y / s));
                a.values.push_back(narrow(x.z / s));
            }
            return a;
        };
        const auto arrRaw = [&](const std::string& name, const std::vector<V3>& v) {
            VtpArray a{name, 3, {}};
            for (const V3& x : v) a.values.insert(a.values.end(), {narrow(x.x), narrow(x.y), narrow(x.z)});
            return a;
        };
        const std::filesystem::path dir =
            std::filesystem::path(host_.postProcessingDir()) / name_ / "surfaces" / host_.timeName();
        std::filesystem::create_directories(dir);
        writeVtp(dir / "disk.vtp", host_.timeName(), host_.timeToUserTime(host_.time()),
                 host_.caseRef().control().writePrecision, false, pts, conn, offsets, true,
                 {arrRaw("U", Ud), arrRaw("Ur", Ur), arr("UNorm", Ud, U), arr("UrNorm", Ur, U)}, 4);
    }

    std::vector<V3> prop(points_.size());
    for (std::size_t i = 0; i < points_.size(); ++i) prop[i] = cs_.localPosition(points_[i]);
    const label offset = std::fabs(prop[1].x - prop[0].x) < kSmall ? 0 : 1;
    const double rMax = prop.back().x;
    // v2412 indexes ring ri at ri*nTheta + theta + offset, which with a
    // centre point (offset 1) is the next ring out, and past the last point
    // for the outer ring (v2412 reads beyond its lists there; those points
    // are taken as not found here).
    const auto pointOf = [&](label ri, label ti) {
        return (ri == 0 && offset == 1) ? label(0) : ri * nTheta_ + ti + offset;
    };
    const auto found = [&](label p) {
        return p < static_cast<label>(mask_.size()) && mask_[static_cast<std::size_t>(p)];
    };
    const double t = host_.timeToUserTime(host_.time());

    // wake.dat
    {
        DatFile& w = *wakeFile_;
        const double UzMean = meanDisk(Ur);
        w.headerValue("Time", fmt(t));
        w.headerValue("Reference velocity", fmt(U));
        w.headerValue("Direction", fmt(cs_.e3()));
        w.headerValue("Wake", fmt(1 - UzMean / U));
        const int wd = w.width();
        const auto pad = [](const std::string& s, int n) {
            return s.size() >= static_cast<std::size_t>(n) ? s : s + std::string(n - s.size(), ' ');
        };
        w.os() << "#\n# " << pad("r/R", wd - 2) << "\t" << pad("alpha", wd) << "\t" << pad("(x y z)", wd) << "\t"
               << pad("(Ur Utheta Uz)", wd) << "\n";
        for (label ti = 0; ti < nTheta_; ++ti) {
            const double deg = (360 * ti) / double(nTheta_);
            for (label ri = 0; ri <= nRadial_; ++ri) {
                const label p = pointOf(ri, ti);
                if (!found(p)) continue;
                const double rR = prop[static_cast<std::size_t>(ri * nTheta_)].x / rMax;
                w.os() << fmt(rR) << "\t" << fmt(deg) << "\t" << fmt(points_[static_cast<std::size_t>(p)]) << "\t"
                       << fmt(Ur[static_cast<std::size_t>(p)]) << "\n";
            }
        }
        w.header("===");
        w.os() << std::endl;
    }
    // axialWake.dat
    {
        DatFile& a = *axialWakeFile_;
        a.headerValue("Time", fmt(t));
        a.os() << "# angle";
        for (label ri = 0; ri <= nRadial_; ++ri)
            a.os() << "\tr/R=" << fmt(prop[static_cast<std::size_t>(ri * nTheta_)].x / rMax);
        a.os() << "\n";
        for (label ti = 0; ti < nTheta_; ++ti) {
            a.os() << fmt((360 * ti) / double(nTheta_));
            for (label ri = 0; ri <= nRadial_; ++ri) {
                const label p = pointOf(ri, ti);
                if (found(p)) {
                    a.os() << "\t" << fmt(1 - Ur[static_cast<std::size_t>(p)].z / U);
                } else {
                    a.os() << "\tundefined";
                }
            }
            a.os() << "\n";
        }
        a.header("===");
        a.os() << std::endl;
    }
}

// The results in the state dictionary (v2412 writes them with 16 digits,
// whatever the writePrecision).
std::string PropellerInfo::resultsEntry() const {
    if (state_.empty()) return {};
    std::string s = "    " + name_ + "\n    {\n        scalar\n        {\n";
    for (const auto& [k, v] : state_) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.16g", v);
        std::string key = k;
        if (key.size() < 15) key += std::string(15 - key.size(), ' ');
        s += "            " + key + " " + buf + ";\n";
    }
    return s + "        }\n    }\n";
}

}  // namespace

std::unique_ptr<FunctionObject> newPropellerInfo(Host& host, std::string name, const io::Dictionary& dict) {
    return std::make_unique<PropellerInfo>(host, std::move(name), dict);
}

}  // namespace vela::functionObjects
