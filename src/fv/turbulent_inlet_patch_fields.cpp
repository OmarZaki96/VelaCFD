// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/turbulent_inlet_patch_fields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <stdexcept>

#include "dfsem_kernels.hpp"
#include "vela/core/foam_eigen.hpp"
#include "vela/fv/boundary_data.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace {

// Host arithmetic in double, component by component as v1912.
struct D3 {
    double x = 0, y = 0, z = 0;
    double& operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
    double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
};
D3 operator+(const D3& a, const D3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(const D3& a, const D3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, const D3& a) { return {s * a.x, s * a.y, s * a.z}; }
D3 operator*(const D3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
double dot(const D3& a, const D3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(const D3& a, const D3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(const D3& a) { return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z); }
D3 toD3(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }

// Tensor in rows, and T.T().
struct T33 {
    double t[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
};
T33 transpose(const T33& a) {
    T33 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r.t[i][j] = a.t[j][i];
    return r;
}

// symmTensor xx xy xz yy yz zz.
using Sym = std::array<double, 6>;

constexpr double kPi = 3.14159265358979323846;
constexpr double kRootVSmall = 1e-150;

// Foam::Random (vela/lagrangian/random.hpp) with its position<label>.
using Rng = lagrangian::CloudRandom;
double position(Rng& r, double a, double b) { return a + r.sample01() * (b - a); }
long positionLabel(Rng& r, long a, long b) { return std::min(a + long(r.sample01() * double(b - a + 1)), b); }

// v1912 evaluates the arguments of barycentric2D01(s, t) and of
// vector(epsi, epsi, epsi) right to left (GCC on x86-64): the last argument
// draws first. v2412 draws s before t (sFirst); its vector(epsi, ...) is
// still evaluated right to left.
D3 randomPoint(Rng& r, const D3& a, const D3& b, const D3& c, bool sFirst = false) {
    double s = 0, t = 0;
    if (sFirst) {
        s = r.sample01();
        t = r.sample01();
    } else {
        t = r.sample01();
        s = r.sample01();
    }
    if (s + t > 1) {
        s = 1 - s;
        t = 1 - t;
    }
    const double b0 = 1 - s - t;
    return (b0 * a + s * b) + t * c;
}

// face::triangles (face::split at the corner of largest internal angle), as
// src/solvers/radiation.cpp: a quad gives (s, s+1, s+2), (s+2, s+3, s).
void splitPolygon(const std::vector<D3>& pts, const std::vector<label>& f, std::vector<std::array<label, 3>>& tris) {
    const std::size_t n = f.size();
    if (n < 3) return;
    if (n == 3) {
        tris.push_back({f[0], f[1], f[2]});
        return;
    }
    const auto P = [&](std::size_t i) -> const D3& { return pts[static_cast<std::size_t>(f[i % n])]; };
    const auto unit = [](const D3& a) {
        const double m = mag(a) + 1e-300;
        return D3{a.x / m, a.y / m, a.z / m};
    };
    std::vector<D3> edges(n);
    for (std::size_t i = 0; i < n; ++i) edges[i] = unit(P(i + 1) - P(i));
    D3 c;
    for (std::size_t i = 0; i < n; ++i) c = c + P(i);
    c = D3{c.x / double(n), c.y / double(n), c.z / double(n)};
    D3 an;
    for (std::size_t i = 0; i < n; ++i) an = an + 0.5 * cross(P(i + 1) - P(i), c - P(i));
    double maxAngle = -1e300;
    std::size_t s = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const D3& l = edges[(i + n - 1) % n];
        const D3& r = edges[i];
        const D3 en = cross(r, l);
        const double ea = std::acos(std::max(-1.0, std::min(1.0, dot(l, r))));
        const double angle = dot(en, an) > 0 ? kPi + ea : kPi - ea;
        if (angle > maxAngle) {
            maxAngle = angle;
            s = i;
        }
    }
    if (n == 4) {
        tris.push_back({f[s], f[(s + 1) % 4], f[(s + 2) % 4]});
        tris.push_back({f[(s + 2) % 4], f[(s + 3) % 4], f[s]});
        return;
    }
    const double bisect = maxAngle / 2;
    const D3& rightEdge = edges[s];
    std::size_t idx = (s + 2) % n, minIdx = idx;
    double minDiff = kPi;
    for (std::size_t i = 0; i + 3 < n; ++i) {
        const D3 e = unit(P(idx) - P(s));
        const double a = std::acos(std::max(-1.0, std::min(1.0, dot(e, rightEdge))));
        const double d = std::fabs(a - bisect);
        if (d < minDiff) {
            minDiff = d;
            minIdx = idx;
        }
        idx = (idx + 1) % n;
    }
    const std::size_t diff = minIdx > s ? minIdx - s : minIdx + n - s;
    std::vector<label> f1, f2;
    for (std::size_t i = 0; i <= diff; ++i) f1.push_back(f[(s + i) % n]);
    for (std::size_t i = 0; i < n - diff + 1; ++i) f2.push_back(f[(minIdx + i) % n]);
    splitPolygon(pts, f1, tris);
    splitPolygon(pts, f2, tris);
}

// The shuffled gamma^2 list of v1912's eddy class: one per process, shared
// by every DFSEM patch and never reset.
thread_local std::array<long, 8> gGamma2{1, 2, 3, 4, 5, 6, 7, 8};

struct Eddy {
    label face = -1;
    D3 position0;
    double x = 0;
    D3 sigma, alpha;
    T33 Rpg;
    double c1 = -1;

    double volume() const { return kPi * 4.0 / 3.0 * (sigma.x * sigma.y * sigma.z); }

    // eddy::setScales.
    static bool setScales(double sigmaX, long gamma2, const D3& e, const D3& lambda, D3& sigma, D3& alpha) {
        static const double gamma2VsC2[8] = {2, 1.875, 1.737, 1.75, 0.91, 0.825, 0.806, 1.5};
        const double gamma = std::sqrt(double(gamma2));
        const double c2 = gamma2VsC2[gamma2 - 1];
        const int d1 = 2, d2 = 0, d3 = 1;
        sigma[d1] = sigmaX;
        sigma[d2] = sigma[d1] / gamma;
        sigma[d3] = sigma[d2];
        const D3 sigma2{sigma.x * sigma.x, sigma.y * sigma.y, sigma.z * sigma.z};
        const double slos2 = lambda.x / sigma2.x + lambda.y / sigma2.y + lambda.z / sigma2.z;
        bool ok = true;
        for (int beta = 0; beta < 3; ++beta) {
            const double x = slos2 - 2 * lambda[beta] / sigma2[beta];
            if (x < 0) {
                alpha[beta] = 0;
                ok = false;
            } else {
                alpha[beta] = e[beta] * std::sqrt(x / (2 * c2));
            }
        }
        return ok;
    }

    Eddy() = default;
    Eddy(label f, const D3& p0, double x0, double sigmaX, const Sym& R, Rng& rnd) : face(f), position0(p0), x(x0) {
        scalar T[3][3] = {{scalar(R[0]), scalar(R[1]), scalar(R[2])},
                          {scalar(R[1]), scalar(R[3]), scalar(R[4])},
                          {scalar(R[2]), scalar(R[4]), scalar(R[5])}};
        scalar l[3], E[3][3];
        foamEigen::eigenValues(T, l);
        foamEigen::eigenVectors(T, l, E);
        const D3 lambda{double(l[0]), double(l[1]), double(l[2])};
        T33 ev;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) ev.t[i][j] = double(E[i][j]);
        Rpg = transpose(ev);
        // epsilon(): vector(epsi, epsi, epsi), arguments drawn last first.
        D3 e;
        e.z = rnd.sample01() > 0.5 ? 1 : -1;
        e.y = rnd.sample01() > 0.5 ? 1 : -1;
        e.x = rnd.sample01() > 0.5 ? 1 : -1;
        bool found = false;
        for (long g2 : gGamma2) {
            if (setScales(sigmaX, g2, e, lambda, sigma, alpha)) {
                found = true;
                break;
            }
        }
        const double av = (sigma.x + sigma.y + sigma.z) / 3;
        c1 = av / (sigma.x * sigma.y * sigma.z) * std::min(sigma.x, std::min(sigma.y, sigma.z));
        if (found) {
            for (long posi = 7; posi > 0; --posi) {
                const long i = positionLabel(rnd, 0, posi);
                std::swap(gGamma2[static_cast<std::size_t>(i)], gGamma2[static_cast<std::size_t>(posi)]);
            }
        } else {
            face = -1;
        }
    }
};

std::vector<double> readBoundaryDataList(const std::string& path, int nc) { return boundary_data::readList(path, nc); }

// pointToPointPlanarInterpolation with nearestOnly (mapMethod nearestCell).
std::vector<label> nearestSamples(const std::vector<D3>& Cf, const std::string& pointsFile) {
    std::vector<boundary_data::P3> dest(Cf.size());
    for (std::size_t i = 0; i < Cf.size(); ++i) dest[i] = {Cf[i].x, Cf[i].y, Cf[i].z};
    return boundary_data::nearestPoints(dest, boundary_data::readPoints(pointsFile));
}

// A per-face entry of the condition (uniform or nonuniform, nc components)
// or, without it, constant/boundaryData/<patch>/0/<key> mapped to the
// faces; n*nc values. `log` names the condition in the message v1912 prints.
std::vector<double> entryOrBoundaryData(const io::Dictionary& d, const std::string& key, int nc, label n,
                                        const std::string& bdDir, const std::vector<D3>& Cf,
                                        std::vector<label>& nearest, const std::string& mapMethod,
                                        const std::string& type, const std::string& where, const std::string& log,
                                        bool* interpolated = nullptr) {
    std::vector<double> v;
    if (d.found(key)) {
        v = io::readPatchEntry(d, key, nc, static_cast<std::size_t>(n));
        if (interpolated) *interpolated = false;
    } else {
        if (interpolated) *interpolated = true;
        const std::vector<double> raw = readBoundaryDataList(bdDir + "/0/" + key, nc);
        if (nearest.empty() && n > 0) {
            if (mapMethod != "nearestCell")
                io::refuse(type, where + ": mapMethod " + mapMethod + " (nearestCell is supported)");
            nearest = nearestSamples(Cf, bdDir + "/points");
        }
        v.resize(static_cast<std::size_t>(n * nc));
        for (label i = 0; i < n; ++i)
            for (int c = 0; c < nc; ++c)
                v[static_cast<std::size_t>(i * nc + c)] =
                    raw.at(static_cast<std::size_t>(nearest[static_cast<std::size_t>(i)] * nc + c));
        std::cout << log << key << " from \"" << bdDir + "/0/" + key << "\"\n";
    }
    if (v.size() == static_cast<std::size_t>(nc)) {
        // A uniform value, expanded per face (indexed copies: GCC 13's
        // -Warray-bounds misfires on repeated vector::insert here).
        const auto snc = static_cast<std::size_t>(nc);
        std::vector<double> all(static_cast<std::size_t>(n) * snc);
        for (std::size_t k = 0; k < all.size(); ++k) all[k] = v[k % snc];
        v.swap(all);
    }
    return v;
}

// A PatchFunction1 entry of a v2412 condition, per face with nc components:
// a value (uniform/nonuniform) or a mappedFile dictionary read from
// constant/boundaryData/<patch> (boundaryData format, no filter, offset or
// setAverage), mapped to the face centres with pointToPointPlanarInterpolation
// and linear in time between the sample times around t.
// <case>/constant/boundaryData/<patch>; a processor directory of a
// decomposed run reads the case's (OpenFOAM's MappedFile: globalPath).
std::string boundaryDataDir(const std::string& data, const std::string& patch) {
    namespace fs = std::filesystem;
    const std::string own = data + "/constant/boundaryData/" + patch;
    if (!fs::exists(own) && parallel::active() && fs::exists(data + "/../constant/boundaryData/" + patch))
        return data + "/../constant/boundaryData/" + patch;
    return own;
}

class PatchFunction1Values {
public:
    PatchFunction1Values(const io::Dictionary& d, const std::string& key, int nc, label n, const std::string& bdDir,
                         const std::vector<D3>& Cf, const std::string& type, const std::string& where)
        : nc_(nc), n_(n), dir_(bdDir), where_(where + "/" + key) {
        // The dictionary form ({type mappedFile; ...}), or the written one
        // ("mappedFile;" and its <key>Coeffs, "constant <value>").
        const io::Dictionary* mp = nullptr;
        std::string t;
        if (d.isDict(key)) {
            mp = &d.subDict(key);
            t = mp->found("type") ? mp->get<std::string>("type") : "";
        } else {
            const io::TokenList& ts = d.lookupStream(key);
            if (ts.size() == 1 && ts[0].isWord()) {
                t = ts[0].text;
                mp = d.findDict(key + "Coeffs");
                if (!mp) mp = &d;
            } else if (!ts.empty() && ts[0].isWord("constant")) {
                io::Dictionary u;
                io::TokenList v{io::Token::makeWord("uniform")};
                v.insert(v.end(), ts.begin() + 1, ts.end());
                u.set(key, v);
                constant_ = io::readPatchEntry(u, key, nc, static_cast<std::size_t>(n));
                return;
            } else {
                constant_ = io::readPatchEntry(d, key, nc, static_cast<std::size_t>(n));
                return;
            }
        }
        if (t != "mappedFile") io::refuse(type, where_ + " of type " + (t.empty() ? "(none)" : t) + " (mappedFile)");
        const io::Dictionary& m = *mp;
        mapped_ = true;
        for (const char* k : {"sampleFormat", "sampleFile", "offset", "coordinateSystem"})
            if (m.found(k)) io::refuse(type, where_ + ": mappedFile with " + k);
        if (m.getOrDefault<bool>("setAverage", false)) io::refuse(type, where_ + ": mappedFile with setAverage");
        const double filterRadius = m.getOrDefault<double>("filterRadius", 0);
        const label filterSweeps = m.getOrDefault<label>("filterSweeps", 0);
        if (filterSweeps >= 1 && filterRadius > 1e-300)
            io::refuse(type, where_ + ": mappedFile with filterRadius/filterSweeps");
        const double perturb = m.getOrDefault<double>("perturb", 1e-5);
        table_ = m.found("fieldTable") ? m.get<std::string>("fieldTable") : key;
        const std::string points = m.found("points") ? m.get<std::string>("points") : "points";
        const std::string method = m.found("mapMethod") ? m.get<std::string>("mapMethod") : "";
        if (!method.empty() && method != "nearest" && method.rfind("planar", 0) != 0)
            throw std::runtime_error(where_ + ": unknown mapMethod " + method + " (nearest planar)");
        const bool nearestOnly = !method.empty() && method.rfind("planar", 0) != 0;
        std::vector<boundary_data::P3> dest(Cf.size());
        for (std::size_t i = 0; i < Cf.size(); ++i) dest[i] = {Cf[i].x, Cf[i].y, Cf[i].z};
        mapper_ = std::make_unique<boundary_data::PlanarInterpolation>(boundary_data::readPoints(dir_ + "/" + points),
                                                                       dest, perturb, nearestOnly);
        // Time::findTimes: the directories named by a number, by value.
        namespace fs = std::filesystem;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(dir_, ec)) {
            if (!e.is_directory()) continue;
            const std::string name = e.path().filename().string();
            char* end = nullptr;
            const double v = std::strtod(name.c_str(), &end);
            if (end && *end == '\0' && end != name.c_str()) times_.push_back({v, name});
        }
        std::stable_sort(times_.begin(), times_.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    }

    std::vector<double> value(double t) {
        if (!mapped_) return constant_;
        // instant::findRange from the last lower index.
        label lo = idx0_;
        for (label i = idx0_ + 1; i < static_cast<label>(times_.size()); ++i) {
            if (t < times_[static_cast<std::size_t>(i)].first) break;
            lo = i;
        }
        if (lo < 0)
            throw std::runtime_error(where_ + ": no sampling values for time " + std::to_string(t) + " in " + dir_);
        const label hi = lo < static_cast<label>(times_.size()) - 1 ? lo + 1 : -1;
        if (lo != idx0_) {
            v0_ = lo == idx1_ ? v1_ : sampled(lo);
            idx0_ = lo;
        }
        if (hi != idx1_) {
            v1_ = hi < 0 ? std::vector<double>() : sampled(hi);
            idx1_ = hi;
        }
        if (idx1_ < 0) return v0_;
        const double beg = times_[static_cast<std::size_t>(idx0_)].first;
        const double end = times_[static_cast<std::size_t>(idx1_)].first;
        const double s = (t - beg) / (end - beg);
        std::vector<double> r(v0_.size());
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = (1 - s) * v0_[i] + s * v1_[i];
        return r;
    }

private:
    std::vector<double> sampled(label i) const {
        const std::string f = dir_ + "/" + times_[static_cast<std::size_t>(i)].second + "/" + table_;
        const std::vector<double> raw = boundary_data::readList(f, nc_);
        if (raw.size() != mapper_->sourceSize() * static_cast<std::size_t>(nc_))
            throw std::runtime_error(where_ + ": " + f + " has " + std::to_string(raw.size() / nc_) + " values for " +
                                     std::to_string(mapper_->sourceSize()) + " sample points");
        std::vector<double> v = mapper_->interpolate(raw, nc_);
        if (static_cast<label>(v.size()) != n_ * nc_) throw std::runtime_error(where_ + ": mapping size mismatch");
        return v;
    }

    int nc_;
    label n_;
    std::string dir_, where_, table_;
    std::vector<double> constant_;
    bool mapped_ = false;
    std::unique_ptr<boundary_data::PlanarInterpolation> mapper_;
    std::vector<std::pair<double, std::string>> times_;
    label idx0_ = -1, idx1_ = -1;
    std::vector<double> v0_, v1_;
};

}  // namespace

struct TurbulentDfsemInletPatchField::State {
    std::string where;
    double delta = 0, d = 1, kappa = 0.41;
    long nCellPerEddy = 5;
    std::vector<Sym> R;
    std::vector<double> L;
    std::vector<D3> U;
    D3 UMean, patchNormal;
    std::vector<D3> Cf, Sf;
    std::vector<double> magSf, sigmax;
    std::vector<D3> points;
    std::vector<std::array<label, 3>> triFace;
    std::vector<label> triToFace;
    std::vector<double> triCum;
    double patchArea = -1, v0 = 0, maxSigmaX = 0;
    // The processors' cumulative patch areas (sumTriMagSf: 0, then one
    // entry per processor; 0 and the patch area in a serial run).
    std::vector<double> sumTri;
    std::vector<Eddy> eddies;
    long nEddy = 0;
    Rng rnd{123456};
    // v2412: U, R and L are PatchFunction1 entries (scaled by Uref, Lref),
    // evaluated each time step; c = scale (10 v0)^m / sqrt(nEddy); an
    // eddy reaches up to, not including, |r| = 1.
    bool v2412 = false;
    double Uref = 1, Lref = 1, scale = 1, m = 0.5;
    std::unique_ptr<PatchFunction1Values> Uf, Rf, Lf;
    // The face loop on the device: face centres (uploaded once), eddies
    // (each step) and the sums of the eddies' fluctuations per face.
    Array<double> CfDev, sumDev;
    Array<dfsem::EddyData> eddyDev;

    D3 face(label f) const { return Cf[static_cast<std::size_t>(f)]; }

    // setNewPosition(global): a random point of the patch, area-weighted.
    // Global: the master draws the area fraction and every processor gets
    // it; the processor holding it draws the point (face -1 elsewhere).
    std::pair<label, D3> newPosition(bool global) {
        double af;
        std::size_t triI = 0;
        if (global) {
            af = 0;
            if (!parallel::active() || parallel::master()) af = position(rnd, 0, patchArea);
            if (parallel::active()) parallel::broadcastBytes(&af, sizeof af);
            std::size_t proci = 0;
            for (std::size_t i = sumTri.size(); i-- > 0;)
                if (af >= sumTri[i]) {
                    proci = i;
                    break;
                }
            if (parallel::active() && static_cast<int>(proci) != parallel::myRank()) return {-1, D3{}};
            const double offset = sumTri[proci];
            for (std::size_t i = triCum.size(); i-- > 0;)
                if (af > triCum[i] + offset) {
                    triI = i;
                    break;
                }
        } else {
            af = position(rnd, 0, triCum.back());
            for (std::size_t i = triCum.size(); i-- > 0;)
                if (af > triCum[i]) {
                    triI = i;
                    break;
                }
        }
        const auto& t = triFace[triI];
        const D3 p = randomPoint(rnd, points[static_cast<std::size_t>(t[0])], points[static_cast<std::size_t>(t[1])],
                                 points[static_cast<std::size_t>(t[2])], v2412);
        return {triToFace[triI], p};
    }
};

TurbulentDfsemInletPatchField::~TurbulentDfsemInletPatchField() = default;

TurbulentDfsemInletPatchField::TurbulentDfsemInletPatchField(const FvContext& ctx, label patchi,
                                                             const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, spec, "turbulentDFSEMInlet"), s_(std::make_unique<State>()) {
    State& s = *s_;
    const Patch& p = ctx.patches()[patchi];
    s.where = "patch " + p.name + ": turbulentDFSEMInlet";
    if (!spec.dict) throw std::runtime_error(s.where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    s.v2412 = io::v2412Dialect();
    if (parallel::active() && !s.v2412)
        io::refuse("turbulentDFSEMInlet", s.where + " in a decomposed run (OpenFOAM v1912 form)");
    s.delta = d.get<double>("delta");
    s.d = d.getOrDefault<double>("d", 1.0);
    s.kappa = d.getOrDefault<double>("kappa", 0.41);
    s.nCellPerEddy = d.getOrDefault<long>("nCellPerEddy", 5);
    if (const io::Entry* e = d.findEntry("perturb")) e->markUsed();
    const std::string mapMethod = d.found("mapMethod") ? d.get<std::string>("mapMethod") : "nearestCell";
    if (d.getOrDefault<bool>("writeEddies", false))
        io::refuse("turbulentDFSEMInlet", s.where + ": writeEddies (eddy OBJ output)");
    const PolyMesh* pm = ctx.registry().polyMesh();
    if (!pm) io::refuse("turbulentDFSEMInlet", s.where + " with this solver");
    const label n = p.size;
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    s.Cf.resize(static_cast<std::size_t>(n));
    s.Sf.resize(static_cast<std::size_t>(n));
    s.magSf.resize(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(p.start + i);
        s.Cf[static_cast<std::size_t>(i)] = toD3(g.faceCentres[k]);
        s.Sf[static_cast<std::size_t>(i)] = toD3(g.faceAreas[k]);
        s.magSf[static_cast<std::size_t>(i)] = mag(s.Sf[static_cast<std::size_t>(i)]);
    }

    // R, L and U: patch entries, else interpolated (nearest sample point)
    // from constant/boundaryData/<patch>/{points,0/<field>}.
    std::vector<label> nearest;
    const std::string bdDir = boundaryDataDir(ctx.registry().dataDir(), p.name);
    const std::string log = "Turbulent DFSEM patch " + p.name + ": interpolating field ";
    const auto values = [&](const std::string& key, int nc) {
        return entryOrBoundaryData(d, key, nc, n, bdDir, s.Cf, nearest, mapMethod, "turbulentDFSEMInlet", s.where, log);
    };
    std::vector<double> R, L, U;
    if (s.v2412) {
        const auto atLeast = [&](const char* k, double def, double lo) {
            const double v = d.getOrDefault<double>(k, def);
            if (!(v >= lo)) throw std::runtime_error(s.where + ": " + k + " out of range");
            return v;
        };
        if (!(s.delta >= 0)) throw std::runtime_error(s.where + ": delta out of range");
        if (!(s.d >= 1e-15)) throw std::runtime_error(s.where + ": d out of range");
        if (!(s.kappa >= 0)) throw std::runtime_error(s.where + ": kappa out of range");
        s.Uref = atLeast("Uref", 1, 1e-15);
        s.Lref = atLeast("Lref", 1, 1e-15);
        s.scale = atLeast("scale", 1, 0);
        s.m = atLeast("m", 0.5, 0);
        const std::string type = "turbulentDFSEMInlet";
        s.Uf = std::make_unique<PatchFunction1Values>(d, "U", 3, n, bdDir, s.Cf, type, s.where);
        s.Rf = std::make_unique<PatchFunction1Values>(d, "R", 6, n, bdDir, s.Cf, type, s.where);
        s.Lf = std::make_unique<PatchFunction1Values>(d, "L", 1, n, bdDir, s.Cf, type, s.where);
        const double t = ctx.registry().time();
        R = s.Rf->value(t);
        for (double& x : R) x /= s.Uref * s.Uref;
        L = s.Lf->value(t);
        for (double& x : L) x /= s.Lref;
        U = s.Uf->value(t);
        for (double& x : U) x /= s.Uref;
    } else {
        R = values("R", 6);
        L = values("L", 1);
        U = values("U", 3);
    }
    s.R.resize(static_cast<std::size_t>(n));
    s.L = L;
    s.U.resize(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        for (int c = 0; c < 6; ++c) s.R[k][static_cast<std::size_t>(c)] = R[6 * k + static_cast<std::size_t>(c)];
        s.U[k] = {U[3 * k], U[3 * k + 1], U[3 * k + 2]};
    }
    // checkStresses: the Cholesky constraints.
    for (label i = 0; i < n; ++i) {
        const Sym& r = s.R[static_cast<std::size_t>(i)];
        const std::string at = s.where + ": Reynolds stress at face " + std::to_string(i);
        if (r[0] <= 0) throw std::runtime_error(at + " does not obey the constraint R_xx > 0");
        const double axx = std::sqrt(r[0]), axy = r[1] / axx, ayy2 = r[3] - axy * axy;
        if (ayy2 < 0) throw std::runtime_error(at + " violates R_yy - sqr(a_xy) >= 0");
        const double ayy = std::sqrt(ayy2), axz = r[2] / axx, ayz = (r[4] - axy * axz) * ayy;
        if (r[5] - axz * axz - ayz * ayz < 0)
            throw std::runtime_error(at + " violates R_zz - sqr(a_xz) - sqr(a_yz) >= 0");
    }
    // UMean: the patch area average of U.
    D3 sumU;
    double sumA = 0;
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        sumU = sumU + s.U[k] * s.magSf[k];
        sumA += s.magSf[k];
    }
    {
        const std::vector<double> g = parallel::treeSum({sumU.x, sumU.y, sumU.z});
        sumU = D3{g[0], g[1], g[2]};
        sumA = parallel::treeSum({sumA})[0];
    }
    sumA += kRootVSmall;
    s.UMean = D3{sumU.x / sumA, sumU.y / sumA, sumU.z / sumA};

    // Patch points and face triangles (initialisePatch, done here: the
    // mesh does not move).
    const Patch& pp = pm->patches.at(static_cast<std::size_t>(patchi));
    s.points.reserve(pm->points.size());
    for (const Vec3& q : pm->points) s.points.push_back(toD3(q));
    s.triCum.push_back(0.0);
    std::vector<std::array<label, 3>> tris;
    for (label i = 0; i < n; ++i) {
        const label f = pp.start + i;
        const label* fv = pm->face(f);
        const std::vector<label> fl(fv, fv + pm->faceSize(f));
        tris.clear();
        splitPolygon(s.points, fl, tris);
        for (const auto& t : tris) {
            s.triToFace.push_back(i);
            s.triFace.push_back(t);
            const D3& a = s.points[static_cast<std::size_t>(t[0])];
            s.triCum.push_back(mag(0.5 * cross(s.points[static_cast<std::size_t>(t[1])] - a,
                                               s.points[static_cast<std::size_t>(t[2])] - a)));
        }
    }
    double area = 0;
    for (double a : s.triCum) area += a;
    for (std::size_t i = 1; i < s.triCum.size(); ++i) s.triCum[i] += s.triCum[i - 1];
    s.sumTri.assign(1, 0.0);
    for (double a : parallel::active() ? parallel::allGathervOf(std::vector<double>{area}) : std::vector<double>{area})
        s.sumTri.push_back(s.sumTri.back() + a);
    s.patchArea = s.sumTri.back();

    // patchNormal = -gAverage(nf), normalised.
    D3 an;
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        an = an + D3{s.Sf[k].x / s.magSf[k], s.Sf[k].y / s.magSf[k], s.Sf[k].z / s.magSf[k]};
    }
    {
        const std::vector<double> g = parallel::treeSum({an.x, an.y, an.z});
        const double nAll = parallel::active() ? double(parallel::sum(static_cast<long long>(n))) : double(n);
        an = D3{g[0] / nAll, g[1] / nAll, g[2] / nAll};
    }
    an = -1.0 * an;
    const double ma = mag(an) + kRootVSmall;
    s.patchNormal = D3{an.x / ma, an.y / ma, an.z / ma};

    // Eddy box (initialiseEddyBox): sigma_x per face, from L, kappa delta
    // and nCellPerEddy times max(sqrt(magSf), 2/deltaCoeffs).
    s.sigmax.resize(static_cast<std::size_t>(n));
    double sumMagSf = 0;
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        const D3 Cn = toD3(g.cellCentres[static_cast<std::size_t>(pm->owner[static_cast<std::size_t>(pp.start + i)])]);
        const D3 nf{s.Sf[k].x / s.magSf[k], s.Sf[k].y / s.magSf[k], s.Sf[k].z / s.magSf[k]};
        const D3 delta = nf * dot(nf, s.Cf[k] - Cn);
        const double deltaCoeff = 1.0 / mag(delta);
        const double cellDx = std::max(std::sqrt(s.magSf[k]), 2 / deltaCoeff);
        double sx = std::fabs(s.L[k]);
        sx = std::min(sx, s.kappa * s.delta);
        sx = std::max(sx, double(s.nCellPerEddy) * cellDx);
        s.sigmax[k] = sx;
        sumMagSf += s.magSf[k];
    }
    s.maxSigmaX = n ? *std::max_element(s.sigmax.begin(), s.sigmax.end()) : -1e300;
    if (parallel::active()) s.maxSigmaX = parallel::max(s.maxSigmaX);  // gMax
    s.v0 = 2 * parallel::treeSum({sumMagSf})[0] * s.maxSigmaX;
}

void TurbulentDfsemInletPatchField::updateCoeffs(const PatchUpdateArgs&) {
    State& s = *s_;
    const FieldRegistry& reg = ctx_.registry();
    const label n = size_;
    if (curTimeIndex_ == -1) {
        // initialiseEddies: seed until the eddies fill d times the box.
        // (Decomposed: each eddy is drawn by the processor holding its
        // position, with that processor's generator; the volumes are summed
        // over the processors.)
        double sumVolLocal = 0, sumVol = 0;
        while (sumVol / s.v0 < s.d) {
            bool search = true;
            int iter = 0;
            while (search && iter++ < 1000) {
                const auto [face, p] = s.newPosition(true);
                if (face != -1) {
                    const double x = position(s.rnd, -s.maxSigmaX, s.maxSigmaX);
                    Eddy e(face, p, x, s.sigmax[static_cast<std::size_t>(face)], s.R[static_cast<std::size_t>(face)],
                           s.rnd);
                    if (e.face != -1) {
                        s.eddies.push_back(e);
                        sumVolLocal += e.volume();
                        search = false;
                    }
                }
                if (parallel::active()) search = !parallel::any(!search);  // reduce(andOp)
            }
            sumVol = parallel::active() ? double(parallel::sum(scalar(sumVolLocal))) : sumVolLocal;
        }
        s.nEddy = static_cast<long>(s.eddies.size());
        if (parallel::active()) s.nEddy = static_cast<long>(parallel::sum(static_cast<long long>(s.nEddy)));
        if (s.nEddy > 0 && parallel::master()) {
            // (Info writes at the controlDict's writePrecision.)
            int prec = 6;
            {
                namespace fs = std::filesystem;
                std::string cdPath = reg.dataDir() + "/system/controlDict";
                if (!fs::exists(cdPath)) cdPath = reg.dataDir() + "/../system/controlDict";
                io::ParseOptions po;
                po.caseDir = fs::path(cdPath).parent_path().parent_path().string();
                if (fs::exists(cdPath)) prec = io::readDictionary(cdPath, po).getOrDefault<int>("writePrecision", 6);
            }
            std::string vol;
            io::appendScalar(vol, sumVol, prec);
            std::cout << "Turbulent DFSEM patch: " << ctx_.patches()[patchi_].name << " seeded " << s.nEddy
                      << " eddies with total volume " << vol << "\n";
        } else {
            if (parallel::master())
                std::cerr << "Warning: " << s.where << ": no eddies seeded - please check your set-up\n";
        }
    }
    if (curTimeIndex_ == reg.timeIndex()) return;
    const double dt = reg.deltaT();
    if (s.v2412) {
        // U and R at this time, UBulk their area average.
        const double t = reg.time();
        const std::vector<double> U = s.Uf->value(t), R = s.Rf->value(t);
        D3 sumU;
        double sumA = 0;
        for (label i = 0; i < n; ++i) {
            const auto k = static_cast<std::size_t>(i);
            s.U[k] = {U[3 * k] / s.Uref, U[3 * k + 1] / s.Uref, U[3 * k + 2] / s.Uref};
            for (int c = 0; c < 6; ++c)
                s.R[k][static_cast<std::size_t>(c)] = R[6 * k + static_cast<std::size_t>(c)] / (s.Uref * s.Uref);
            sumU = sumU + s.U[k] * s.magSf[k];
            sumA += s.magSf[k];
        }
        {
            const std::vector<double> g = parallel::treeSum({sumU.x, sumU.y, sumU.z});
            sumU = D3{g[0], g[1], g[2]};
            sumA = parallel::treeSum({sumA})[0];
        }
        sumA += kRootVSmall;
        s.UMean = D3{sumU.x / sumA, sumU.y / sumA, sumU.z / sumA};
    }
    // convectEddies.
    const double dx = dt * dot(s.UMean, s.patchNormal);
    for (Eddy& e : s.eddies) {
        e.x += dx;
        const double position0 = e.x;
        if (position0 > s.maxSigmaX) {
            int iter = 0;
            bool search = true;
            while (search && iter++ < 1000) {
                const auto [face, p] = s.newPosition(false);
                e = Eddy(face, p, position0 - std::floor(position0 / s.maxSigmaX) * s.maxSigmaX,
                         s.sigmax[static_cast<std::size_t>(face)], s.R[static_cast<std::size_t>(face)], s.rnd);
                if (e.face != -1) search = false;
            }
        }
    }
    // Face values: the mean profile plus the eddies, rescaled to the flow
    // rate of UMean.
    const double c = s.v2412 ? s.scale * std::pow(10 * s.v0, s.m) / std::sqrt(double(s.nEddy))
                             : 2 * std::sqrt(10 * s.v0) / std::sqrt(double(s.nEddy));
    // The sum over the eddies at every face (eddy::uDash) is the costly
    // part, faces x eddies: it runs on the device, in the host's order.
    if (s.CfDev.size() != 3 * n) {
        std::vector<double> cf(3 * static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) {
            const D3& p = s.Cf[static_cast<std::size_t>(i)];
            cf[3 * static_cast<std::size_t>(i)] = p.x;
            cf[3 * static_cast<std::size_t>(i) + 1] = p.y;
            cf[3 * static_cast<std::size_t>(i) + 2] = p.z;
        }
        s.CfDev.assign(cf);
    }
    std::vector<dfsem::EddyData> ed(s.eddies.size());
    for (std::size_t k = 0; k < ed.size(); ++k) {
        const Eddy& e = s.eddies[k];
        dfsem::EddyData& o = ed[k];
        for (int j = 0; j < 3; ++j) {
            o.position0[j] = e.position0[j];
            o.sigma[j] = e.sigma[j];
            o.alpha[j] = e.alpha[j];
            for (int l = 0; l < 3; ++l) o.Rpg[3 * j + l] = e.Rpg.t[j][l];
        }
        o.x = e.x;
        o.c1 = e.c1;
    }
    s.eddyDev.assign(ed);
    const double nrm[3] = {s.patchNormal.x, s.patchNormal.y, s.patchNormal.z};
    dfsem::eddySums(n, s.CfDev, nrm, s.eddyDev, s.sumDev, s.v2412);
    const std::vector<double> sums = s.sumDev.toHost();
    std::vector<D3> U(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        const D3 ud{sums[3 * k], sums[3 * k + 1], sums[3 * k + 2]};
        U[k] = s.U[k] + c * ud;
    }
    if (parallel::active()) {
        // The other processors' eddies, added per processor in order
        // (calcOverlappingProcEddies sends those whose bounds overlap this
        // processor's patch; the others contribute nothing here).
        std::vector<int> counts;
        const std::vector<dfsem::EddyData> all = parallel::allGathervOf(ed, &counts);
        std::size_t first = 0;
        for (int q = 0; q < static_cast<int>(counts.size()); ++q) {
            const auto cnt = static_cast<std::size_t>(counts[static_cast<std::size_t>(q)]);
            if (q != parallel::myRank() && cnt > 0 && n > 0) {
                s.eddyDev.assign(std::vector<dfsem::EddyData>(all.begin() + static_cast<std::ptrdiff_t>(first),
                                                              all.begin() + static_cast<std::ptrdiff_t>(first + cnt)));
                dfsem::eddySums(n, s.CfDev, nrm, s.eddyDev, s.sumDev, s.v2412);
                const std::vector<double> r = s.sumDev.toHost();
                for (label i = 0; i < n; ++i) {
                    const auto k = static_cast<std::size_t>(i);
                    U[k] = U[k] + c * D3{r[3 * k], r[3 * k + 1], r[3 * k + 2]};
                }
            }
            first += cnt;
        }
    }
    double num = 0, den = 0;
    const double un = dot(s.UMean, s.patchNormal);
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        num += un * s.magSf[k];
        den += dot(U[k], -1.0 * s.Sf[k]);
    }
    if (parallel::active()) {
        num = parallel::treeSum({num})[0];
        den = parallel::treeSum({den})[0];
    }
    const double fCorr = num / den;
    std::vector<Vec3> out(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const D3 u = U[static_cast<std::size_t>(i)] * fCorr;
        out[static_cast<std::size_t>(i)] = Vec3{scalar(u.x), scalar(u.y), scalar(u.z)};
    }
    refValue().assign(out);
    curTimeIndex_ = reg.timeIndex();
}

// ------------------------------------------------- turbulentDigitalFilterInlet
namespace {

// Foam::Random::GaussNormal<scalar> (Marsaglia polar method, second value
// cached).
struct GaussRng {
    Rng r;
    bool has = false;
    double cached = 0;
    explicit GaussRng(std::uint32_t seed) : r(seed) {}
    double gauss() {
        if (has) {
            has = false;
            return cached;
        }
        double rsq, v1, v2;
        do {
            v1 = 2 * r.sample01() - 1;
            v2 = 2 * r.sample01() - 1;
            rsq = v1 * v1 + v2 * v2;
        } while (rsq >= 1 || rsq == 0);
        const double fac = std::sqrt(-2 * std::log(rsq) / rsq);
        cached = v1 * fac;
        has = true;
        return v2 * fac;
    }
};

// A List<List<scalar>> entry: N ( n ( values ) ... ), counts optional.
std::vector<std::vector<double>> readListList(const io::Dictionary& d, const std::string& key) {
    const io::TokenList& toks = d.lookupStream(key);
    std::vector<std::vector<double>> out;
    int depth = 0;
    for (std::size_t i = 0; i < toks.size(); ++i) {
        const io::Token& t = toks[i];
        if (t.isPunct('(')) {
            if (++depth == 2) out.emplace_back();
        } else if (t.isPunct(')')) {
            --depth;
        } else if (t.isNumber() && depth == 2) {
            out.back().push_back(t.number());
        }
    }
    return out;
}

}  // namespace

struct TurbulentDigitalFilterInletPatchField::State {
    std::string where;
    bool fsm = false, isGaussian = true, isContinuous = false, isCorrectedFlowRate = true;
    double patchNormalSpeed = 0, modelConst = -0.5 * kPi, initialFlowRate = 1;
    long nx = 0, ny = 0;
    double invDelta[2] = {0, 0};
    std::vector<std::pair<label, label>> indexPairs;
    std::vector<Sym> lws;
    std::vector<D3> UMean, Sf;
    double L[9] = {};
    long lenBox[9] = {}, f2D[3] = {}, f3D[3] = {};
    std::vector<std::vector<double>> box, filter, filtered;
    std::unique_ptr<GaussRng> rnd;

    void embedTwoPointCorrs();
    void shiftRefill();
};

// The filtering of embedTwoPointCorrs, loop for loop as v1912 (including
// its index bookkeeping): along the second plane direction, then the
// first, then in time.
void TurbulentDigitalFilterInletPatchField::State::embedTwoPointCorrs() {
    for (int dir = 0; dir < 3; ++dir) {
        const std::vector<double>& in = box[static_cast<std::size_t>(dir)];
        std::vector<double>& out = filtered[static_cast<std::size_t>(dir)];
        const std::vector<double>& filter1 = filter[static_cast<std::size_t>(dir)];
        const std::vector<double>& filter2 = filter[static_cast<std::size_t>(3 + dir)];
        const std::vector<double>& filter3 = filter[static_cast<std::size_t>(6 + dir)];
        const long sz1 = lenBox[dir], sz2 = lenBox[3 + dir], sz3 = lenBox[6 + dir];
        const long szf1 = long(filter1.size()), szf2 = long(filter2.size()), szf3 = long(filter3.size());
        const long sz23 = f2D[dir], sz123 = f3D[dir];
        const long validSlice2 = sz2 - (szf2 - 1), validSlice3 = sz3 - (szf3 - 1);
        const auto at = [](const std::vector<double>& v, long i) { return v[static_cast<std::size_t>(i)]; };

        std::vector<double> tmp(static_cast<std::size_t>(sz123), 0.0);
        long filterCentre = szf2 / 2, endIndex = sz2 - filterCentre;
        long i0 = 0, i1 = 0, i2 = 0;
        for (long i = 0; i < sz1; ++i) {
            for (long j = 0; j < sz3; ++j) {
                i1 += filterCentre;
                for (long k = filterCentre; k < endIndex; ++k) {
                    double& t = tmp[static_cast<std::size_t>(i1)];
                    t = 0.0;
                    long q = 0;
                    for (long pp = szf2 - 1; pp >= 0; --pp, ++q) t += at(in, i0 + q) * at(filter2, pp);
                    ++i0;
                    ++i1;
                }
                i0 += filterCentre + filterCentre;
                i1 += filterCentre;
            }
        }
        const std::vector<double> tmp2(tmp);
        filterCentre = szf3 / 2;
        endIndex = sz3 - filterCentre;
        for (long i = 0; i < sz1; ++i) {
            const long sl = i * sz23;
            for (long j = 0; j < sz2; ++j) {
                i1 = j + sl;
                i2 = i1;
                for (long k = 0; k < endIndex - filterCentre; ++k) {
                    double& t = tmp[static_cast<std::size_t>(i1)];
                    t = 0.0;
                    long q = 0;
                    for (long pp = szf3 - 1; pp >= 0; --pp, ++q) t += at(tmp2, i2 + q * sz2) * at(filter3, pp);
                    i1 += sz2;
                    i2 += sz2;
                }
                i1 += sz2 + filterCentre;
                i2 += sz2 + filterCentre;
            }
        }
        i2 = (szf2 - 1) / 2;
        long i3 = 0;
        for (long i = 0; i < validSlice3; ++i) {
            for (long j = 0; j < validSlice2; ++j) {
                double sum = 0.0;
                i1 = i2 + j;
                for (long k = szf1 - 1; k >= 0; --k) {
                    sum += at(tmp, i1) * at(filter1, k);
                    i1 += sz23;
                }
                out[static_cast<std::size_t>(i3)] = sum;
                ++i3;
            }
            i2 += sz2;
        }
    }
}

// rndShiftRefill: each box moves one time plane on (inplaceRotateList) and
// the freed plane is refilled.
void TurbulentDigitalFilterInletPatchField::State::shiftRefill() {
    for (int dir = 0; dir < 3; ++dir) {
        std::vector<double>& r = box[static_cast<std::size_t>(dir)];
        const long n = f2D[dir];
        std::rotate(r.begin(), r.end() - n, r.end());
        for (long i = 0; i < n; ++i) r[static_cast<std::size_t>(i)] = rnd->gauss();
    }
}

TurbulentDigitalFilterInletPatchField::~TurbulentDigitalFilterInletPatchField() = default;

TurbulentDigitalFilterInletPatchField::TurbulentDigitalFilterInletPatchField(const FvContext& ctx, label patchi,
                                                                             const PatchFieldSpec<Vec3>& spec)
    : MixedPatchField<Vec3>(ctx, patchi, Kind::fixedValue, spec, "turbulentDigitalFilterInlet"),
      s_(std::make_unique<State>()) {
    State& s = *s_;
    const std::string type = "turbulentDigitalFilterInlet";
    const Patch& p = ctx.patches()[patchi];
    s.where = "patch " + p.name + ": " + type;
    if (!spec.dict) throw std::runtime_error(s.where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    if (parallel::active()) io::refuse(type, s.where + " in a decomposed run");
    const PolyMesh* pm = ctx.registry().polyMesh();
    if (!pm) io::refuse(type, s.where + " with this solver");

    const std::string variant = d.found("variant") ? d.get<std::string>("variant") : "digitalFilter";
    if (variant == "forwardStepwise" || variant == "reducedDigitalFilter" || variant == "FSM")
        s.fsm = true;
    else if (variant != "digitalFilter" && variant != "DFM")
        throw std::runtime_error(s.where + ": unknown variant " + variant +
                                 " (digitalFilter, DFM, forwardStepwise, reducedDigitalFilter, FSM)");
    s.isGaussian = s.fsm ? false : d.getOrDefault<bool>("isGaussian", true);
    if (s.fsm)
        if (const io::Entry* e = d.findEntry("isGaussian")) e->markUsed();
    const bool fixedSeed = d.getOrDefault<bool>("isFixedSeed", true);
    s.isContinuous = d.getOrDefault<bool>("isContinuous", false);
    s.isCorrectedFlowRate = d.getOrDefault<bool>("isCorrectedFlowRate", true);
    (void)d.getOrDefault<bool>("isInsideMesh", false);
    const bool taylor = d.getOrDefault<bool>("isTaylorHypot", true);
    const std::string mapMethod = d.found("mapMethod") ? d.get<std::string>("mapMethod") : "nearestCell";
    const double tiny = d.getOrDefault<double>("threshold", 1e-8);
    s.patchNormalSpeed = d.get<double>("patchNormalSpeed");
    if (!(s.patchNormalSpeed >= tiny)) throw std::runtime_error(s.where + ": patchNormalSpeed below threshold");
    s.modelConst = d.getOrDefault<double>("modelConst", -0.5 * kPi);
    if (const io::Entry* e = d.findEntry("perturb")) e->markUsed();
    s.rnd = std::make_unique<GaussRng>(fixedSeed ? 1234u : static_cast<std::uint32_t>(std::time(nullptr)));
    {
        io::TokenStream ts(d.lookupStream("planeDivisions"), s.where + "/planeDivisions");
        ts.expectPunct('(');
        double a = 0, b = 0;
        io::readValue(ts, a);
        io::readValue(ts, b);
        ts.expectPunct(')');
        s.nx = long(a);
        s.ny = long(b);
        if (!(tiny < double(std::min(s.nx, s.ny))))
            throw std::runtime_error(s.where + ": planeDivisions must be positive");
    }

    const label n = p.size;
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    std::vector<D3> Cf(static_cast<std::size_t>(n));
    s.Sf.resize(static_cast<std::size_t>(n));
    std::vector<double> magSf(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(p.start + i);
        Cf[static_cast<std::size_t>(i)] = toD3(g.faceCentres[k]);
        s.Sf[static_cast<std::size_t>(i)] = toD3(g.faceAreas[k]);
        magSf[static_cast<std::size_t>(i)] = mag(s.Sf[static_cast<std::size_t>(i)]);
    }
    // computePatchNormal: -gAverage(nf), normalised.
    D3 nf;
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        nf = nf + D3{s.Sf[k].x / magSf[k], s.Sf[k].y / magSf[k], s.Sf[k].z / magSf[k]};
    }
    nf = D3{nf.x / double(n), nf.y / double(n), nf.z / double(n)};
    nf = -1.0 * nf;
    {
        const double m = mag(nf);
        nf = m < kRootVSmall ? D3{} : D3{nf.x / m, nf.y / m, nf.z / m};
    }

    // patchIndexPairs: the virtual-grid cell of each face. As v1912 the
    // local position of face i is that of patch point i (meshPoints order),
    // in axes with z along the normal and x along the axis least aligned
    // with it.
    {
        int minCmpt = 0;
        double minMag = std::fabs(nf[0]);
        for (int c = 1; c < 3; ++c)
            if (std::fabs(nf[c]) < minMag) {
                minMag = std::fabs(nf[c]);
                minCmpt = c;
            }
        D3 e2;
        e2[minCmpt] = 1;
        e2 = e2 - dot(nf, e2) * nf;
        const double m1 = mag(nf);
        const D3 ax1{nf.x / m1, nf.y / m1, nf.z / m1};
        D3 ax2 = e2 - dot(ax1, e2) * ax1;
        const double m2 = mag(ax2);
        ax2 = D3{ax2.x / m2, ax2.y / m2, ax2.z / m2};
        const D3 ax3 = cross(ax1, ax2);
        const Patch& pp = pm->patches.at(static_cast<std::size_t>(patchi));
        std::vector<label> meshPoints;
        std::vector<char> seen(pm->points.size(), 0);
        for (label i = 0; i < n; ++i) {
            const label f = pp.start + i;
            const label* fv = pm->face(f);
            for (label k = 0; k < pm->faceSize(f); ++k)
                if (!seen[static_cast<std::size_t>(fv[k])]) {
                    seen[static_cast<std::size_t>(fv[k])] = 1;
                    meshPoints.push_back(fv[k]);
                }
        }
        std::vector<D3> local(meshPoints.size());
        D3 bbMin{1e300, 1e300, 1e300}, bbMax{-1e300, -1e300, -1e300};
        for (std::size_t k = 0; k < meshPoints.size(); ++k) {
            const D3 q = toD3(pm->points[static_cast<std::size_t>(meshPoints[k])]);
            local[k] = {dot(ax2, q), dot(ax3, q), dot(ax1, q)};
            for (int c = 0; c < 3; ++c) {
                bbMin[c] = std::min(bbMin[c], local[k][c]);
                bbMax[c] = std::max(bbMax[c], local[k][c]);
            }
        }
        s.invDelta[0] = double(s.nx) / (bbMax[0] - bbMin[0]);
        s.invDelta[1] = double(s.ny) / (bbMax[1] - bbMin[1]);
        // v1912 reads past the end of its grid where such a point lies on
        // the far edge of the patch (undefined): those faces take the last
        // row's cell instead.
        s.indexPairs.resize(static_cast<std::size_t>(n));
        label outside = 0;
        for (label i = 0; i < n; ++i) {
            const D3& q = local.at(static_cast<std::size_t>(i));
            const long j = long((q[0] - bbMin[0]) * s.invDelta[0]);
            const long k = long((q[1] - bbMin[1]) * s.invDelta[1]);
            long idx = k * s.nx + j;
            if (idx >= s.nx * s.ny || idx < 0) {
                idx = (s.ny - 1) * s.nx + std::min(std::max(j, 0L), s.nx - 1);
                ++outside;
            }
            s.indexPairs[static_cast<std::size_t>(i)] = {i, static_cast<label>(idx)};
        }
        if (outside > 0)
            io::notices().approximated(
                "0/" + spec.fieldName, "boundaryField/" + p.name,
                type + ": " + std::to_string(outside) +
                    " faces map outside the virtual grid in v1912 (it locates face i by patch point i and reads "
                    "past the end of its random-number plane there); they take the last grid row");
    }

    // R (Lund-Wu-Squires transform) and UMean.
    std::vector<label> nearest;
    const std::string bdDir = boundaryDataDir(ctx.registry().dataDir(), p.name);
    const std::string log = "Turbulent DFM/FSM patch " + p.name + ": Interpolating field ";
    const std::vector<double> R = entryOrBoundaryData(d, "R", 6, n, bdDir, Cf, nearest, mapMethod, type, s.where, log);
    s.lws.resize(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        const double xx = R[6 * k], xy = R[6 * k + 1], xz = R[6 * k + 2], yy = R[6 * k + 3], yz = R[6 * k + 4],
                     zz = R[6 * k + 5];
        const std::string at = s.where + ": Reynolds stress at face " + std::to_string(i);
        if (xx <= 0) throw std::runtime_error(at + ": Rxx must be positive");
        if (yy < 0 || zz < 0) throw std::runtime_error(at + ": Ryy and Rzz cannot be negative");
        const double term0 = xx * yy - xy * xy;
        if (term0 <= 0) throw std::runtime_error(at + ": Rxx*Ryy - Rxy^2 must be positive");
        const double term1 = zz - xz * xz / xx;
        const double t2 = yz - xy * xz / (xx * term0);
        if (term1 - t2 * t2 < 0) throw std::runtime_error(at + ": the stress is not realisable");
        Sym& l = s.lws[k];
        l[0] = std::sqrt(xx);
        l[1] = xy / l[0];
        l[2] = xz / l[0];
        l[3] = std::sqrt(yy - l[1] * l[1]);
        l[4] = (yz - l[1] * l[2]) / l[3];
        l[5] = std::sqrt(zz - l[2] * l[2] - l[4] * l[4]);
    }
    const std::vector<double> UM =
        entryOrBoundaryData(d, "UMean", 3, n, bdDir, Cf, nearest, mapMethod, type, s.where, log);
    s.UMean.resize(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        s.UMean[k] = {UM[3 * k], UM[3 * k + 1], UM[3 * k + 2]};
    }

    // L: length scales in units of time steps and virtual cells.
    {
        std::vector<double> Lb(9);
        io::TokenStream ts(d.lookupStream("L"), s.where + "/L");
        ts.expectPunct('(');
        for (double& x : Lb) io::readValue(ts, x);
        ts.expectPunct(')');
        if (!(tiny < *std::min_element(Lb.begin(), Lb.end())))
            throw std::runtime_error(s.where + ": every L component must exceed the threshold");
        for (int i = 0; i < 9; ++i) s.L[i] = Lb[static_cast<std::size_t>(i)];
        if (taylor)
            for (int i = 0; i < 3; ++i) s.L[i] /= s.patchNormalSpeed;
        const double invDeltaT = 1.0 / ctx.registry().deltaT();
        for (int i = 0; i < 3; ++i) {
            s.L[i] *= invDeltaT;
            s.L[3 + i] *= s.invDelta[0];
            s.L[6 + i] *= s.invDelta[1];
        }
    }
    // const1FSM and const2FSM weight the forward-stepwise blend, which has
    // no effect in v1912 (see updateCoeffs).
    for (const char* k : {"const1FSM", "const2FSM"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();
    // Random-number boxes: time x plane-direction-1 x plane-direction-2.
    {
        const long init = s.fsm ? 1 : 0;
        const int from = s.fsm ? 3 : 0;
        const long lenGrid[3] = {1, s.nx, s.ny};
        for (int i = 0; i < 9; ++i) s.lenBox[i] = init;
        for (int i = from; i < 9; ++i) s.lenBox[i] = lenGrid[i / 3] + 4 * long(std::ceil(s.L[i]));
        for (int c = 0; c < 3; ++c) {
            s.f2D[c] = s.lenBox[3 + c] * s.lenBox[6 + c];
            s.f3D[c] = s.f2D[c] * s.lenBox[c];
        }
    }
    // The boxes are filled even when isContinuous reads them back (v1912
    // evaluates the fill as the default argument of the lookup).
    s.box.resize(3);
    for (int c = 0; c < 3; ++c) {
        s.box[static_cast<std::size_t>(c)].resize(static_cast<std::size_t>(s.f3D[c]));
        for (double& x : s.box[static_cast<std::size_t>(c)]) x = s.rnd->gauss();
    }
    if (s.isContinuous && d.found("randomBox")) {
        s.box = readListList(d, "randomBox");
        bool ok = s.box.size() == 3;
        for (int c = 0; ok && c < 3; ++c) ok = long(s.box[static_cast<std::size_t>(c)].size()) == s.f3D[c];
        if (!ok) throw std::runtime_error(s.where + ": randomBox does not fit the planeDivisions and L");
    } else if (const io::Entry* e = d.findEntry("randomBox")) {
        e->markUsed();
    }
    // Filter coefficients.
    s.filter.assign(9, std::vector<double>(1, 1.0));
    for (int dir = s.fsm ? 3 : 0; dir < 9; ++dir) {
        const long nn = long(std::ceil(s.L[dir]));
        const long twiceN = 4 * nn;
        std::vector<double> f(static_cast<std::size_t>(twiceN + 1));
        for (std::size_t k = 0; k < f.size(); ++k) f[k] = -2 * double(nn) + double(k);
        const double nSqr = double(nn * nn);
        double fSum = 0;
        std::vector<double>& out = s.filter[static_cast<std::size_t>(dir)];
        out.resize(f.size());
        if (s.isGaussian) {
            for (double x : f) {
                const double e = std::exp(s.modelConst * (x * x) / nSqr);
                fSum += e * e;
            }
            fSum = std::sqrt(fSum);
            for (std::size_t k = 0; k < f.size(); ++k) out[k] = std::exp(s.modelConst * (f[k] * f[k]) / nSqr) / fSum;
        } else {
            for (double x : f) {
                const double e = std::exp(s.modelConst * std::fabs(x) / double(nn));
                fSum += e * e;
            }
            fSum = std::sqrt(fSum);
            for (std::size_t k = 0; k < f.size(); ++k)
                out[k] = std::exp(s.modelConst * std::fabs(f[k]) / double(nn)) / fSum;
        }
    }
    s.filtered.assign(3, std::vector<double>(static_cast<std::size_t>(s.nx * s.ny), 0.0));
    // U0 of the forward-stepwise variant: drawn, never used.
    if (s.fsm)
        for (label i = 0; i < 3 * n; ++i) s.rnd->gauss();
    if (s.isCorrectedFlowRate) {
        double q = 0;
        for (label i = 0; i < n; ++i)
            q += dot(s.UMean[static_cast<std::size_t>(i)], nf) * magSf[static_cast<std::size_t>(i)];
        s.initialFlowRate = q;
    }
}

void TurbulentDigitalFilterInletPatchField::updateCoeffs(const PatchUpdateArgs&) {
    State& s = *s_;
    const FieldRegistry& reg = ctx_.registry();
    if (curTimeIndex_ == reg.timeIndex()) return;
    const label n = size_;
    s.embedTwoPointCorrs();
    s.shiftRefill();
    std::vector<D3> U(static_cast<std::size_t>(n));
    for (const auto& [f, idx] : s.indexPairs) {
        D3& u = U[static_cast<std::size_t>(f)];
        u.x = s.filtered[0].at(static_cast<std::size_t>(idx));
        u.y = s.filtered[1].at(static_cast<std::size_t>(idx));
        u.z = s.filtered[2].at(static_cast<std::size_t>(idx));
    }
    // computeFSM: v1912 assigns U0 c1 + U c2 to U.component(dir), a
    // temporary copy, so the forward-stepwise blend leaves U unchanged (the
    // variant differs from digitalFilter only by its single time plane and
    // exponential filters). Its U0 draws still advance the random stream.
    for (label i = 0; i < n; ++i) {
        D3& u = U[static_cast<std::size_t>(i)];
        const Sym& l = s.lws[static_cast<std::size_t>(i)];
        u.z = u.x * l[2] + u.y * l[4] + u.z * l[5];
        u.y = u.x * l[1] + u.y * l[3];
        u.x = u.x * l[0];
        u = u + s.UMean[static_cast<std::size_t>(i)];
    }
    if (s.isCorrectedFlowRate) {
        double q = 0;
        for (label i = 0; i < n; ++i)
            q += dot(U[static_cast<std::size_t>(i)], -1.0 * s.Sf[static_cast<std::size_t>(i)]);
        const double f = s.initialFlowRate / q;
        for (D3& u : U) u = u * f;
    }
    std::vector<Vec3> out(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const D3& u = U[static_cast<std::size_t>(i)];
        out[static_cast<std::size_t>(i)] = Vec3{scalar(u.x), scalar(u.y), scalar(u.z)};
    }
    refValue().assign(out);
    curTimeIndex_ = reg.timeIndex();
}

// isContinuous: the random boxes are written for a restart.
std::vector<std::pair<std::string, std::string>> TurbulentDigitalFilterInletPatchField::stateEntries() const {
    if (!s_->isContinuous) return {};
    std::string t = "3\n(\n";
    char buf[40];
    for (const auto& b : s_->box) {
        t += std::to_string(b.size()) + "\n(\n";
        for (double x : b) {
            std::snprintf(buf, sizeof buf, "%.17g\n", x);
            t += buf;
        }
        t += ")\n";
    }
    t += ")";
    return {{"randomBox", t}};
}

// ------------------------------------- turbulentDigitalFilterInlet (v2412)
namespace {

// Area of the part of a convex polygon (2-D) inside [y0,y1] x [z0,z1].
double clippedArea(std::vector<std::array<double, 2>> poly, double y0, double y1, double z0, double z1) {
    auto clip = [&](int c, double v, bool keepAbove) {
        std::vector<std::array<double, 2>> out;
        const std::size_t m = poly.size();
        for (std::size_t i = 0; i < m; ++i) {
            const auto& a = poly[i];
            const auto& b = poly[(i + 1) % m];
            const bool ina = keepAbove ? a[c] >= v : a[c] <= v;
            const bool inb = keepAbove ? b[c] >= v : b[c] <= v;
            if (ina) out.push_back(a);
            if (ina != inb) {
                const double s = (v - a[c]) / (b[c] - a[c]);
                std::array<double, 2> q;
                q[c] = v;
                q[1 - c] = a[1 - c] + s * (b[1 - c] - a[1 - c]);
                out.push_back(q);
            }
        }
        poly.swap(out);
    };
    clip(0, y0, true);
    if (poly.size() >= 3) clip(0, y1, false);
    if (poly.size() >= 3) clip(1, z0, true);
    if (poly.size() >= 3) clip(1, z1, false);
    if (poly.size() < 3) return 0;
    double a = 0;
    for (std::size_t i = 0; i < poly.size(); ++i) {
        const auto& p = poly[i];
        const auto& q = poly[(i + 1) % poly.size()];
        a += p[0] * q[1] - q[0] * p[1];
    }
    return 0.5 * std::fabs(a);
}

}  // namespace

namespace {

// The v2412 IntegralScaleBox of a field with nc components (1 or 3).
struct DigitalFilter2412Box {
    std::string where;
    int nc = 3;
    bool gaussian = true, fsm = false, initialised = false;
    long nx = 0, ny = 0;
    std::vector<double> Lin;  // time scales, then the two plane directions; nc each
    // Local axes (e1 along the inward normal).
    D3 e1, e2, e3;
    double bbSpan[3] = {}, bbMin[3] = {};
    double delta[2] = {};
    std::vector<long> spans;
    std::vector<std::vector<double>> kernel, box;
    // AMI from the virtual patch: per face, virtual faces and weights.
    std::vector<label> amiStart, amiFace;
    std::vector<double> amiWeight;
    std::vector<double> C1, C2, slice;
    std::vector<D3> Cf, Sf;
    std::vector<double> magSf;
    D3 patchNormal;
    std::vector<std::vector<std::array<double, 2>>> facePolys;  // in (e2, e3)
    std::unique_ptr<GaussRng> rnd;
    std::unique_ptr<PatchFunction1Values> mean, R;

    std::size_t ix(int i) const { return static_cast<std::size_t>(i); }
    std::vector<double> convert(double deltaT) const {
        std::vector<double> Ls(Lin);
        for (int dir = 0; dir < nc; ++dir) {
            Ls[ix(dir)] /= deltaT;
            Ls[ix(dir + nc)] /= delta[0];
            Ls[ix(dir + 2 * nc)] /= delta[1];
        }
        return Ls;
    }
    void calcC1C2(double deltaT) {
        const std::vector<double> Ls = convert(deltaT);
        constexpr double c1 = -0.25 * kPi, c2 = -0.5 * kPi;
        C1.assign(ix(nc), 0.0);
        C2.assign(ix(nc), 0.0);
        for (int i = 0; i < nc; ++i) {
            C1[ix(i)] = std::exp(c1 / Ls[ix(i)]);
            C2[ix(i)] = std::sqrt(1.0 - std::exp(c2 / Ls[ix(i)]));
        }
    }
    void initialise(double deltaT);
    // The box convolved: nc values per virtual face.
    std::vector<double> convolve() const;
};

void DigitalFilter2412Box::initialise(double deltaT) {
    const int nL = 3 * nc;
    const std::vector<double> Ls = convert(deltaT);
    // calcSpans
    const long slice3[3] = {1, nx, ny};
    spans.assign(ix(nL), 1);
    for (int i = fsm ? nc : 0; i < nL; ++i) spans[ix(i)] = slice3[i / nc] + 4 * long(std::ceil(Ls[ix(i)]));
    // calcKernel
    kernel.assign(ix(nL), std::vector<double>(1, 1.0));
    constexpr double C = -0.5 * kPi;
    for (int dir = fsm ? nc : 0; dir < nL; ++dir) {
        const long n = long(std::ceil(Ls[ix(dir)]));
        std::vector<double>& k = kernel[static_cast<std::size_t>(dir)];
        k.resize(static_cast<std::size_t>(4 * n + 1));
        for (std::size_t i = 0; i < k.size(); ++i) k[i] = -2 * double(n) + double(i);
        double kSum = 0;
        if (gaussian) {
            const double nSqr = double(n * n);
            for (double x : k) {
                const double e = std::exp(C * (x * x) / nSqr);
                kSum += e * e;
            }
            kSum = std::sqrt(kSum);
            for (double& x : k) x = std::exp(C * (x * x) / nSqr) / kSum;
        } else {
            for (double x : k) {
                const double e = std::exp(C * std::fabs(x) / double(n));
                kSum += e * e;
            }
            kSum = std::sqrt(kSum);
            for (double& x : k) x = std::exp(C * std::fabs(x) / double(n)) / kSum;
        }
    }
    // calcBox
    box.resize(ix(nc));
    for (int dir = 0; dir < nc; ++dir) {
        std::vector<double>& b = box[ix(dir)];
        b.resize(static_cast<std::size_t>(spans[ix(dir)] * spans[ix(dir + nc)] * spans[ix(dir + 2 * nc)]));
        for (double& x : b) x = rnd->gauss();
    }
    if (fsm) {
        calcC1C2(deltaT);
        slice.assign(Cf.size() * ix(nc), 0.0);
    }
    initialised = true;
}

std::vector<double> DigitalFilter2412Box::convolve() const {
    std::vector<double> outFld(static_cast<std::size_t>(nx * ny) * ix(nc));
    for (int dir = 0; dir < nc; ++dir) {
        const std::vector<double>& in = box[static_cast<std::size_t>(dir)];
        const std::vector<double>& kernel1 = kernel[static_cast<std::size_t>(dir)];
        const std::vector<double>& kernel2 = kernel[ix(dir + nc)];
        const std::vector<double>& kernel3 = kernel[ix(dir + 2 * nc)];
        const long szk1 = long(kernel1.size()), szk2 = long(kernel2.size()), szk3 = long(kernel3.size());
        const long sz1 = spans[ix(dir)], sz2 = spans[ix(dir + nc)], sz3 = spans[ix(dir + 2 * nc)];
        const long sz23 = sz2 * sz3, sz123 = sz1 * sz23;
        const long validSlice2 = sz2 - (szk2 - 1), validSlice3 = sz3 - (szk3 - 1);
        const auto at = [](const std::vector<double>& v, long i) { return v[static_cast<std::size_t>(i)]; };
        std::vector<double> tmp(static_cast<std::size_t>(sz123), 0.0);
        {
            const long fc = szk2 / 2, endIndex = sz2 - fc;
            long i0 = 0, i1 = 0;
            for (long i = 0; i < sz1; ++i) {
                for (long j = 0; j < sz3; ++j) {
                    i1 += fc;
                    for (long k = fc; k < endIndex; ++k) {
                        double& t = tmp[static_cast<std::size_t>(i1)];
                        long q = 0;
                        for (long p = szk2 - 1; p >= 0; --p, ++q) t += at(in, i0 + q) * at(kernel2, p);
                        ++i0;
                        ++i1;
                    }
                    i0 += 2 * fc;
                    i1 += fc;
                }
            }
        }
        {
            const std::vector<double> tmp2(tmp);
            const long fc = szk3 / 2, endIndex = sz3 - fc;
            for (long i = 0; i < sz1; ++i) {
                const long sl = i * sz23;
                for (long j = 0; j < sz2; ++j) {
                    long i1 = j + sl, i2 = i1;
                    for (long k = 0; k < endIndex - fc; ++k) {
                        double& t = tmp[static_cast<std::size_t>(i1)];
                        t = 0;
                        for (long p = szk3 - 1, q = 0; p >= 0; --p, ++q) t += at(tmp2, i2 + q * sz2) * at(kernel3, p);
                        i1 += sz2;
                        i2 += sz2;
                    }
                }
            }
        }
        {
            long i2 = (szk2 - 1) / 2, i3 = 0;
            for (long i = 0; i < validSlice3; ++i) {
                for (long j = 0; j < validSlice2; ++j) {
                    double sum = 0;
                    long i1 = i2 + j;
                    for (long k = szk1 - 1; k >= 0; --k) {
                        sum += at(tmp, i1) * at(kernel1, k);
                        i1 += sz23;
                    }
                    outFld[static_cast<std::size_t>(i3) * ix(nc) + ix(dir)] = sum;
                    ++i3;
                }
                i2 += sz2;
            }
        }
    }
    return outFld;
}

}  // namespace

template <class T>
struct TurbulentDigitalFilterInlet2412PatchField<T>::State : DigitalFilter2412Box {};

template <class T>
TurbulentDigitalFilterInlet2412PatchField<T>::~TurbulentDigitalFilterInlet2412PatchField() = default;

template <class T>
TurbulentDigitalFilterInlet2412PatchField<T>::TurbulentDigitalFilterInlet2412PatchField(const FvContext& ctx,
                                                                                        label patchi,
                                                                                        const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, spec, "turbulentDigitalFilterInlet"),
      s_(std::make_unique<State>()) {
    State& s = *s_;
    s.nc = FieldTraits<T>::nComponents;
    s.Lin.assign(static_cast<std::size_t>(3 * s.nc), 0.0);
    const std::string type = "turbulentDigitalFilterInlet";
    const Patch& p = ctx.patches()[patchi];
    s.where = "patch " + p.name + ": " + type;
    if (!spec.dict) throw std::runtime_error(s.where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    const PolyMesh* pm = ctx.registry().polyMesh();
    if (!pm) io::refuse(type, s.where + " with this solver");
    if (d.found("coordinateSystem")) io::refuse(type, s.where + " with a coordinateSystem");
    if (io::esiVersion() >= 2606)
        io::notices().add({io::NoticeKind::approximated, d.sourceName(), d.path(),
                           "turbulentDigitalFilterInlet uses OpenFOAM v2412's random sequence: the statistics are "
                           "those of v2606, the fluctuations are not the same ones"});
    bool nearestFace = false;
    {
        const std::string ami = d.found("AMIMethod") ? d.get<std::string>("AMIMethod") : "faceAreaWeightAMI";
        if (ami != "faceAreaWeightAMI" && ami != "nearestFaceAMI")
            io::refuse(type, s.where + ": AMIMethod " + ami + " (faceAreaWeightAMI nearestFaceAMI)");
        nearestFace = ami == "nearestFaceAMI";
        if (nearestFace && d.found("maxDistance2")) io::refuse(type, s.where + ": nearestFaceAMI with maxDistance2");
        if (!d.getOrDefault<bool>("requireMatch", true)) io::refuse(type, s.where + " with requireMatch false");
        if (d.getOrDefault<double>("lowWeightCorrection", -1) > 0)
            io::refuse(type, s.where + " with lowWeightCorrection");
    }
    const std::string kt = d.found("kernelType") ? d.get<std::string>("kernelType") : "Gaussian";
    if (kt == "Gaussian")
        s.gaussian = true;
    else if (kt == "exponential")
        s.gaussian = false;
    else
        throw std::runtime_error(s.where + ": unknown kernelType " + kt + " (Gaussian exponential)");
    s.fsm = d.getOrDefault<bool>("fsm", false);
    {
        io::TokenStream ts(d.lookupStream("n"), s.where + "/n");
        ts.expectPunct('(');
        double a = 0, b = 0;
        io::readValue(ts, a);
        io::readValue(ts, b);
        ts.expectPunct(')');
        s.nx = long(a);
        s.ny = long(b);
        if (std::min(s.nx, s.ny) <= 0)
            throw std::runtime_error(s.where + ": number of faces on box inlet plane has non-positive input");
    }
    {
        io::TokenStream ts(d.lookupStream("L"), s.where + "/L");
        ts.expectPunct('(');
        for (double& x : s.Lin) io::readValue(ts, x);
        ts.expectPunct(')');
        if (*std::min_element(s.Lin.begin(), s.Lin.end()) < kRootVSmall)
            throw std::runtime_error(s.where + ": integral scale set contains a very small input");
    }
    // v2412 seeds its generator with time(0).
    // (In a decomposed run the master's generator fills the box, so its
    // seed goes to every processor, each of which fills the same box.)
    {
        std::int64_t seed = std::int64_t(std::time(nullptr));
        if (parallel::active()) parallel::broadcastBytes(&seed, sizeof seed);
        s.rnd = std::make_unique<GaussRng>(static_cast<std::uint32_t>(static_cast<std::int32_t>(seed)));
    }

    const label n = p.size;
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    s.Cf.resize(static_cast<std::size_t>(n));
    s.Sf.resize(static_cast<std::size_t>(n));
    s.magSf.resize(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(p.start + i);
        s.Cf[static_cast<std::size_t>(i)] = toD3(g.faceCentres[k]);
        s.Sf[static_cast<std::size_t>(i)] = toD3(g.faceAreas[k]);
        s.magSf[static_cast<std::size_t>(i)] = mag(s.Sf[static_cast<std::size_t>(i)]);
    }
    // -gAverage(nf), normalised (calcPatchNormal and the box axes).
    D3 nf;
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        nf = nf + D3{s.Sf[k].x / s.magSf[k], s.Sf[k].y / s.magSf[k], s.Sf[k].z / s.magSf[k]};
    }
    {
        // gAverage: gSum over the processors' faces / their total count.
        const std::vector<double> g = parallel::treeSum({nf.x, nf.y, nf.z});
        const double nAll = parallel::active() ? double(parallel::sum(static_cast<long long>(n))) : double(n);
        nf = D3{g[0] / nAll, g[1] / nAll, g[2] / nAll};
    }
    nf = D3{-nf.x, -nf.y, -nf.z};
    {
        const double m = mag(nf);
        nf = m < kRootVSmall ? D3{} : D3{nf.x / m, nf.y / m, nf.z / m};
    }
    s.patchNormal = nf;
    {
        double err = 0;
        for (label i = 0; i < n; ++i) {
            const auto k = static_cast<std::size_t>(i);
            const D3 u{nf.x + s.Sf[k].x / s.magSf[k], nf.y + s.Sf[k].y / s.magSf[k], nf.z + s.Sf[k].z / s.magSf[k]};
            err = std::max(err, dot(u, u));
        }
        if (err > 1e-15)
            io::notices().approximated("0/" + spec.fieldName, "boundaryField/" + p.name,
                                       type +
                                           ": the patch is not planar; the virtual patch lies in the plane "
                                           "of the lowest point along the mean normal, as in v2412");
    }
    // calcCoordinateSystem: cartesian(0, e3 = nf ^ e2, e1 = nf) with e2
    // along the axis least aligned with nf (axes::rotation, E3_E1).
    {
        int minCmpt = 0;
        double minMag = std::fabs(nf[0]);
        for (int c = 1; c < 3; ++c)
            if (std::fabs(nf[c]) < minMag) {
                minMag = std::fabs(nf[c]);
                minCmpt = c;
            }
        D3 e2;
        e2[minCmpt] = 1;
        e2 = e2 - dot(nf, e2) * nf;
        const D3 axis = cross(nf, e2);
        const double m1 = mag(axis);
        const D3 ax1{axis.x / m1, axis.y / m1, axis.z / m1};
        D3 ax2 = nf - dot(nf, ax1) * ax1;
        const double m2 = mag(ax2);
        ax2 = D3{ax2.x / m2, ax2.y / m2, ax2.z / m2};
        s.e1 = ax2;
        s.e2 = cross(ax1, ax2);
        s.e3 = ax1;
    }
    // calcBoundBox over the patch points (meshPoints order).
    const Patch& pp = pm->patches.at(static_cast<std::size_t>(patchi));
    {
        std::vector<char> seen(pm->points.size(), 0);
        double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
        s.facePolys.resize(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) {
            const label f = pp.start + i;
            const label* fv = pm->face(f);
            auto& poly = s.facePolys[static_cast<std::size_t>(i)];
            for (label k = 0; k < pm->faceSize(f); ++k) {
                const D3 q = toD3(pm->points[static_cast<std::size_t>(fv[k])]);
                const double l[3] = {dot(s.e1, q), dot(s.e2, q), dot(s.e3, q)};
                poly.push_back({l[1], l[2]});
                if (!seen[static_cast<std::size_t>(fv[k])]) {
                    seen[static_cast<std::size_t>(fv[k])] = 1;
                    for (int c = 0; c < 3; ++c) {
                        lo[c] = std::min(lo[c], l[c]);
                        hi[c] = std::max(hi[c], l[c]);
                    }
                }
            }
        }
        if (parallel::active())  // (a globally reduced boundBox)
            for (int c = 0; c < 3; ++c) {
                lo[c] = parallel::min(lo[c]);
                hi[c] = parallel::max(hi[c]);
            }
        for (int c = 0; c < 3; ++c) {
            s.bbSpan[c] = hi[c] - lo[c];
            s.bbMin[c] = lo[c];
        }
        s.delta[0] = s.bbSpan[1] / double(s.nx);
        s.delta[1] = s.bbSpan[2] / double(s.ny);
    }
    if (nearestFace) {
        // nearestFaceAMI: each face takes the virtual face nearest to its
        // centre, weight 1. The virtual faces tile the plane, so that is the
        // one holding the centre's projection; a centre on a virtual face's
        // edge is equally near two or four of them, and which one OpenFOAM's
        // octree search returns is not reproduced: refused.
        s.amiStart.assign(1, 0);
        for (label i = 0; i < n; ++i) {
            const D3& c = s.Cf[static_cast<std::size_t>(i)];
            const double y = (dot(s.e2, c) - s.bbMin[1]) / s.delta[0];
            const double z = (dot(s.e3, c) - s.bbMin[2]) / s.delta[1];
            const long ii = std::clamp(long(std::floor(y)), 0L, s.nx - 1);
            const long j = std::clamp(long(std::floor(z)), 0L, s.ny - 1);
            const double fy = y - double(ii), fz = z - double(j);
            const double tol = 1e-8;
            if ((fy < tol && ii > 0) || (fy > 1 - tol && ii < s.nx - 1) || (fz < tol && j > 0) ||
                (fz > 1 - tol && j < s.ny - 1))
                io::refuse(type, s.where + ": nearestFaceAMI with face " + std::to_string(i) +
                                     "'s centre on an edge of the virtual patch's faces");
            s.amiFace.push_back(static_cast<label>(j * s.nx + ii));
            s.amiWeight.push_back(1.0);
            s.amiStart.push_back(static_cast<label>(s.amiFace.size()));
        }
        s.facePolys.clear();
        s.facePolys.shrink_to_fit();
    } else {
        // faceAreaWeightAMI from the virtual patch (nx x ny rectangles in the
        // patch plane) to the patch faces: overlaps above 1e-6 of the face
        // area, weights normalised by their sum (requireMatch).
        s.amiStart.assign(1, 0);
        for (label i = 0; i < n; ++i) {
            const auto& poly = s.facePolys[static_cast<std::size_t>(i)];
            double ylo = 1e300, yhi = -1e300, zlo = 1e300, zhi = -1e300;
            for (const auto& q : poly) {
                ylo = std::min(ylo, q[0]);
                yhi = std::max(yhi, q[0]);
                zlo = std::min(zlo, q[1]);
                zhi = std::max(zhi, q[1]);
            }
            const long i0 = std::max(0L, long(std::floor((ylo - s.bbMin[1]) / s.delta[0])) - 1);
            const long i1 = std::min(s.nx - 1, long(std::floor((yhi - s.bbMin[1]) / s.delta[0])) + 1);
            const long j0 = std::max(0L, long(std::floor((zlo - s.bbMin[2]) / s.delta[1])) - 1);
            const long j1 = std::min(s.ny - 1, long(std::floor((zhi - s.bbMin[2]) / s.delta[1])) + 1);
            const std::size_t first = s.amiFace.size();
            double sum = 0;
            for (long j = j0; j <= j1; ++j)
                for (long ii = i0; ii <= i1; ++ii) {
                    const double a = clippedArea(
                        poly, s.bbMin[1] + double(ii) * s.delta[0], s.bbMin[1] + double(ii + 1) * s.delta[0],
                        s.bbMin[2] + double(j) * s.delta[1], s.bbMin[2] + double(j + 1) * s.delta[1]);
                    if (a / s.magSf[static_cast<std::size_t>(i)] > 1e-6) {
                        s.amiFace.push_back(static_cast<label>(j * s.nx + ii));
                        s.amiWeight.push_back(a);
                        sum += a;
                    }
                }
            if (s.amiFace.size() == first)
                throw std::runtime_error(s.where + ": face " + std::to_string(i) +
                                         " does not overlap the virtual patch");
            for (std::size_t k = first; k < s.amiWeight.size(); ++k) s.amiWeight[k] /= sum;
            s.amiStart.push_back(static_cast<label>(s.amiFace.size()));
        }
        s.facePolys.clear();
        s.facePolys.shrink_to_fit();
    }
    const std::string bdDir = boundaryDataDir(ctx.registry().dataDir(), p.name);
    s.mean = std::make_unique<PatchFunction1Values>(d, "mean", s.nc, n, bdDir, s.Cf, type, s.where);
    s.R = std::make_unique<PatchFunction1Values>(d, "R", s.nc == 3 ? 6 : 1, n, bdDir, s.Cf, type, s.where);
    // checkStresses
    if (s.nc == 1) {
        const std::vector<double> R = s.R->value(ctx.registry().time());
        if (!R.empty() && *std::min_element(R.begin(), R.end()) <= 0)
            throw std::runtime_error(s.where + ": Reynolds stresses contain at least one nonpositive element");
    } else {
        const std::vector<double> R = s.R->value(ctx.registry().time());
        for (label i = 0; i < n; ++i) {
            const auto k = static_cast<std::size_t>(i);
            const double xx = R[6 * k], xy = R[6 * k + 1], xz = R[6 * k + 2], yy = R[6 * k + 3], yz = R[6 * k + 4],
                         zz = R[6 * k + 5];
            const std::string at = s.where + ": Reynolds stress at face " + std::to_string(i);
            if (xx <= 0) throw std::runtime_error(at + ": Rxx must be positive");
            if (yy < 0 || zz < 0) throw std::runtime_error(at + ": Ryy and Rzz cannot be negative");
            const double term0 = xx * yy - xy * xy;
            if (term0 <= 0) throw std::runtime_error(at + ": Rxx*Ryy - Rxy^2 must be positive");
            const double term1 = zz - xz * xz / xx;
            const double t2 = yz - xy * xz / (xx * term0);
            if (term1 - t2 * t2 < 0) throw std::runtime_error(at + ": the stress is not realisable");
        }
    }
}

template <class T>
void TurbulentDigitalFilterInlet2412PatchField<T>::updateCoeffs(const PatchUpdateArgs&) {
    State& s = *s_;
    const FieldRegistry& reg = this->ctx_.registry();
    if (curTimeIndex_ == reg.timeIndex()) return;
    const double deltaT = reg.deltaT();
    if (!s.initialised) s.initialise(deltaT);
    const int nc = s.nc;
    const auto NC = static_cast<std::size_t>(nc);
    const auto N = static_cast<std::size_t>(this->size_);
    // mapL
    const std::vector<double> src = s.convolve();
    for (int dir = 0; dir < nc; ++dir) {
        std::vector<double>& b = s.box[static_cast<std::size_t>(dir)];
        const long sliceSpan = s.spans[s.ix(dir + nc)] * s.spans[s.ix(dir + 2 * nc)];
        std::rotate(b.begin(), b.end() - sliceSpan, b.end());
        for (long i = 0; i < sliceSpan; ++i) b[static_cast<std::size_t>(i)] = s.rnd->gauss();
    }
    std::vector<double> U(N * NC, 0.0);
    for (std::size_t i = 0; i < N; ++i)
        for (label k = s.amiStart[i]; k < s.amiStart[i + 1]; ++k) {
            const double w = s.amiWeight[static_cast<std::size_t>(k)];
            const auto v = static_cast<std::size_t>(s.amiFace[static_cast<std::size_t>(k)]);
            for (std::size_t c = 0; c < NC; ++c) U[i * NC + c] = U[i * NC + c] + w * src[v * NC + c];
        }
    if (s.fsm) {
        s.calcC1C2(deltaT);
        for (std::size_t i = 0; i < U.size(); ++i) U[i] = s.slice[i] * s.C1[i % NC] + U[i] * s.C2[i % NC];
        s.slice = U;
    }
    const double t = reg.time();
    if (nc == 1) {
        // mapR: the standard deviation; mapMean: the mean added, with no
        // flow-rate correction.
        const std::vector<double> R = s.R->value(t);
        for (std::size_t i = 0; i < N; ++i) U[i] *= std::sqrt(R[i]);
        const std::vector<double> M = s.mean->value(t);
        for (std::size_t i = 0; i < N; ++i) U[i] += M[i];
    } else {
        // mapR (Lund-Wu-Squires)
        const std::vector<double> R = s.R->value(t);
        for (std::size_t i = 0; i < N; ++i) {
            double xx = R[6 * i], xy = R[6 * i + 1], xz = R[6 * i + 2], yy = R[6 * i + 3], yz = R[6 * i + 4],
                   zz = R[6 * i + 5];
            xx = std::sqrt(xx);
            xy /= xx;
            xz /= xx;
            yy = std::sqrt(yy - xy * xy);
            yz = (yz - xy * xz) / yy;
            zz = std::sqrt(zz - xz * xz - yz * yz);
            double* u = &U[3 * i];
            u[2] = u[0] * xz + u[1] * yz + u[2] * zz;
            u[1] = u[0] * xy + u[1] * yy;
            u[0] = u[0] * xx;
        }
        // mapMean with the flow-rate correction.
        const std::vector<double> M = s.mean->value(t);
        D3 sumMA;
        double sumA = 0;
        for (std::size_t i = 0; i < N; ++i) {
            sumMA = sumMA + D3{M[3 * i] * s.magSf[i], M[3 * i + 1] * s.magSf[i], M[3 * i + 2] * s.magSf[i]};
            sumA += s.magSf[i];
        }
        {
            const std::vector<double> g = parallel::treeSum({sumMA.x, sumMA.y, sumMA.z});
            sumMA = D3{g[0], g[1], g[2]};
            sumA = parallel::treeSum({sumA})[0];
        }
        sumA += kRootVSmall;
        const D3 bulk{sumMA.x / sumA, sumMA.y / sumA, sumMA.z / sumA};
        const double bn = dot(bulk, s.patchNormal);
        double num = 0, den = 0;
        for (std::size_t i = 0; i < N; ++i) {
            num += bn * s.magSf[i];
            const D3 m{M[3 * i], M[3 * i + 1], M[3 * i + 2]};
            den += dot(m, D3{-s.Sf[i].x, -s.Sf[i].y, -s.Sf[i].z});
        }
        {
            const std::vector<double> g = parallel::treeSum({num});
            const std::vector<double> h = parallel::treeSum({den});
            num = g[0];
            den = h[0];
        }
        const double correct = num / den;
        for (std::size_t i = 0; i < U.size(); ++i) U[i] = (U[i] + M[i]) * correct;
    }
    std::vector<T> out(N);
    for (std::size_t i = 0; i < N; ++i) {
        if constexpr (FieldTraits<T>::nComponents == 1)
            out[i] = scalar(U[i]);
        else
            out[i] = Vec3{scalar(U[3 * i]), scalar(U[3 * i + 1]), scalar(U[3 * i + 2])};
    }
    this->refValue().assign(out);
    curTimeIndex_ = reg.timeIndex();
}

template class TurbulentDigitalFilterInlet2412PatchField<scalar>;
template class TurbulentDigitalFilterInlet2412PatchField<Vec3>;

}  // namespace vela::fv

// ------------------------------------------------------------ turbulentInlet
namespace vela::fv {

namespace {
constexpr int nCmpt(scalar) { return 1; }
constexpr int nCmpt(const Vec3&) { return 3; }
double& cmpt(std::array<double, 3>& a, int i) { return a[static_cast<std::size_t>(i)]; }
std::array<double, 3> toArr(scalar v) { return {double(v), 0, 0}; }
std::array<double, 3> toArr(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
template <class T>
T fromArr(const std::array<double, 3>& a);
template <>
scalar fromArr<scalar>(const std::array<double, 3>& a) {
    return scalar(a[0]);
}
template <>
Vec3 fromArr<Vec3>(const std::array<double, 3>& a) {
    return Vec3{scalar(a[0]), scalar(a[1]), scalar(a[2])};
}
}  // namespace

template <class T>
struct RandomTurbulentInletPatchField<T>::State {
    lagrangian::CloudRandom rnd{0};
    std::array<double, 3> scale{};
    double alpha = 0.1;
    std::vector<std::array<double, 3>> ref, cur;
};

template <class T>
RandomTurbulentInletPatchField<T>::RandomTurbulentInletPatchField(const FvContext& ctx, label patchi,
                                                                  const PatchFieldSpec<T>& spec)
    : MixedPatchField<T>(ctx, patchi, MixedPatchField<T>::Kind::fixedValue, spec, "turbulentInlet"),
      s_(std::make_unique<State>()) {
    State& s = *s_;
    const Patch& p = ctx.patches()[patchi];
    const std::string where = "patch " + p.name + ": turbulentInlet";
    if (!spec.dict) throw std::runtime_error(where + " needs its dictionary entries");
    const io::Dictionary& d = *spec.dict;
    // OpenFOAM draws from one generator per process, over that process's
    // faces of the patch; so does VelaCFD. v1912 seeds every process with
    // 0; OpenFOAM 13's (non-global) randomGenerator offsets the seed by
    // (UINT64_MAX/nProcs)*myProcNo. A decomposed run's fluctuations
    // therefore differ from a serial run's, as OpenFOAM's do.
    if (io::foundationDialect() && parallel::active()) {
        const auto np = static_cast<std::uint64_t>(parallel::nRanks());
        const std::uint64_t seed = (UINT64_MAX / np) * static_cast<std::uint64_t>(parallel::myRank());
        s.rnd.setState((seed << 16) + 0x330EULL);
    }
    s.scale = toArr(d.get<T>("fluctuationScale"));
    s.alpha = d.getOrDefault<double>("alpha", 0.1);
    const label n = p.size;
    const std::vector<T> ref = readPatchValues<T>(d, "referenceField", n);
    for (label i = 0; i < n; ++i) s.ref.push_back(toArr(ref[static_cast<std::size_t>(ref.size() == 1 ? 0 : i)]));
    // Starting values: `value` if given, else referenceField.
    const std::vector<T>& v0 = spec.value.empty() ? ref : spec.value;
    // (A processor with none of the patch's faces has no values.)
    if (n > 0 && (ref.empty() || v0.empty()))
        throw std::runtime_error(where + ": referenceField and value need values");
    for (label i = 0; i < n; ++i) s.cur.push_back(toArr(v0[static_cast<std::size_t>(v0.size() == 1 ? 0 : i)]));
    if (spec.value.empty()) {
        std::vector<T> out;
        for (const auto& a : s.cur) out.push_back(fromArr<T>(a));
        this->refValue().assign(out);
    }
}

template <class T>
RandomTurbulentInletPatchField<T>::~RandomTurbulentInletPatchField() = default;

template <class T>
void RandomTurbulentInletPatchField<T>::updateCoeffs(const PatchUpdateArgs&) {
    const FieldRegistry& reg = this->ctx_.registry();
    if (curTimeIndex_ == reg.timeIndex()) return;
    relax();
    curTimeIndex_ = reg.timeIndex();
}

template <class T>
void RandomTurbulentInletPatchField<T>::relax() {
    State& s = *s_;
    const int nc = nCmpt(T{});
    const double a = s.alpha;
    const double rmsCorr = std::sqrt(12 * (2 * a - a * a)) / a;
    std::vector<T> out;
    out.reserve(s.cur.size());
    std::vector<std::array<double, 3>> r(s.cur.size());
    for (auto& ri : r)
        // OpenFOAM 13's randomGenerator draws one number per component
        // (scalar01 = sample / 2^31); v1912's Random combines two.
        for (int c = 0; c < nc; ++c) cmpt(ri, c) = io::foundationDialect() ? s.rnd.sample01Of13() : s.rnd.sample01();
    for (std::size_t i = 0; i < s.cur.size(); ++i) {
        const auto& ref = s.ref[i];
        double magRef = 0;
        if (nc == 1) {
            magRef = std::fabs(ref[0]);
        } else {
            magRef = std::sqrt(ref[0] * ref[0] + ref[1] * ref[1] + ref[2] * ref[2]);
        }
        for (int c = 0; c < nc; ++c) {
            const double fl = ((rmsCorr * ((cmpt(r[i], c) - 0.5) * s.scale[static_cast<std::size_t>(c)])) * magRef);
            double& v = cmpt(s.cur[i], c);
            v = (1 - a) * v + a * (ref[static_cast<std::size_t>(c)] + fl);
        }
        out.push_back(fromArr<T>(s.cur[i]));
    }
    this->refValue().assign(out);
}

template class RandomTurbulentInletPatchField<scalar>;
template class RandomTurbulentInletPatchField<Vec3>;

}  // namespace vela::fv
