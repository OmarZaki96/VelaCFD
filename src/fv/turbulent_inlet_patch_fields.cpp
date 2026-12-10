// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/turbulent_inlet_patch_fields.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <numeric>
#include <stdexcept>

#include "vela/core/foam_eigen.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/vol_field.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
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

// Tensor in rows; (T & v) and T.T().
struct T33 {
    double t[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
};
D3 dotTV(const T33& T, const D3& v) {
    return {T.t[0][0] * v.x + T.t[0][1] * v.y + T.t[0][2] * v.z, T.t[1][0] * v.x + T.t[1][1] * v.y + T.t[1][2] * v.z,
            T.t[2][0] * v.x + T.t[2][1] * v.y + T.t[2][2] * v.z};
}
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
// draws first.
D3 randomPoint(Rng& r, const D3& a, const D3& b, const D3& c) {
    double t = r.sample01();
    double s = r.sample01();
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

    D3 position(const D3& n) const { return position0 + n * x; }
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

    D3 uDash(const D3& xp, const D3& n) const {
        const D3 d = xp - position(n);
        const D3 r{d.x / sigma.x, d.y / sigma.y, d.z / sigma.z};
        if (mag(r) > 1) return {};
        const D3 rp = dotTV(transpose(Rpg), r);
        const D3 q{sigma.x * (1 - rp.x * rp.x), sigma.y * (1 - rp.y * rp.y), sigma.z * (1 - rp.z * rp.z)};
        const D3 ra = cross(rp, alpha);
        const D3 up{q.x * ra.x, q.y * ra.y, q.z * ra.z};
        return c1 * dotTV(Rpg, up);
    }
};

// A list file of constant/boundaryData: optional FoamFile header, then
// N ( values ), each value a number or a parenthesised tuple.
std::vector<double> readBoundaryDataList(const std::string& path, int nc) {
    const io::TokenList toks = io::tokenize(io::readFileContents(path), path);
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isWord("FoamFile")) {
        int depth = 0;
        for (++i; i < toks.size(); ++i) {
            if (toks[i].isPunct('{')) ++depth;
            if (toks[i].isPunct('}') && --depth == 0) {
                ++i;
                break;
            }
        }
    }
    std::vector<double> v;
    bool open = false;
    for (; i < toks.size(); ++i) {
        const io::Token& t = toks[i];
        if (!open) {
            if (t.isPunct('(')) open = true;
            continue;  // the count
        }
        if (t.isNumber()) v.push_back(t.number());
    }
    if (v.size() % static_cast<std::size_t>(nc) != 0) throw std::runtime_error(path + ": malformed list");
    return v;
}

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
    std::vector<Eddy> eddies;
    long nEddy = 0;
    Rng rnd{123456};

    D3 face(label f) const { return Cf[static_cast<std::size_t>(f)]; }

    // setNewPosition(global): a random point of the patch, area-weighted.
    std::pair<label, D3> newPosition(bool global) {
        double af;
        std::size_t triI = 0;
        if (global) {
            af = position(rnd, 0, patchArea);
            for (std::size_t i = triCum.size(); i-- > 0;)
                if (af > triCum[i] + 0.0) {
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
                                 points[static_cast<std::size_t>(t[2])]);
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
    if (parallel::active()) io::refuse("turbulentDFSEMInlet", s.where + " in a decomposed run");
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
    const std::string bdDir = ctx.registry().dataDir() + "/constant/boundaryData/" + p.name;
    const auto mapper = [&]() -> const std::vector<label>& {
        if (!nearest.empty() || n == 0) return nearest;
        if (mapMethod != "nearestCell")
            io::refuse("turbulentDFSEMInlet", s.where + ": mapMethod " + mapMethod + " (nearestCell is supported)");
        const std::vector<double> sp = readBoundaryDataList(bdDir + "/points", 3);
        const std::size_t ns = sp.size() / 3;
        std::vector<D3> src(ns);
        for (std::size_t j = 0; j < ns; ++j) src[j] = {sp[3 * j], sp[3 * j + 1], sp[3 * j + 2]};
        // matchPoints with an unlimited tolerance: the nearest sample point,
        // candidates in order of distance from the samples' mean (stable).
        D3 o;
        for (const D3& q : src) o = o + q;
        o = D3{o.x / double(ns), o.y / double(ns), o.z / double(ns)};
        std::vector<double> m1(ns);
        for (std::size_t j = 0; j < ns; ++j) {
            const D3 dd = src[j] - o;
            m1[j] = dot(dd, dd);
        }
        std::vector<std::size_t> order(ns);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return m1[a] < m1[b]; });
        nearest.assign(static_cast<std::size_t>(n), -1);
        for (label i = 0; i < n; ++i) {
            double best = 1e300;
            for (std::size_t j : order) {
                const D3 dd = s.Cf[static_cast<std::size_t>(i)] - src[j];
                const double ds = dot(dd, dd);
                if (ds < best) {
                    best = ds;
                    nearest[static_cast<std::size_t>(i)] = static_cast<label>(j);
                }
            }
        }
        return nearest;
    };
    const auto values = [&](const std::string& key, int nc) {
        std::vector<double> v;
        if (d.found(key)) {
            v = io::readPatchEntry(d, key, nc, static_cast<std::size_t>(n));
        } else {
            const std::vector<double> raw = readBoundaryDataList(bdDir + "/0/" + key, nc);
            const std::vector<label>& map = mapper();
            v.resize(static_cast<std::size_t>(n * nc));
            for (label i = 0; i < n; ++i)
                for (int c = 0; c < nc; ++c)
                    v[static_cast<std::size_t>(i * nc + c)] =
                        raw.at(static_cast<std::size_t>(map[static_cast<std::size_t>(i)] * nc + c));
            std::cout << "Turbulent DFSEM patch " << p.name << ": interpolating field " << key << " from \""
                      << bdDir + "/0/" + key << "\"\n";
        }
        if (v.size() == static_cast<std::size_t>(nc)) {
            const std::vector<double> one = v;
            v.clear();
            for (label i = 0; i < n; ++i) v.insert(v.end(), one.begin(), one.end());
        }
        return v;
    };
    const std::vector<double> R = values("R", 6), L = values("L", 1), U = values("U", 3);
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
    s.patchArea = area;

    // patchNormal = -gAverage(nf), normalised.
    D3 an;
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        an = an + D3{s.Sf[k].x / s.magSf[k], s.Sf[k].y / s.magSf[k], s.Sf[k].z / s.magSf[k]};
    }
    an = D3{an.x / double(n), an.y / double(n), an.z / double(n)};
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
    s.v0 = 2 * sumMagSf * s.maxSigmaX;
}

void TurbulentDfsemInletPatchField::updateCoeffs(const PatchUpdateArgs&) {
    State& s = *s_;
    const FieldRegistry& reg = ctx_.registry();
    const label n = size_;
    if (curTimeIndex_ == -1) {
        // initialiseEddies: seed until the eddies fill d times the box.
        double sumVol = 0;
        while (sumVol / s.v0 < s.d) {
            bool search = true;
            int iter = 0;
            while (search && iter++ < 1000) {
                const auto [face, p] = s.newPosition(true);
                const double x = position(s.rnd, -s.maxSigmaX, s.maxSigmaX);
                Eddy e(face, p, x, s.sigmax[static_cast<std::size_t>(face)], s.R[static_cast<std::size_t>(face)],
                       s.rnd);
                if (e.face != -1) {
                    s.eddies.push_back(e);
                    sumVol += e.volume();
                    search = false;
                }
            }
        }
        s.nEddy = static_cast<long>(s.eddies.size());
        if (s.nEddy > 0) {
            char vol[32];
            std::snprintf(vol, sizeof vol, "%g", sumVol);
            std::cout << "Turbulent DFSEM patch: " << ctx_.patches()[patchi_].name << " seeded " << s.nEddy
                      << " eddies with total volume " << vol << "\n";
        } else {
            std::cerr << "Warning: " << s.where << ": no eddies seeded - please check your set-up\n";
        }
    }
    if (curTimeIndex_ == reg.timeIndex()) return;
    const double dt = reg.deltaT();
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
    const double c = 2 * std::sqrt(10 * s.v0) / std::sqrt(double(s.nEddy));
    std::vector<D3> U(static_cast<std::size_t>(n));
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        D3 ud;
        for (const Eddy& e : s.eddies) ud = ud + e.uDash(s.Cf[k], s.patchNormal);
        U[k] = s.U[k] + c * ud;
    }
    double num = 0, den = 0;
    const double un = dot(s.UMean, s.patchNormal);
    for (label i = 0; i < n; ++i) {
        const auto k = static_cast<std::size_t>(i);
        num += un * s.magSf[k];
        den += dot(U[k], -1.0 * s.Sf[k]);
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

}  // namespace vela::fv
