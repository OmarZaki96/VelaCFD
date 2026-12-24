// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Finite-area free surface for interfaceTrackingFvMesh (curved and closed
// surfaces, normal motion, surfactant). The rules follow OpenFOAM v1912's
// interfaceTrackingFvMesh and finiteArea library:
//
//  - geometry: face centres and areas as face::centre / face::areaNormal;
//    point normals from the boundary loop of the point's faces, each pair
//    of consecutive loop neighbours d1, d2 adding sin(a)/(|d1||d2|) times
//    the unit normal of d1 x d2; edge normals the mean of their points'
//    normals without the edge's direction; Le = e x ne, out of the owner,
//    |Le| = |e|; curvature K = sign(kN.n)|kN| with kN the sum of the
//    face's outward Le times cos(asin|na x nb|/2), over the area;
//  - linear edge interpolation rotates the two face values into the
//    edge's frame (edge transform tensors);
//  - least-squares gradients use vectors made at the first gradient and
//    never updated (v1912 does not move objects of the finite-area mesh);
//    a direction missing from the first face's dd is left out of the
//    inverse;
//  - the points are rebuilt from the control points by least-squares
//    planes through the control points of the point's faces and their
//    mirror images in the planes of the empty patches;
//  - with normalMotionDir the points move along their normals and the
//    control points along the face normals; the control points start at
//    the face centres moved so that the rebuilt surface keeps the volume;
//  - surfactant: Cs (on the surface, Euler in time with the old areas,
//    upwind convection by the surface velocity, diffusion) adsorbed from
//    and desorbed to the bulk concentration C next to the surface;
//    surface tension sigma/rho + R T CsInf log(1 - Cs/CsInf)/rho, whose
//    surface gradient over nu adds to the velocity's normal gradient.
#include "interface_tracking_fa.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/laplacian_motion.hpp"

namespace vela::solvers {

namespace {

constexpr scalar kSmall = scalar(1e-15);

scalar sgn(scalar s) { return s >= 0 ? scalar(1) : scalar(-1); }

Vec3 normalised(const Vec3& v) {
    const scalar m = mag(v);
    return m > 0 ? v / m : v;
}

// T.v for a tensor stored by rows.
Vec3 apply(const std::array<scalar, 9>& T, const Vec3& v) {
    return {T[0] * v.x + T[1] * v.y + T[2] * v.z, T[3] * v.x + T[4] * v.y + T[5] * v.z,
            T[6] * v.x + T[7] * v.y + T[8] * v.z};
}
Vec3 applyT(const std::array<scalar, 9>& T, const Vec3& v) {
    return {T[0] * v.x + T[3] * v.y + T[6] * v.z, T[1] * v.x + T[4] * v.y + T[7] * v.z,
            T[2] * v.x + T[5] * v.y + T[8] * v.z};
}
std::array<scalar, 9> frame(Vec3 il, const Vec3& kl) {
    il = il - kl * dot(kl, il);
    il = il / mag(il);
    const Vec3 jl = cross(kl, il);
    return {il.x, il.y, il.z, jl.x, jl.y, jl.z, kl.x, kl.y, kl.z};
}

// face::centre and face::areaNormal (OpenFOAM v1912).
void faceGeometry(const std::vector<Vec3>& p, const std::vector<label>& f, Vec3& centre, Vec3& areaNormal) {
    const std::size_t n = f.size();
    if (n == 3) {
        const Vec3 a = p[static_cast<std::size_t>(f[0])], b = p[static_cast<std::size_t>(f[1])],
                   c = p[static_cast<std::size_t>(f[2])];
        centre = (a + b + c) * (scalar(1) / 3);
        areaNormal = cross(b - a, c - a) * scalar(0.5);
        return;
    }
    Vec3 cp{};
    for (label q : f) cp += p[static_cast<std::size_t>(q)];
    cp = cp / static_cast<scalar>(n);
    scalar sumA = 0;
    Vec3 sumAc{}, nn{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& a = p[static_cast<std::size_t>(f[i])];
        const Vec3& b = p[static_cast<std::size_t>(f[(i + 1) % n])];
        const scalar ta = mag(cross(a - cp, b - cp));
        sumA += ta;
        sumAc += ta * (a + b + cp);
        nn += cross(b - a, cp - a) * scalar(0.5);
    }
    centre = sumA > scalar(1e-300) ? sumAc / (3 * sumA) : cp;
    areaNormal = nn;
}

// triangle::sweptVol (v1912): the volume swept by triangle (a, b, c) moving
// to (A, B, C).
scalar triSweptVol(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& A, const Vec3& B, const Vec3& C) {
    return (scalar(1) / 12) *
           (dot(A - a, cross(b - a, c - a)) + dot(B - b, cross(c - b, A - b)) + dot(c - C, cross(B - C, A - C)) +
            dot(A - a, cross(b - a, c - a)) + dot(b - B, cross(A - B, C - B)) + dot(c - C, cross(b - C, A - C)));
}

scalar faceSweptVol(const std::vector<Vec3>& p0, const std::vector<Vec3>& p1, const std::vector<label>& f) {
    Vec3 c0, c1, s;
    faceGeometry(p0, f, c0, s);
    faceGeometry(p1, f, c1, s);
    const std::size_t n = f.size();
    scalar sv = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t a = static_cast<std::size_t>(f[i]), b = static_cast<std::size_t>(f[(i + 1) % n]);
        sv += triSweptVol(c0, p0[a], p0[b], c1, p1[a], p1[b]);
    }
    return sv;
}

// The least-squares plane through pts (v1912 lsPlanePointAndNormal): a
// point and the unit normal.
void lsPlane(const std::vector<Vec3>& pts, const Vec3& origin, const Vec3& axisIn, Vec3& P, Vec3& N) {
    const Vec3 e3 = normalised(axisIn);
    Vec3 e1 = pts[0] - origin;
    e1 = e1 - e3 * dot(e3, e1);
    e1 = e1 / mag(e1);
    const Vec3 e2 = cross(e3, e1);
    const std::size_t n = pts.size();
    std::vector<Vec3> loc(n);
    Vec3 avg{};
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 r = pts[i] - origin;
        loc[i] = {dot(r, e1), dot(r, e2), dot(r, e3)};
        avg += loc[i];
    }
    avg = avg / static_cast<scalar>(n);
    scalar L = 0;
    for (const Vec3& l : loc) L = std::max(L, mag(l - avg));
    L *= 2;
    scalar a = 0, b = 0, c = 0, d = 0;  // lsM (2x2, by rows)
    std::vector<std::array<scalar, 2>> M(n);
    for (std::size_t i = 0; i < n; ++i) M[i] = {(loc[i].x - avg.x) / L, (loc[i].y - avg.y) / L};
    for (std::size_t k = 0; k < n; ++k) {
        a += M[k][0] * M[k][0];
        b += M[k][0] * M[k][1];
        c += M[k][1] * M[k][0];
        d += M[k][1] * M[k][1];
    }
    const scalar det = a * d - b * c;
    const scalar inv[4] = {d / det, -b / det, -c / det, a / det};
    scalar coeffs[2] = {0, 0};
    for (int i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            scalar cij = 0;
            for (int k = 0; k < 2; ++k) cij += inv[i * 2 + k] * M[j][static_cast<std::size_t>(k)];
            coeffs[i] += cij * ((loc[j].z - avg.z) / L);
        }
    N = normalised(e1 * (-coeffs[0]) + e2 * (-coeffs[1]) + e3);
    P = origin + e1 * avg.x + e2 * avg.y + e3 * avg.z;
}

// Dense solve (partial pivoting) of the finite-area system.
std::vector<scalar> denseSolve(std::vector<scalar> A, std::vector<scalar> b, std::size_t n) {
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t piv = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(A[i * n + k]) > std::abs(A[piv * n + k])) piv = i;
        if (piv != k) {
            for (std::size_t j = 0; j < n; ++j) std::swap(A[k * n + j], A[piv * n + j]);
            std::swap(b[k], b[piv]);
        }
        const scalar akk = A[k * n + k];
        if (akk == 0) throw std::runtime_error("interfaceTracking: singular surfactant equation");
        for (std::size_t i = k + 1; i < n; ++i) {
            const scalar f = A[i * n + k] / akk;
            if (f == 0) continue;
            for (std::size_t j = k; j < n; ++j) A[i * n + j] -= f * A[k * n + j];
            b[i] -= f * b[k];
        }
    }
    std::vector<scalar> x(n);
    for (std::size_t ii = n; ii-- > 0;) {
        scalar s = b[ii];
        for (std::size_t j = ii + 1; j < n; ++j) s -= A[ii * n + j] * x[j];
        x[ii] = s / A[ii * n + ii];
    }
    return x;
}

}  // namespace

// For the 2-D interfaceTracking path (interface_tracking.cpp).
scalar itFaceSweptVol(const std::vector<Vec3>& p0, const std::vector<Vec3>& p1, const std::vector<label>& f) {
    return faceSweptVol(p0, p1, f);
}
void itFaceGeometry(const std::vector<Vec3>& p, const std::vector<label>& f, Vec3& centre, Vec3& areaNormal) {
    faceGeometry(p, f, centre, areaNormal);
}

FaFreeSurface::FaFreeSurface(const PolyMesh& mesh, std::vector<label> faces, const io::Dictionary& /*meshDict*/,
                             const Surfactant& surfactant, const std::vector<double>& Cs0, scalar sigma0, scalar rho,
                             Vec3 g, scalar nu, std::vector<scalar> pa, std::ostream& log)
    : log_(log),
      faces_(std::move(faces)),
      surf_(surfactant),
      sigma0_(sigma0),
      rho_(rho),
      nu_(nu),
      g_(g),
      pa_(std::move(pa)) {
    const std::size_t nf = faces_.size();
    // Local points in order of first appearance (PrimitivePatch).
    std::map<label, label> localOf;
    lfaces_.resize(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        const label* v = mesh.face(faces_[i]);
        const label m = mesh.faceSize(faces_[i]);
        for (label k = 0; k < m; ++k) {
            auto it = localOf.find(v[k]);
            if (it == localOf.end()) {
                it = localOf.emplace(v[k], static_cast<label>(meshPoints_.size())).first;
                meshPoints_.push_back(v[k]);
            }
            lfaces_[i].push_back(it->second);
        }
    }
    const std::size_t np = meshPoints_.size();
    // Edges.
    std::map<std::pair<label, label>, std::vector<std::pair<label, std::array<label, 2>>>> edges;
    std::vector<std::pair<label, label>> edgeOrder;
    for (std::size_t i = 0; i < nf; ++i) {
        const auto& f = lfaces_[i];
        for (std::size_t k = 0; k < f.size(); ++k) {
            const label a = f[k], b = f[(k + 1) % f.size()];
            const auto key = std::minmax(a, b);
            auto& e = edges[{key.first, key.second}];
            if (e.empty()) edgeOrder.push_back({key.first, key.second});
            e.push_back({static_cast<label>(i), {a, b}});
        }
    }
    // Boundary faces of the mesh around each edge (for the mirror planes).
    std::map<std::pair<label, label>, std::vector<label>> polyEdgeFaces;
    std::set<label> fsFaces(faces_.begin(), faces_.end());
    std::vector<label> patchOfFace(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& q = mesh.patches[pi];
        for (label f = q.start; f < q.start + q.size; ++f) {
            patchOfFace[static_cast<std::size_t>(f)] = static_cast<label>(pi);
            if (fsFaces.count(f)) continue;
            const label* v = mesh.face(f);
            const label m = mesh.faceSize(f);
            for (label k = 0; k < m; ++k) {
                const auto key = std::minmax(v[k], v[(k + 1) % m]);
                polyEdgeFaces[{key.first, key.second}].push_back(f);
            }
        }
    }
    for (const auto& key : edgeOrder) {
        const auto& e = edges[key];
        if (e.size() == 2) {
            edgeFaces_.push_back({e[0].first, e[1].first});
            edgePoints_.push_back(e[0].second);
        } else if (e.size() == 1) {
            const label a = meshPoints_[static_cast<std::size_t>(key.first)];
            const label b = meshPoints_[static_cast<std::size_t>(key.second)];
            const auto pk = std::minmax(a, b);
            label nb = -1;
            for (label f : polyEdgeFaces[{pk.first, pk.second}]) nb = f;
            const label pi = nb < 0 ? -1 : patchOfFace[static_cast<std::size_t>(nb)];
            if (pi < 0 || mesh.patches[static_cast<std::size_t>(pi)].type != "empty")
                io::refuse("interfaceTracking",
                           "free-surface edges on walls or open patches with a curved or moving-normal free "
                           "surface (normalMotionDir, surfactant or a closed surface): only empty sides are "
                           "supported yet");
            boundaryEdges_.push_back({e[0].first, e[0].second, nb});
        } else {
            io::refuse("interfaceTracking", "the free surface has an edge shared by more than two faces");
        }
    }
    pointFaces_.assign(np, {});
    pointBoundaryEdges_.assign(np, {});
    boundaryPoint_.assign(np, false);
    for (std::size_t i = 0; i < nf; ++i)
        for (label q : lfaces_[i]) pointFaces_[static_cast<std::size_t>(q)].push_back(static_cast<label>(i));
    for (std::size_t be = 0; be < boundaryEdges_.size(); ++be)
        for (label q : boundaryEdges_[be].points) {
            pointBoundaryEdges_[static_cast<std::size_t>(q)].push_back(static_cast<label>(be));
            boundaryPoint_[static_cast<std::size_t>(q)] = true;
        }
    // Boundary loops of each point's faces, in the faces' orientation.
    pointLoop_.assign(np, {});
    loopClosed_.assign(np, false);
    for (std::size_t p = 0; p < np; ++p) {
        std::map<std::pair<label, label>, int> directed;
        for (label fi : pointFaces_[p]) {
            const auto& f = lfaces_[static_cast<std::size_t>(fi)];
            for (std::size_t k = 0; k < f.size(); ++k) ++directed[{f[k], f[(k + 1) % f.size()]}];
        }
        std::map<label, label> next;
        for (const auto& [e, cnt] : directed)
            if (!directed.count({e.second, e.first})) next[e.first] = e.second;
        const label P = static_cast<label>(p);
        std::vector<label> loop;
        if (boundaryPoint_[p]) {
            for (label q = next.count(P) ? next[P] : -1; q >= 0 && q != P && loop.size() <= next.size();
                 q = next.count(q) ? next[q] : -1)
                loop.push_back(q);
        } else {
            if (next.empty()) continue;
            const label s = next.begin()->first;
            label q = s;
            do {
                loop.push_back(q);
                q = next.count(q) ? next[q] : -1;
            } while (q >= 0 && q != s && loop.size() <= next.size());
            loopClosed_[p] = true;
        }
        pointLoop_[p] = std::move(loop);
    }

    // Surfactant concentration and surface tension.
    Us_.assign(nf, Vec3{});
    fsNetPhi_.assign(nf, 0);
    if (surf_.on) {
        Cs_.resize(nf);
        for (std::size_t i = 0; i < nf; ++i) Cs_[i] = static_cast<scalar>(Cs0[Cs0.size() == 1 ? 0 : i]);
        Cs0_ = Cs_;
    }
    updateSurfaceTension();

    // Finite-area checks: v1912 drops the non-orthogonal and skew
    // corrections below its thresholds; larger ones are not done here.
    const FaGeometry g0 = geometry(mesh);
    scalar nonOrth = 0, skew = 0;
    std::vector<Vec3> pts(np);
    for (std::size_t q = 0; q < np; ++q) pts[q] = mesh.points[static_cast<std::size_t>(meshPoints_[q])];
    for (std::size_t e = 0; e < edgeFaces_.size(); ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const Vec3 ev =
            pts[static_cast<std::size_t>(edgePoints_[e][1])] - pts[static_cast<std::size_t>(edgePoints_[e][0])];
        const Vec3 en = normalised(cross(g0.Le[e], ev));
        Vec3 ud = g0.Cf[nb] - g0.Cf[o];
        ud = normalised(ud - en * dot(en, ud));
        const Vec3 lh = normalised(g0.Le[e]);
        const scalar dcn = 1 / dot(ud, lh);
        const Vec3 cv = lh - dcn * ud;
        nonOrth = std::max(nonOrth, std::asin(std::max(scalar(-1), std::min(dcn * mag(cv), scalar(1)))) * 180 /
                                        scalar(3.14159265358979323846));
        const Vec3 P = g0.Cf[o], N = g0.Cf[nb], S0 = pts[static_cast<std::size_t>(edgePoints_[e][0])];
        const scalar alpha = -dot(cross(N - P, S0 - P), cross(N - P, ev)) / dot(cross(N - P, ev), cross(N - P, ev));
        const Vec3 E = S0 + alpha * ev;
        skew = std::max(skew, mag(g0.Ce[e] - E) / (mag(g0.Ce[e] - P) + mag(N - g0.Ce[e])));
    }
    if (nonOrth >= scalar(0.1) || skew >= scalar(0.1))
        io::refuse("interfaceTracking", "non-orthogonal or skew finite-area free surfaces (non-orthogonality " +
                                            std::to_string(nonOrth) + " deg, skewness " + std::to_string(skew) + ")");
    log_ << "Free surface (finite area): " << nf << " faces, " << edgeFaces_.size() << " internal edges"
         << (surf_.on ? (surf_.soluble ? ", soluble surfactant" : ", insoluble surfactant") : "") << "\n";
}

void FaFreeSurface::updateSurfaceTension() {
    const std::size_t nf = faces_.size();
    sigma_.assign(nf, sigma0_);
    if (!surf_.on) return;
    for (std::size_t i = 0; i < nf; ++i) {
        sigma_[i] =
            sigma0_ + surf_.R * surf_.T * surf_.saturatedConc * std::log(1 - Cs_[i] / surf_.saturatedConc) / rho_;
        if (sigma_[i] < 0) throw std::runtime_error("interfaceTracking: surface tension is negative");
    }
}

FaGeometry FaFreeSurface::geometry(const PolyMesh& mesh) const {
    FaGeometry g;
    const std::size_t nf = faces_.size(), np = meshPoints_.size(), ne = edgeFaces_.size();
    std::vector<Vec3> pts(np);
    for (std::size_t q = 0; q < np; ++q) pts[q] = mesh.points[static_cast<std::size_t>(meshPoints_[q])];
    g.Cf.resize(nf);
    g.n.resize(nf);
    g.S.resize(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        Vec3 an;
        faceGeometry(pts, lfaces_[i], g.Cf[i], an);
        g.S[i] = mag(an);
        g.n[i] = an / g.S[i];
    }
    g.pointN.assign(np, Vec3{});
    for (std::size_t p = 0; p < np; ++p) {
        const auto& loop = pointLoop_[p];
        const std::size_t m = loop.size();
        const std::size_t nPairs = loopClosed_[p] ? m : (m == 0 ? 0 : m - 1);
        Vec3 r{};
        for (std::size_t i = 0; i < nPairs; ++i) {
            const Vec3 d1 = pts[static_cast<std::size_t>(loop[i])] - pts[p];
            const Vec3 d2 = pts[static_cast<std::size_t>(loop[(i + 1) % m])] - pts[p];
            const Vec3 c = cross(d1, d2);
            const Vec3 nn = c / (mag(c) + kSmall);
            const scalar sinA = mag(c) / (mag(d1) * mag(d2));
            r += (sinA / (mag(d1) * mag(d2))) * nn;
        }
        g.pointN[p] = r / mag(r);
    }
    g.Ce.resize(ne);
    g.Le.resize(ne);
    g.ne.resize(ne);
    g.w.resize(ne);
    g.dc.resize(ne);
    g.corr.resize(ne);
    g.Te.resize(ne);
    g.TP.resize(ne);
    g.TN.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const std::size_t a = static_cast<std::size_t>(edgePoints_[e][0]),
                          b = static_cast<std::size_t>(edgePoints_[e][1]);
        const Vec3 ev = pts[b] - pts[a];
        g.Ce[e] = (pts[a] + pts[b]) * scalar(0.5);
        const scalar magLe = mag(ev);
        const Vec3 eu = ev / magLe;
        Vec3 nE = g.pointN[a] + g.pointN[b];
        nE = nE - eu * dot(eu, nE);
        g.ne[e] = nE / mag(nE);
        Vec3 le = cross(ev, g.ne[e]);
        le = le * (-sgn(dot(le, g.Cf[o] - g.Ce[e])));
        g.Le[e] = le * (magLe / mag(le));
        g.corr[e] = std::cos(scalar(0.5) * std::asin(std::min(mag(cross(g.pointN[a], g.pointN[b])), scalar(1))));
        const scalar lPE = mag(g.Ce[e] - g.Cf[o]), lEN = mag(g.Cf[nb] - g.Ce[e]);
        const scalar lPN = lPE + lEN;
        g.w[e] = lEN / lPN;
        const Vec3 en = normalised(cross(g.Le[e], ev));
        Vec3 ud = g.Cf[nb] - g.Cf[o];
        ud = normalised(ud - en * dot(en, ud));
        g.dc[e] = 1 / std::max(lPN * dot(ud, normalised(g.Le[e])), scalar(0.05) * lPN);
        g.Te[e] = frame(g.Ce[e] - g.Cf[o], g.ne[e]);
        g.TP[e] = frame(g.Ce[e] - g.Cf[o], g.n[o]);
        g.TN[e] = frame(g.Cf[nb] - g.Ce[e], g.n[nb]);
    }
    std::vector<Vec3> kN(nf);
    for (std::size_t e = 0; e < ne; ++e) {
        const Vec3 v = g.Le[e] * g.corr[e];
        kN[static_cast<std::size_t>(edgeFaces_[e][0])] += v;
        kN[static_cast<std::size_t>(edgeFaces_[e][1])] -= v;
    }
    g.K.resize(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        const Vec3 k = kN[i] / g.S[i];
        g.K[i] = sgn(dot(k, g.n[i])) * mag(k);
    }
    return g;
}

Vec3 FaFreeSurface::interpolate(const FaGeometry& g, std::size_t e, const Vec3& vo, const Vec3& vn) const {
    return applyT(g.Te[e], g.w[e] * apply(g.TP[e], vo) + (1 - g.w[e]) * apply(g.TN[e], vn));
}

std::vector<scalar> FaFreeSurface::divUs(const FaGeometry& g, const std::vector<Vec3>& us) const {
    const std::size_t nf = faces_.size();
    std::vector<scalar> d(nf, 0);
    for (std::size_t e = 0; e < edgeFaces_.size(); ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const scalar f = dot(g.Le[e], interpolate(g, e, us[o], us[nb]));
        d[o] += f;
        d[nb] -= f;
    }
    for (std::size_t i = 0; i < nf; ++i) d[i] = d[i] / g.S[i] - g.K[i] * dot(g.n[i], us[i]);
    return d;
}

void FaFreeSurface::makeLeastSquares(const FaGeometry& g) {
    const std::size_t nf = faces_.size(), ne = edgeFaces_.size();
    // dd as a symmetric tensor: xx xy xz yy yz zz
    std::vector<std::array<scalar, 6>> dd(nf, {0, 0, 0, 0, 0, 0});
    for (std::size_t e = 0; e < ne; ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const Vec3 d = g.Cf[nb] - g.Cf[o];
        const scalar r = 1 / magSqr(d);
        const std::array<scalar, 6> w{r * d.x * d.x, r * d.x * d.y, r * d.x * d.z,
                                      r * d.y * d.y, r * d.y * d.z, r * d.z * d.z};
        for (int k = 0; k < 6; ++k) {
            dd[o][static_cast<std::size_t>(k)] += w[static_cast<std::size_t>(k)];
            dd[nb][static_cast<std::size_t>(k)] += w[static_cast<std::size_t>(k)];
        }
    }
    // inv(symmTensorField): components missing from the first tensor are
    // added as 1 before the inverse and taken out after.
    const auto& t0 = dd[0];
    const scalar scale =
        t0[0] * t0[0] + 2 * t0[1] * t0[1] + 2 * t0[2] * t0[2] + t0[3] * t0[3] + 2 * t0[4] * t0[4] + t0[5] * t0[5];
    const bool rx = t0[0] * t0[0] / scale < kSmall, ry = t0[3] * t0[3] / scale < kSmall,
               rz = t0[5] * t0[5] / scale < kSmall;
    std::vector<std::array<scalar, 6>> inv(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        std::array<scalar, 6> t = dd[i];
        if (rx) t[0] += 1;
        if (ry) t[3] += 1;
        if (rz) t[5] += 1;
        const scalar xx = t[0], xy = t[1], xz = t[2], yy = t[3], yz = t[4], zz = t[5];
        const scalar det = xx * yy * zz + xy * yz * xz + xz * xy * yz - xx * yz * yz - xy * xy * zz - xz * yy * xz;
        std::array<scalar, 6> r{(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det,
                                (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det};
        if (rx) r[0] -= 1;
        if (ry) r[3] -= 1;
        if (rz) r[5] -= 1;
        inv[i] = r;
    }
    auto mul = [](const std::array<scalar, 6>& t, const Vec3& v) {
        return Vec3{t[0] * v.x + t[1] * v.y + t[2] * v.z, t[1] * v.x + t[3] * v.y + t[4] * v.z,
                    t[2] * v.x + t[4] * v.y + t[5] * v.z};
    };
    lsP_.resize(ne);
    lsN_.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const Vec3 d = g.Cf[nb] - g.Cf[o];
        const scalar r = 1 / magSqr(d);
        lsP_[e] = r * mul(inv[o], d);
        lsN_[e] = -r * mul(inv[nb], d);
    }
    haveLs_ = true;
}

std::vector<Vec3> FaFreeSurface::lsGrad(const FaGeometry& g, const std::vector<scalar>& f) const {
    const std::size_t nf = faces_.size();
    std::vector<Vec3> gr(nf);
    for (std::size_t e = 0; e < edgeFaces_.size(); ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const scalar d = f[nb] - f[o];
        gr[o] += lsP_[e] * d;
        gr[nb] -= lsN_[e] * d;
    }
    for (std::size_t i = 0; i < nf; ++i) gr[i] = gr[i] - g.n[i] * dot(g.n[i], gr[i]);
    return gr;
}

std::vector<std::array<scalar, 9>> FaFreeSurface::lsGrad(const FaGeometry& g, const std::vector<Vec3>& f) const {
    const std::size_t nf = faces_.size();
    std::vector<std::array<scalar, 9>> gr(nf, {0, 0, 0, 0, 0, 0, 0, 0, 0});
    auto addOuter = [](std::array<scalar, 9>& T, const Vec3& a, const Vec3& b, scalar s) {
        const scalar av[3] = {a.x, a.y, a.z}, bv[3] = {b.x, b.y, b.z};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) T[static_cast<std::size_t>(i * 3 + j)] += s * av[i] * bv[j];
    };
    for (std::size_t e = 0; e < edgeFaces_.size(); ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const Vec3 d = f[nb] - f[o];
        addOuter(gr[o], lsP_[e], d, 1);
        addOuter(gr[nb], lsN_[e], d, -1);
    }
    for (std::size_t i = 0; i < nf; ++i) {
        // grad -= n*(n & grad)
        const Vec3 n = g.n[i];
        auto& T = gr[i];
        const Vec3 nT{n.x * T[0] + n.y * T[3] + n.z * T[6], n.x * T[1] + n.y * T[4] + n.z * T[7],
                      n.x * T[2] + n.y * T[5] + n.z * T[8]};
        addOuter(T, n, nT, -1);
    }
    return gr;
}

std::vector<Vec3> FaFreeSurface::snGradU(const FaGeometry& g, const std::vector<Vec3>& us) const {
    const std::size_t nf = faces_.size();
    const std::vector<scalar> div = divUs(g, us);
    const auto gradUs = lsGrad(g, us);
    std::vector<Vec3> tang(nf);
    if (surf_.on && nu_ > kSmall) tang = lsGrad(g, sigma_);
    std::vector<Vec3> out(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        const auto& T = gradUs[i];
        const Vec3 n = g.n[i];
        const Vec3 Tn{T[0] * n.x + T[1] * n.y + T[2] * n.z, T[3] * n.x + T[4] * n.y + T[5] * n.z,
                      T[6] * n.x + T[7] * n.y + T[8] * n.z};
        out[i] = tang[i] / (nu_ + kSmall) - n * div[i] - Tn;
    }
    return out;
}

std::vector<Vec3> FaFreeSurface::pointDisplacement(const PolyMesh& mesh, const FaGeometry& g) const {
    const std::size_t np = meshPoints_.size();
    std::vector<Vec3> disp(np);
    // Mirror images of the control points in the empty patches' planes.
    std::vector<Vec3> mirror(boundaryEdges_.size());
    for (std::size_t be = 0; be < boundaryEdges_.size(); ++be) {
        const BoundaryEdge& b = boundaryEdges_[be];
        Vec3 c, sf;
        faceCentreAndArea(mesh, b.polyFace, c, sf);
        const Vec3 N = sf / mag(sf);
        const Vec3 ce = (mesh.points[static_cast<std::size_t>(meshPoints_[static_cast<std::size_t>(b.points[0])])] +
                         mesh.points[static_cast<std::size_t>(meshPoints_[static_cast<std::size_t>(b.points[1])])]) *
                        scalar(0.5);
        const Vec3 d = controlPoints_[static_cast<std::size_t>(b.face)] - ce;
        mirror[be] = ce + d - 2 * N * dot(N, d);
    }
    for (std::size_t p = 0; p < np; ++p) {
        std::vector<Vec3> ls;
        for (label f : pointFaces_[p]) ls.push_back(controlPoints_[static_cast<std::size_t>(f)]);
        for (label be : pointBoundaryEdges_[p]) ls.push_back(mirror[static_cast<std::size_t>(be)]);
        const Vec3 x = mesh.points[static_cast<std::size_t>(meshPoints_[p])];
        Vec3 P, N;
        lsPlane(ls, x, g.pointN[p], P, N);
        const Vec3& dir = pointsDir_[p];
        disp[p] = dir * (dot(P - x, N) / dot(dir, N));
    }
    return disp;
}

void FaFreeSurface::setSurfaceMotion(const PolyMesh& mesh, const std::vector<scalar>& phiRelPatch, double deltaT,
                                     double ddtCoeff, bool newStep, label fsPatch, LaplacianMotion& motion) {
    const FaGeometry g = geometry(mesh);
    const std::size_t nf = faces_.size(), np = meshPoints_.size();
    if (newStep) {
        // faMesh::movePoints keeps the areas at the step's start (S0); the
        // surfactant's old time level moves on.
        S0_ = g.S;
        haveS0_ = true;
        Cs0_ = Cs_;
        // updateDisplacementDirections (normal motion).
        pointsDir_ = g.pointN;
        facesDir_ = g.n;
        if (controlPoints_.empty()) {
            log_ << "Creating new control points\n";
            controlPoints_ = g.Cf;
            // initializeControlPointsPosition: the control points move so
            // that the rebuilt surface keeps each face's volume.
            const std::vector<Vec3> d = pointDisplacement(mesh, g);
            std::vector<Vec3> p0(np), p1(np);
            for (std::size_t q = 0; q < np; ++q) {
                p0[q] = mesh.points[static_cast<std::size_t>(meshPoints_[q])];
                p1[q] = p0[q] + d[q];
            }
            for (std::size_t i = 0; i < nf; ++i) {
                const scalar sv = -faceSweptVol(p0, p1, lfaces_[i]);
                Vec3 c, an;
                faceGeometry(p1, lfaces_[i], c, an);
                const Vec3 un = an / mag(an);
                const scalar dh = sv / (dot(un, facesDir_[i]) + kSmall);
                controlPoints_[i] = controlPoints_[i] + facesDir_[i] * dh;
            }
        }
        for (std::size_t i = 0; i < nf; ++i)
            controlPoints_[i] = facesDir_[i] * dot(facesDir_[i], controlPoints_[i] - g.Cf[i]) + g.Cf[i];
    }
    for (std::size_t i = 0; i < nf; ++i) {
        fsNetPhi_[i] = phiRelPatch[i];
        const scalar svc = phiRelPatch[i] * static_cast<scalar>(deltaT) / static_cast<scalar>(ddtCoeff);
        const scalar dh = svc / (g.S[i] * dot(g.n[i], facesDir_[i]));
        controlPoints_[i] = controlPoints_[i] + facesDir_[i] * dh;
    }
    const std::vector<Vec3> d = pointDisplacement(mesh, g);
    std::vector<Vec3> vel(np);
    const scalar rDt = 1 / static_cast<scalar>(deltaT);
    for (std::size_t q = 0; q < np; ++q) vel[q] = d[q] * rDt;
    if (!motion.setFixedPointValues(fsPatch, meshPoints_, vel))
        io::refuse("interfaceTracking",
                   "the point motion of the free-surface patch must be fixedValue "
                   "(velocityLaplacian, pointMotionU)");
}

void FaFreeSurface::solveSurfactant(const FaGeometry& g, double deltaT, const BulkHooks* bulk) {
    const std::size_t nf = faces_.size();
    const scalar rDt = 1 / static_cast<scalar>(deltaT);
    std::vector<scalar> Cb;
    if (surf_.soluble) {
        if (!bulk) throw std::runtime_error("interfaceTracking: no bulk surfactant concentration C");
        const std::vector<scalar> Cp = bulk->patchValues();
        std::vector<scalar> grad(nf);
        for (std::size_t i = 0; i < nf; ++i)
            grad[i] = (surf_.ka * surf_.kb * Cs_[i] - surf_.ka * (surf_.saturatedConc - Cs_[i]) * Cp[i]) /
                      surf_.bulkDiffusion;
        Cb = bulk->solve(grad);
    }
    std::vector<scalar> A(nf * nf, 0), b(nf, 0);
    for (std::size_t i = 0; i < nf; ++i) {
        A[i * nf + i] = g.S[i] * rDt;
        b[i] = rDt * Cs0_[i] * (haveS0_ ? S0_[i] : g.S[i]);
        if (surf_.soluble) {
            A[i * nf + i] += g.S[i] * (surf_.ka * Cb[i] + surf_.ka * surf_.kb);
            b[i] += g.S[i] * surf_.ka * Cb[i] * surf_.saturatedConc;
        }
    }
    for (std::size_t e = 0; e < edgeFaces_.size(); ++e) {
        const std::size_t o = static_cast<std::size_t>(edgeFaces_[e][0]),
                          nb = static_cast<std::size_t>(edgeFaces_[e][1]);
        const scalar F = dot(interpolate(g, e, Us_[o], Us_[nb]), g.Le[e]);
        const scalar wUp = F >= 0 ? scalar(1) : scalar(0);
        const scalar lower = -wUp * F, upper = lower + F;
        const scalar c = surf_.diffusion * mag(g.Le[e]) * g.dc[e];
        // row o: upper multiplies Cs[nb]; row nb: lower multiplies Cs[o]
        A[o * nf + nb] += upper - c;
        A[nb * nf + o] += lower - c;
        A[o * nf + o] += -lower + c;
        A[nb * nf + nb] += -upper + c;
    }
    Cs_ = denseSolve(std::move(A), std::move(b), nf);
    log_ << "Correct surfactant concentration\n";
}

void FaFreeSurface::meshMoved(const PolyMesh& mesh, double deltaT, bool /*newStep*/,
                              const std::function<void(const std::vector<Vec3>&)>& evaluateU,
                              const std::function<std::vector<Vec3>()>& UPatch,
                              const std::function<void(const std::vector<Vec3>&)>& setU,
                              const std::function<void(const std::vector<scalar>&)>& setP, const BulkHooks* bulk) {
    const FaGeometry g = geometry(mesh);
    const std::size_t nf = faces_.size();
    if (!haveLs_) makeLeastSquares(g);
    // dynamicMotionSolverFvMesh::update evaluates U's conditions: the
    // gradient from the previous Us on the moved surface.
    evaluateU(snGradU(g, Us_));
    Us_ = UPatch();
    if (surf_.on) {
        solveSurfactant(g, deltaT, bulk);
        updateSurfaceTension();
    }
    setU(snGradU(g, Us_));
    const std::vector<scalar> div = divUs(g, Us_);
    std::vector<scalar> pv(nf);
    for (std::size_t i = 0; i < nf; ++i) {
        Vec3 c, sf;
        faceCentreAndArea(mesh, faces_[i], c, sf);
        pv[i] = pa_[i] - dot(g_, c) + 2 * nu_ * (-div[i]) - sigma_[i] * g.K[i];
    }
    setP(pv);
}

}  // namespace vela::solvers
