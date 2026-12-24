// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Three-dimensional Delaunay tetrahedralisation; see delaunay_3d.hpp. The
// predicates first try a floating-point filter and fall back to exact
// expansion arithmetic, so the result is valid for any input, including
// cospherical and coplanar points.
#include "delaunay_3d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "exact_expansion.hpp"

namespace vela::utilities::delaunay {

namespace {

using namespace exact;

Exp neg(const Exp& e) { return scale(e, -1.0); }

// 3x3 determinant of expansions (rows r0, r1, r2).
Exp det3(const Exp* r0, const Exp* r1, const Exp* r2) {
    const Exp m0 = add(mul(r1[1], r2[2]), neg(mul(r1[2], r2[1])));
    const Exp m1 = add(mul(r1[0], r2[2]), neg(mul(r1[2], r2[0])));
    const Exp m2 = add(mul(r1[0], r2[1]), neg(mul(r1[1], r2[0])));
    return add(add(mul(r0[0], m0), neg(mul(r0[1], m1))), mul(r0[2], m2));
}

int orientExact(const P3& a, const P3& b, const P3& c, const P3& d) {
    const Exp rb[3] = {diff(b.x, a.x), diff(b.y, a.y), diff(b.z, a.z)};
    const Exp rc[3] = {diff(c.x, a.x), diff(c.y, a.y), diff(c.z, a.z)};
    const Exp rd[3] = {diff(d.x, a.x), diff(d.y, a.y), diff(d.z, a.z)};
    return signOf(det3(rb, rc, rd));
}

// det of rows (p - e, |p - e|^2) for p = a, b, c, d.
int insphereExact(const P3& a, const P3& b, const P3& c, const P3& d, const P3& e) {
    Exp r[4][4];
    const P3* p[4] = {&a, &b, &c, &d};
    for (int i = 0; i < 4; ++i) {
        r[i][0] = diff(p[i]->x, e.x);
        r[i][1] = diff(p[i]->y, e.y);
        r[i][2] = diff(p[i]->z, e.z);
        r[i][3] = add(add(mul(r[i][0], r[i][0]), mul(r[i][1], r[i][1])), mul(r[i][2], r[i][2]));
    }
    // Expand along the last column: sum_i (-1)^(i+3) w_i M_i.
    Exp det{0.0};
    for (int i = 0; i < 4; ++i) {
        const Exp* rows[3];
        int k = 0;
        for (int j = 0; j < 4; ++j)
            if (j != i) rows[k++] = r[j];
        const Exp term = mul(r[i][3], det3(rows[0], rows[1], rows[2]));
        det = add(det, (i % 2 == 1) ? term : neg(term));
    }
    return -signOf(det);
}

std::uint64_t hilbert3(std::uint32_t x, std::uint32_t y, std::uint32_t z) {
    // Skilling's transpose algorithm, 21 bits per axis.
    constexpr int bits = 21;
    std::uint32_t X[3] = {x, y, z};
    for (std::uint32_t q = 1u << (bits - 1); q > 1; q >>= 1) {
        const std::uint32_t pm = q - 1;
        for (int i = 0; i < 3; ++i) {
            if (X[i] & q)
                X[0] ^= pm;
            else {
                const std::uint32_t t = (X[0] ^ X[i]) & pm;
                X[0] ^= t;
                X[i] ^= t;
            }
        }
    }
    for (int i = 1; i < 3; ++i) X[i] ^= X[i - 1];
    std::uint32_t t = 0;
    for (std::uint32_t q = 1u << (bits - 1); q > 1; q >>= 1)
        if (X[2] & q) t ^= q - 1;
    for (int i = 0; i < 3; ++i) X[i] ^= t;
    std::uint64_t d = 0;
    for (int b = bits - 1; b >= 0; --b)
        for (int i = 0; i < 3; ++i) d = (d << 1) | ((X[i] >> b) & 1u);
    return d;
}

}  // namespace

int orient3d(const P3& a, const P3& b, const P3& c, const P3& d) {
    const double bx = b.x - a.x, by = b.y - a.y, bz = b.z - a.z;
    const double cx = c.x - a.x, cy = c.y - a.y, cz = c.z - a.z;
    const double dx = d.x - a.x, dy = d.y - a.y, dz = d.z - a.z;
    const double m0 = cy * dz - cz * dy, m1 = cx * dz - cz * dx, m2 = cx * dy - cy * dx;
    const double det = bx * m0 - by * m1 + bz * m2;
    const double perm = std::abs(bx) * (std::abs(cy * dz) + std::abs(cz * dy)) +
                        std::abs(by) * (std::abs(cx * dz) + std::abs(cz * dx)) +
                        std::abs(bz) * (std::abs(cx * dy) + std::abs(cy * dx));
    const double bound = 1.2e-15 * perm;
    if (det > bound) return 1;
    if (-det > bound) return -1;
    if (sizeof(long double) > sizeof(double)) {
        const long double Bx = static_cast<long double>(b.x) - a.x, By = static_cast<long double>(b.y) - a.y,
                          Bz = static_cast<long double>(b.z) - a.z;
        const long double Cx = static_cast<long double>(c.x) - a.x, Cy = static_cast<long double>(c.y) - a.y,
                          Cz = static_cast<long double>(c.z) - a.z;
        const long double Dx = static_cast<long double>(d.x) - a.x, Dy = static_cast<long double>(d.y) - a.y,
                          Dz = static_cast<long double>(d.z) - a.z;
        const long double D = Bx * (Cy * Dz - Cz * Dy) - By * (Cx * Dz - Cz * Dx) + Bz * (Cx * Dy - Cy * Dx);
        const long double lb = 1e-18L * static_cast<long double>(perm) * 1.01L;
        if (D > lb) return 1;
        if (-D > lb) return -1;
    }
    return orientExact(a, b, c, d);
}

int insphere(const P3& a, const P3& b, const P3& c, const P3& d, const P3& e) {
    double r[4][4];
    const P3* p[4] = {&a, &b, &c, &d};
    for (int i = 0; i < 4; ++i) {
        r[i][0] = p[i]->x - e.x;
        r[i][1] = p[i]->y - e.y;
        r[i][2] = p[i]->z - e.z;
        r[i][3] = r[i][0] * r[i][0] + r[i][1] * r[i][1] + r[i][2] * r[i][2];
    }
    double det = 0, perm = 0;
    for (int i = 0; i < 4; ++i) {
        const double* q[3];
        int k = 0;
        for (int j = 0; j < 4; ++j)
            if (j != i) q[k++] = r[j];
        const double m0 = q[1][1] * q[2][2] - q[1][2] * q[2][1];
        const double m1 = q[1][0] * q[2][2] - q[1][2] * q[2][0];
        const double m2 = q[1][0] * q[2][1] - q[1][1] * q[2][0];
        const double m = q[0][0] * m0 - q[0][1] * m1 + q[0][2] * m2;
        const double pm = std::abs(q[0][0]) * (std::abs(q[1][1] * q[2][2]) + std::abs(q[1][2] * q[2][1])) +
                          std::abs(q[0][1]) * (std::abs(q[1][0] * q[2][2]) + std::abs(q[1][2] * q[2][0])) +
                          std::abs(q[0][2]) * (std::abs(q[1][0] * q[2][1]) + std::abs(q[1][1] * q[2][0]));
        det += (i % 2 == 1 ? 1.0 : -1.0) * r[i][3] * m;
        perm += r[i][3] * pm;
    }
    const double bound = 5e-15 * perm;
    if (det > bound) return -1;
    if (-det > bound) return 1;
    // Second stage in extended precision (certified by its own bound).
    {
        long double R[4][4];
        for (int i = 0; i < 4; ++i) {
            R[i][0] = static_cast<long double>(p[i]->x) - e.x;
            R[i][1] = static_cast<long double>(p[i]->y) - e.y;
            R[i][2] = static_cast<long double>(p[i]->z) - e.z;
            R[i][3] = R[i][0] * R[i][0] + R[i][1] * R[i][1] + R[i][2] * R[i][2];
        }
        long double D = 0;
        for (int i = 0; i < 4; ++i) {
            const long double* q[3];
            int k = 0;
            for (int j = 0; j < 4; ++j)
                if (j != i) q[k++] = R[j];
            const long double m = q[0][0] * (q[1][1] * q[2][2] - q[1][2] * q[2][1]) -
                                  q[0][1] * (q[1][0] * q[2][2] - q[1][2] * q[2][0]) +
                                  q[0][2] * (q[1][0] * q[2][1] - q[1][1] * q[2][0]);
            D += (i % 2 == 1 ? 1.0L : -1.0L) * R[i][3] * m;
        }
        if (sizeof(long double) > sizeof(double)) {
            const long double lb = 4e-18L * static_cast<long double>(perm) * 1.01L;
            if (D > lb) return -1;
            if (-D > lb) return 1;
        }
    }
    return insphereExact(a, b, c, d, e);
}

P3 circumcentre(const P3& a, const P3& b, const P3& c, const P3& d) {
    const double bx = b.x - a.x, by = b.y - a.y, bz = b.z - a.z;
    const double cx = c.x - a.x, cy = c.y - a.y, cz = c.z - a.z;
    const double dx = d.x - a.x, dy = d.y - a.y, dz = d.z - a.z;
    const double b2 = bx * bx + by * by + bz * bz, c2 = cx * cx + cy * cy + cz * cz, d2 = dx * dx + dy * dy + dz * dz;
    // c x d, d x b, b x c
    const double cdx = cy * dz - cz * dy, cdy = cz * dx - cx * dz, cdz = cx * dy - cy * dx;
    const double dbx = dy * bz - dz * by, dby = dz * bx - dx * bz, dbz = dx * by - dy * bx;
    const double bcx = by * cz - bz * cy, bcy = bz * cx - bx * cz, bcz = bx * cy - by * cx;
    const double den = 2.0 * (bx * cdx + by * cdy + bz * cdz);
    return P3{a.x + (b2 * cdx + c2 * dbx + d2 * bcx) / den, a.y + (b2 * cdy + c2 * dby + d2 * bcy) / den,
              a.z + (b2 * cdz + c2 * dbz + d2 * bcz) / den};
}

int Tetrahedralisation::newTet(int a, int b, int c, int d) {
    int t;
    if (!free_.empty()) {
        t = free_.back();
        free_.pop_back();
    } else {
        t = static_cast<int>(tets_.size());
        tets_.emplace_back();
        mark_.push_back(0);
    }
    Tet& tt = tets_[static_cast<std::size_t>(t)];
    tt.v = {a, b, c, d};
    tt.n = {-1, -1, -1, -1};
    tt.alive = true;
    mark_[static_cast<std::size_t>(t)] = 0;
    return t;
}

void Tetrahedralisation::build(const std::vector<P3>& in) {
    pts_.clear();
    tets_.clear();
    free_.clear();
    mark_.clear();
    stamp_ = 0;
    P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (const P3& p : in) {
        lo = P3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = P3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    if (in.empty()) lo = P3{0, 0, 0}, hi = P3{1, 1, 1};
    const P3 c{0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y), 0.5 * (lo.z + hi.z)};
    const double span = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1e-30});
    const double big = 1e4 * span;
    pts_.push_back(P3{c.x - big, c.y - big, c.z - big});
    pts_.push_back(P3{c.x + 3 * big, c.y - big, c.z - big});
    pts_.push_back(P3{c.x - big, c.y + 3 * big, c.z - big});
    pts_.push_back(P3{c.x - big, c.y - big, c.z + 3 * big});
    pts_.insert(pts_.end(), in.begin(), in.end());
    vTet_.assign(pts_.size(), -1);
    const int t0 = newTet(0, 1, 2, 3);
    vTet_[0] = vTet_[1] = vTet_[2] = vTet_[3] = t0;
    last_ = t0;

    std::vector<std::pair<std::uint64_t, int> > order(in.size());
    const double g = static_cast<double>((1u << 21) - 1);
    for (std::size_t i = 0; i < in.size(); ++i) {
        const auto q = [&](double v, double l) {
            return static_cast<std::uint32_t>(std::clamp((v - l) / span, 0.0, 1.0) * g);
        };
        order[i] = {hilbert3(q(in[i].x, lo.x), q(in[i].y, lo.y), q(in[i].z, lo.z)), static_cast<int>(i) + 4};
    }
    std::sort(order.begin(), order.end());
    for (const auto& o : order) insert(o.second);
}

int Tetrahedralisation::locate(const P3& p, int start) const {
    int t = start;
    std::uint32_t rot = 0;
    for (std::size_t guard = 0; guard < 4 * tets_.size() + 100; ++guard) {
        const Tet& tt = tets_[static_cast<std::size_t>(t)];
        int next = -1;
        for (int k = 0; k < 4; ++k) {
            const int i = static_cast<int>((k + rot) % 4);
            const P3& a = pts_[static_cast<std::size_t>(tt.v[static_cast<std::size_t>(kFace[i][0])])];
            const P3& b = pts_[static_cast<std::size_t>(tt.v[static_cast<std::size_t>(kFace[i][1])])];
            const P3& c = pts_[static_cast<std::size_t>(tt.v[static_cast<std::size_t>(kFace[i][2])])];
            if (orient3d(a, b, c, p) > 0) {
                next = tt.n[static_cast<std::size_t>(i)];
                break;
            }
        }
        if (next < 0) return t;
        t = next;
        rot = rot * 1103515245u + 12345u;
        rot = (rot >> 16) % 4;
    }
    throw std::runtime_error("Delaunay point location failed");
}

void Tetrahedralisation::insert(int vi) {
    const P3 p = pts_[static_cast<std::size_t>(vi)];
    const int t = locate(p, last_);
    for (int k = 0; k < 4; ++k) {
        const P3& q = pts_[static_cast<std::size_t>(tets_[static_cast<std::size_t>(t)].v[static_cast<std::size_t>(k)])];
        if (q.x == p.x && q.y == p.y && q.z == p.z) return;  // duplicate
    }
    ++stamp_;
    cavity_.clear();
    stack_.clear();
    mark_[static_cast<std::size_t>(t)] = stamp_;
    stack_.push_back(t);
    const auto inSphere = [&](int c) {
        const Tet& o = tets_[static_cast<std::size_t>(c)];
        return insphere(pts_[static_cast<std::size_t>(o.v[0])], pts_[static_cast<std::size_t>(o.v[1])],
                        pts_[static_cast<std::size_t>(o.v[2])], pts_[static_cast<std::size_t>(o.v[3])], p) > 0;
    };
    while (!stack_.empty()) {
        const int c = stack_.back();
        stack_.pop_back();
        cavity_.push_back(c);
        for (int i = 0; i < 4; ++i) {
            const int nb = tets_[static_cast<std::size_t>(c)].n[static_cast<std::size_t>(i)];
            if (nb < 0 || mark_[static_cast<std::size_t>(nb)] == stamp_) continue;
            if (inSphere(nb)) {
                mark_[static_cast<std::size_t>(nb)] = stamp_;
                stack_.push_back(nb);
            }
        }
    }
    // The cavity must be star-shaped from p: grow it over boundary faces p
    // does not see strictly (only possible in degenerate configurations).
    struct BFace {
        int a, b, c, out;
    };
    static thread_local std::vector<BFace> faces;  // reused: no allocation per point
    for (bool grown = true; grown;) {
        grown = false;
        faces.clear();
        for (std::size_t ci = 0; ci < cavity_.size() && !grown; ++ci) {
            const Tet& tt = tets_[static_cast<std::size_t>(cavity_[ci])];
            for (int i = 0; i < 4; ++i) {
                const int nb = tt.n[static_cast<std::size_t>(i)];
                if (nb >= 0 && mark_[static_cast<std::size_t>(nb)] == stamp_) continue;
                const int a = tt.v[static_cast<std::size_t>(kFace[i][0])],
                          b = tt.v[static_cast<std::size_t>(kFace[i][1])],
                          c = tt.v[static_cast<std::size_t>(kFace[i][2])];
                if (orient3d(p, pts_[static_cast<std::size_t>(a)], pts_[static_cast<std::size_t>(b)],
                             pts_[static_cast<std::size_t>(c)]) <= 0) {
                    if (nb < 0) throw std::runtime_error("Delaunay cavity reaches the hull");
                    mark_[static_cast<std::size_t>(nb)] = stamp_;
                    cavity_.push_back(nb);
                    grown = true;
                    break;
                }
                faces.push_back({a, b, c, nb});
            }
        }
    }
    for (int c : cavity_) {
        tets_[static_cast<std::size_t>(c)].alive = false;
        free_.push_back(c);
    }
    // New tetrahedra (p, a, b, c): face 0 is the cavity face.
    // Faces 1, 2, 3 of the new tetrahedra pair up across the cavity's
    // boundary edges; each edge is found twice. A small open-addressing
    // table pairs them (a sort per point was a third of the build).
    struct EdgeRef {
        int x, y, tet, face;
    };
    static thread_local std::vector<EdgeRef> table;
    std::size_t cap = 16;
    while (cap < faces.size() * 3 * 2) cap *= 2;
    if (table.size() < cap) table.resize(cap);
    for (std::size_t i = 0; i < cap; ++i) table[i].x = -1;
    const std::size_t mask = cap - 1;
    int firstNew = -1;
    std::size_t paired = 0;
    for (const BFace& f : faces) {
        const int nt = newTet(vi, f.a, f.b, f.c);
        if (firstNew < 0) firstNew = nt;
        Tet& tt = tets_[static_cast<std::size_t>(nt)];
        tt.n[0] = f.out;
        if (f.out >= 0) {
            Tet& o = tets_[static_cast<std::size_t>(f.out)];
            for (int i = 0; i < 4; ++i) {
                const int ov = o.v[static_cast<std::size_t>(i)];
                if (ov != f.a && ov != f.b && ov != f.c) o.n[static_cast<std::size_t>(i)] = nt;
            }
        }
        // Faces 1, 2, 3 = (p, c, b), (p, a, c), (p, b, a): opposite a, b, c.
        const int ev[3][2] = {{f.b, f.c}, {f.a, f.c}, {f.a, f.b}};
        for (int k = 0; k < 3; ++k) {
            const int x = std::min(ev[k][0], ev[k][1]), y = std::max(ev[k][0], ev[k][1]);
            std::size_t h = (static_cast<std::size_t>(x) * 73856093u ^ static_cast<std::size_t>(y) * 19349663u) & mask;
            for (;; h = (h + 1) & mask) {
                EdgeRef& e = table[h];
                if (e.x < 0) {
                    e = {x, y, nt, k + 1};
                    break;
                }
                if (e.x == x && e.y == y) {
                    if (e.tet < 0) throw std::runtime_error("Delaunay cavity boundary is not closed");
                    tets_[static_cast<std::size_t>(e.tet)].n[static_cast<std::size_t>(e.face)] = nt;
                    tt.n[static_cast<std::size_t>(k + 1)] = e.tet;
                    e.tet = -1;  // paired
                    ++paired;
                    break;
                }
            }
        }
        for (int v : tt.v) vTet_[static_cast<std::size_t>(v)] = nt;
    }
    if (2 * paired != faces.size() * 3) throw std::runtime_error("Delaunay cavity boundary is not closed");
    if (firstNew < 0) throw std::runtime_error("Delaunay insertion produced no tetrahedra");
    last_ = firstNew;
}

void Tetrahedralisation::edgeRing(int t, int a, int b, std::vector<int>& out) const {
    out.clear();
    const int start = t;
    // Leave the first tetrahedron across the face opposite one of its two
    // other vertices; the remaining one ("keep") lies on the shared face and
    // the next tetrahedron is left across the face opposite it.
    int exitOpp = -1;
    for (std::size_t guard = 0; guard < tets_.size() + 1; ++guard) {
        out.push_back(t);
        const Tet& tt = tets_[static_cast<std::size_t>(t)];
        int other[2], k = 0;
        for (int v : tt.v)
            if (v != a && v != b && k < 2) other[k++] = v;
        if (exitOpp < 0) exitOpp = other[0];
        const int keep = (exitOpp == other[0]) ? other[1] : other[0];
        int fi = 0;
        while (tt.v[static_cast<std::size_t>(fi)] != exitOpp) ++fi;
        const int next = tt.n[static_cast<std::size_t>(fi)];
        if (next < 0 || next == start) return;
        t = next;
        exitOpp = keep;
    }
    throw std::runtime_error("Delaunay edge ring is not closed");
}

}  // namespace vela::utilities::delaunay
